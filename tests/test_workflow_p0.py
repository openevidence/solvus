"""Permanent regression tests for all 5 clinical/production workflow P0 fixes + .bed.gz + --device."""
from __future__ import annotations

import gzip
import shutil
import struct
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _core


def _is_bgzf(path: Path) -> bool:
    data = path.read_bytes()[:20]
    if len(data) < 18 or (data[0], data[1], data[2]) != (0x1F, 0x8B, 0x08) or not (data[3] & 0x04):
        return False
    xlen = struct.unpack_from("<H", data, 10)[0]
    return xlen >= 6 and data[12:14] == b"BC" and struct.unpack_from("<H", data, 14)[0] == 2


def _make_pair(tmp_path: Path, *, t_sm: str = "CASE01_T", n_sm: str = "CASE01_N"):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(20261229)
    L = 60_000
    bases = np.array(list("ACGT"))
    ref_seq = "".join(bases[rng.integers(0, 4, size=L)])
    hp0 = 30_000
    href = ref_seq[hp0]
    halt = "ACGT"[("ACGT".index(href) + 2) % 4]
    hets = {p: "ACGT"[("ACGT".index(ref_seq[p]) + 1) % 4] for p in range(1500, L - 1500, 1000)}

    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    def emit(path: Path, is_t: bool, sm: str):
        hdr = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": L}],
            "RG": [{"ID": f"rg_{sm}", "SM": sm, "PL": "ILLUMINA"}],
        }
        raw = path.with_suffix(".u.bam")
        dp, rlen = (60 if is_t else 50), 150
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for ws in range(0, L - 2 * rlen, rlen):
                hs = [p for p in range(ws, min(L, ws + 2 * rlen)) if p in hets]
                for k in range(dp):
                    st = min(L - rlen, ws + (k * 7) % rlen)
                    qid += 1
                    seq = list(ref_seq[st : st + rlen])
                    if k % 2 == 1:
                        for p in hs:
                            if st <= p < st + rlen:
                                seq[p - st] = hets[p]
                    if is_t and k < 30 and st <= hp0 < st + rlen:
                        seq[hp0 - st] = halt
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"r_{qid}"
                    a.flag = 0 if (k % 2 == 0) else 16
                    a.reference_id = 0
                    a.reference_start = st
                    a.mapping_quality = 60
                    a.cigar = ((0, rlen),)
                    a.query_sequence = "".join(seq)
                    a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                    a.set_tag("RG", f"rg_{sm}")
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb = tmp_path / "T.bam", tmp_path / "N.bam"
    emit(tb, True, t_sm)
    emit(nb, False, n_sm)
    return tb, nb, fa, L, hp0 + 1, href, halt


def test_p0_1_2_3_5_and_device_warning(tmp_path: Path, monkeypatch):
    """Verify 10/11-col VCF FORMAT+SM, linked-libhts BGZF+tbi without CLI, AF-aware streaming gnomAD, single-pass, and --device."""
    pysam = pytest.importorskip("pysam")
    tb, nb, fa, L, hp1, href, halt = _make_pair(tmp_path)

    scan_calls = [0]
    orig_scan = _core.scan_somatic_htslib
    def _spy(*a, **kw):
        scan_calls[0] += 1
        return orig_scan(*a, **kw)
    monkeypatch.setattr(_core, "scan_somatic_htslib", _spy)
    monkeypatch.setattr("solvus._io.shutil.which", lambda _n: None)

    gvcf_raw = tmp_path / "gnomad.vcf"
    gvcf_gz = tmp_path / "gnomad.vcf.gz"
    with open(gvcf_raw, "w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=60000>\n##contig=<ID=chr2,length=5000000>\n")
        f.write('##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write(f"chr1\t{hp1}\t.\t{href}\t{halt}\t.\tPASS\tAF=1e-6\n")
        for i in range(1, 50_001):
            f.write(f"chr2\t{100 + i * 10}\t.\tA\tG\t.\tPASS\tAF=0.15\n")
    pysam.tabix_compress(str(gvcf_raw), str(gvcf_gz), force=True)
    pysam.tabix_index(str(gvcf_gz), preset="vcf", force=True)

    out_p = tmp_path / "out_paired"
    with warnings.catch_warnings(record=True) as wrec:
        warnings.simplefilter("always")
        solvus.call_somatic(
            str(tb), str(fa), str(out_p), normal_bam=str(nb),
            region=f"chr1:1-{L}", germline_vcf=str(gvcf_gz), threads=2, device="cuda",
        )
    assert any("cuda" in str(w.message).lower() and "cpu" in str(w.message).lower() for w in wrec)
    assert scan_calls[0] == 0, f"Redundant scan_somatic_htslib ran {scan_calls[0]} times in non-barcoded mode"

    vcf_gz = out_p / "somatic.vcf.gz"
    assert _is_bgzf(vcf_gz) and (out_p / "somatic.vcf.gz.tbi").is_file()
    with pysam.TabixFile(str(vcf_gz)) as tf:
        rows = list(tf.fetch("chr1", 0, L))
    assert len(rows) >= 1

    hdr_line = next(ln.rstrip("\n") for ln in gzip.open(vcf_gz, "rt") if ln.startswith("#CHROM\t"))
    assert hdr_line.split("\t") == ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "CASE01_T", "CASE01_N"]
    hotspot_rows = [r.split("\t") for r in rows if int(r.split("\t")[1]) == hp1 and r.split("\t")[3] == href and r.split("\t")[4] == halt]
    assert len(hotspot_rows) == 1 and hotspot_rows[0][6] == "PASS", f"AF=1e-6 hotspot wrongly filtered: {hotspot_rows}"
    assert len(hotspot_rows[0]) == 11 and hotspot_rows[0][8] == "GT:AD:AF:DP"
    if shutil.which("bcftools"):
        ql = subprocess.check_output(["bcftools", "query", "-l", str(vcf_gz)], text=True).splitlines()
        assert ql == ["CASE01_T", "CASE01_N"]
        qf = subprocess.check_output(["bcftools", "query", "-f", "[%GT:%AD:%AF:%DP\t]\n", str(vcf_gz)], text=True)
        assert "0/1:" in qf and "0/0:" in qf

    out_to = tmp_path / "out_to"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solvus.call_somatic(str(tb), str(fa), str(out_to), normal_bam=None, region=f"chr1:1-{L}", threads=2)
    hdr_to = next(ln.rstrip("\n") for ln in gzip.open(out_to / "somatic.vcf.gz", "rt") if ln.startswith("#CHROM\t"))
    assert hdr_to.split("\t") == ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "CASE01_T"]


def test_p0_4_wes_capture_bed_gz_cnv_superbins(tmp_path: Path):
    """5,000-exon 200-bp WES .bed.gz on aneuploid tumor infers purity > 0.1 and collapses into < 500 CNV segments."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(20261231)
    chroms = [("chr1", 2_500_000, 1, 1), ("chr2", 2_500_000, 1, 0), ("chr3", 2_500_000, 2, 1), ("chr4", 2_500_000, 3, 1)]
    true_p = 0.60
    fa = tmp_path / "wes.fa"
    bed_gz = tmp_path / "wes_5000.bed.gz"
    seqs, exons, hets = {}, {}, {}
    bases = np.array(list("ACGT"))
    with open(fa, "w", encoding="utf-8") as ff, gzip.open(bed_gz, "wt", encoding="utf-8") as bf:
        for ch, L, _, _ in chroms:
            seq = "".join(bases[rng.integers(0, 4, size=L)])
            seqs[ch] = seq
            ff.write(f">{ch}\n{seq}\n")
            ex_l, hmap = [], {}
            for ei in range(1250):
                s0 = 1000 + ei * 1950
                ex_l.append((s0, s0 + 200))
                bf.write(f"{ch}\t{s0}\t{s0 + 200}\n")
                if ei % 5 == 0:
                    hp = s0 + 100
                    hmap[hp] = ("ACGT"[("ACGT".index(seq[hp]) + 1) % 4], ei % 2)
            exons[ch], hets[ch] = ex_l, hmap
    pysam.faidx(str(fa))

    def emit(path: Path, is_t: bool):
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": l} for c, l, _, _ in chroms],
               "RG": [{"ID": "r1", "SM": "WES_T" if is_t else "WES_N"}]}
        raw = path.with_suffix(".u.bam")
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for tid, (ch, _, nmaj, nmin) in enumerate(chroms):
                seq, hmap = seqs[ch], hets[ch]
                cn = nmaj + nmin
                if is_t:
                    n_r = max(6, int(round(36 * (true_p * cn + (1 - true_p) * 2.0) / 2.0)))
                    p_maj = (true_p * nmaj + (1 - true_p)) / (true_p * cn + (1 - true_p) * 2.0)
                else:
                    n_r, p_maj = 36, 0.5
                for s0, _ in exons[ch]:
                    hp = s0 + 100
                    has_h = hp in hmap
                    for k in range(n_r):
                        st = s0 + (k * 3) % 50
                        qid += 1
                        rseq = list(seq[st : st + 150])
                        if has_h and st <= hp < st + 150:
                            ab, hap = hmap[hp]
                            if (k / float(n_r)) < (p_maj if hap == 0 else (1.0 - p_maj)):
                                rseq[hp - st] = ab
                        a = pysam.AlignedSegment(ob.header)
                        a.query_name = f"w_{qid}"
                        a.flag = 0 if (k % 2 == 0) else 16
                        a.reference_id = tid
                        a.reference_start = st
                        a.mapping_quality = 60
                        a.cigar = ((0, 150),)
                        a.query_sequence = "".join(rseq)
                        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                        a.set_tag("RG", "r1")
                        ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb = tmp_path / "wes_T.bam", tmp_path / "wes_N.bam"
    emit(tb, True)
    emit(nb, False)
    od = tmp_path / "out_wes"
    r = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), regions_bed=str(bed_gz), threads=2)
    n_segs = sum(1 for ln in (od / "segments.tsv").read_text().splitlines() if ln.strip()) - 1
    assert float(r["purity"]) > 0.1, f"WES CNV purity failed: {r['purity']}"
    assert n_segs < 500, f"WES BED failed to collapse 5,000 exons into CNV segments: {n_segs}"


def test_p0_2_long_contig_gt_512mb_writes_valid_csi_index(tmp_path):
    """Contigs/coordinates exceeding TBI 2^29 bp (512 Mb) limit must cleanly write a readable .csi index."""
    import pysam
    from solvus._io import build_vcf_v43, write_vcf_gz_atomic

    vcf_txt = build_vcf_v43(
        contigs=[("chrLong", 700_000_000)],
        records=[{
            "chrom": "chrLong", "pos1": 600_000_000, "ref": "A", "alt": "G",
            "filter": "PASS", "post": 0.9999, "log_bf": 55.0, "vaf": 0.4833,
            "dp": 60, "t_ref": 31, "t_alt": 29, "ndp": 50, "nad": 0,
            "ccf": 0.96, "mult": 1, "f1r2": 14, "f2r1": 15, "fwd": 15, "rev": 14, "duplex": 0,
        }],
        tumor_sample="LONG_T",
        normal_sample="LONG_N",
    )
    out_dir = tmp_path / "out_long"
    vcf_gz = write_vcf_gz_atomic(out_dir, vcf_txt, threads=2)
    assert vcf_gz.is_file()
    assert (out_dir / "somatic.vcf.gz.csi").is_file()
    assert not (out_dir / "somatic.vcf.gz.tbi").exists()
    with pysam.TabixFile(str(vcf_gz), index=str(out_dir / "somatic.vcf.gz.csi")) as tf:
        rows = list(tf.fetch("chrLong", 599_999_990, 600_000_010))
    assert len(rows) == 1 and rows[0].startswith("chrLong\t600000000\t.\tA\tG")


def test_parse_bed_preserves_canonical_contig_order_with_overlap_merge(tmp_path):
    """_parse_bed and segments.tsv must keep canonical BAM/FASTA contig order (chr1, chr2, chr10), not lexicographic."""
    import pysam
    import solvus
    from solvus.somatic import _parse_bed

    contigs = [("chr1", 40_000), ("chr2", 40_000), ("chr10", 40_000)]
    contig_lens = dict(contigs)
    bed = tmp_path / "order.bed"
    bed.write_text("chr10\t1000\t5000\nchr2\t1000\t4000\nchr2\t3000\t6000\nchr1\t1000\t5000\n")
    parsed = _parse_bed(str(bed), contig_lens)
    assert parsed == [("chr1", 1000, 5000), ("chr2", 1000, 6000), ("chr10", 1000, 5000)], parsed

    fa = tmp_path / "ord.fa"
    fa.write_text("".join(f">{c}\n{'ACGT' * (l // 4)}\n" for c, l in contigs))
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": l} for c, l in contigs], "RG": [{"ID": "r1", "SM": "S1"}]}
    for fn in ("t.bam", "n.bam"):
        bp = tmp_path / fn
        with pysam.AlignmentFile(str(bp), "wb", header=hdr) as ob:
            for tid, (c, _) in enumerate(contigs):
                for p in range(1200, 4500, 150):
                    for k in range(12):
                        a = pysam.AlignedSegment(ob.header)
                        a.query_name = f"q_{tid}_{p}_{k}"
                        a.flag = 0 if (k % 2 == 0) else 16
                        a.reference_id = tid
                        a.reference_start = p
                        a.mapping_quality = 60
                        a.cigar = ((0, 150),)
                        a.query_sequence = "ACGT" * 37 + "AC"
                        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                        a.set_tag("RG", "r1")
                        ob.write(a)
        pysam.index(str(bp))
    od = tmp_path / "out_ord"
    solvus.call_somatic(str(tmp_path / "t.bam"), str(fa), str(od), normal_bam=str(tmp_path / "n.bam"), regions_bed=str(bed), threads=2)
    seg_chroms = [ln.split("\t")[0] for ln in (od / "segments.tsv").read_text().splitlines()[1:] if ln.strip()]
    assert seg_chroms == ["chr1", "chr2", "chr10"], seg_chroms


def test_region_and_regions_bed_intersect_and_preserve_q30_snvs(tmp_path):
    """Passing both region and a multi-chromosome regions_bed must intersect them and recover all Q30 SNVs inside region."""
    import gzip
    import numpy as np
    import pysam
    import solvus

    rng = np.random.default_rng(20261230)
    bases = np.array(list("ACGT"))
    L = 60_000
    seqs = {}
    for ch in ("chr1", "chr20"):
        arr = bases[rng.integers(0, 4, size=L)]
        for i in range(2, L):
            if arr[i] == arr[i - 1] and arr[i] == arr[i - 2]:
                arr[i] = bases[(int(np.where(bases == arr[i])[0][0]) + 1) % 4]
        seqs[ch] = "".join(arr.tolist())
    fa = tmp_path / "reg.fa"
    fa.write_text("".join(f">{c}\n{s}\n" for c, s in seqs.items()))
    pysam.faidx(str(fa))

    snv_chr1 = {10_000: "ACGT"[("ACGT".index(seqs["chr1"][10_000]) + 2) % 4]}
    snv_chr20 = {p: "ACGT"[("ACGT".index(seqs["chr20"][p]) + 2) % 4] for p in (34_500, 36_500, 38_500, 40_500, 42_500)}
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": L} for c in ("chr1", "chr20")], "RG": [{"ID": "r1", "SM": "S1"}]}
    for fn, is_t in (("t.bam", True), ("n.bam", False)):
        raw = tmp_path / (fn + ".u.bam")
        bp = tmp_path / fn
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for tid, ch, s_lo, s_hi, smap in [
                (0, "chr1", 8_000, 12_000, snv_chr1),
                (1, "chr20", 33_000, 45_000, snv_chr20),
            ]:
                for ws in range(s_lo, s_hi - 200, 150):
                    for k in range(50):
                        st = ws + (k * 3) % 150
                        qid += 1
                        rseq = list(seqs[ch][st : st + 150])
                        if is_t and k < 24:
                            for sp, sa in smap.items():
                                if st <= sp < st + 150:
                                    rseq[sp - st] = sa
                        a = pysam.AlignedSegment(ob.header)
                        a.query_name = f"q_{qid}"
                        a.flag = 0 if (k % 2 == 0) else 16
                        a.reference_id = tid
                        a.reference_start = st
                        a.mapping_quality = 60
                        a.cigar = ((0, 150),)
                        a.query_sequence = "".join(rseq)
                        a.query_qualities = pysam.qualitystring_to_array("?" * 150)  # Q30 reads!
                        a.set_tag("RG", "r1")
                        ob.write(a)
        pysam.sort("-o", str(bp), str(raw))
        pysam.index(str(bp))
        raw.unlink()

    bed = tmp_path / "both.bed"
    bed.write_text("chr1\t0\t60000\nchr20\t33000\t45000\n")
    od = tmp_path / "out_inter"
    solvus.call_somatic(str(tmp_path / "t.bam"), str(fa), str(od), normal_bam=str(tmp_path / "n.bam"), regions_bed=str(bed), region="chr20:33001-45000", threads=2)
    chroms, c20_pass = set(), 0
    with gzip.open(od / "somatic.vcf.gz", "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            if c[6] == "PASS":
                chroms.add(c[0])
                if c[0] == "chr20":
                    c20_pass += 1
    assert chroms == {"chr20"}, f"Leaked outside region: {chroms}"
    assert c20_pass == 5, f"Expected 5/5 Q30 SNVs on chr20, got {c20_pass}"
