"""SOLVUS v0.8.1 regression tests: 2 Mb tile-edge normal indel anchor boundary and vectorized scCNV invariance."""
from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import numpy as np
import pytest
import solvus
from solvus import _core
from solvus.sccnv import call_sc_cnv


def _write_bam(path: Path, hdr: dict, recs: list) -> None:
    import pysam
    unsorted = path.with_suffix(".u.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as f:
        for qn, st, s, cig, rev in recs:
            a = pysam.AlignedSegment()
            a.query_name = qn
            a.query_sequence = s
            a.flag = 16 if rev else 0
            a.reference_id = 0
            a.reference_start = st
            a.mapping_quality = 60
            a.cigar = cig
            a.query_qualities = pysam.qualitystring_to_array("I" * len(s))
            f.write(a)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path))
    unsorted.unlink()


def _pass_loci(vcf_gz: Path) -> set[tuple[str, int, str, str]]:
    out = set()
    with gzip.open(vcf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[6] == "PASS":
                out.add((p[0], int(p[1]), p[3], p[4]))
    return out


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib required")
def test_v081_2mb_tile_last_base_germline_deletion_anchor(tmp_path: Path):
    """Non-vacuous fix for prescan_normal_indel_tile rp > t_hi: germline deletion anchored on exact last base of a 2 Mb tile (v0.8.0 gets missed!)."""
    import pysam
    rng = np.random.default_rng(8101)
    # BED starts at 10,000 -> padded pre-scan lo = 9,800 -> first 2 Mb tile ends at t_hi = 2,009,800 -> exact last base is 2,009,799!
    # Put deletion starting at rp = 2,009,800 so anc = rp - 1 = 2,009,799 (the EXACT last base of tile 0!).
    L = 2_030_000
    seq = "".join(rng.choice(list("ACGT"), L))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": L}]}

    dpos = 2_009_800  # anc = 2,009,799 == t_hi - 1 (exact last base of tile 0!)
    snv_pos = dpos + 30
    alt_b = "A" if seq[snv_pos] != "A" else "C"
    rt, rn = [], []
    idx = 0
    st = dpos - 100
    for k in range(50):
        if k % 2 == 0:
            rs_n = seq[st:dpos] + seq[dpos + 18 : dpos + 18 + 200]
            rs_t = list(rs_n)
            if k < 24:
                rs_t[snv_pos - 18 - st] = alt_b
            cig = ((0, 100), (2, 18), (0, 200))
            rn.append((f"N{idx}", st, rs_n, cig, (k // 2) % 2 == 1))
            rt.append((f"T{idx}", st, "".join(rs_t), cig, (k // 2) % 2 == 1))
        else:
            rn.append((f"N{idx}", st, seq[st : st + 300], ((0, 300),), (k // 2) % 2 == 1))
            rt.append((f"T{idx}", st, seq[st : st + 300], ((0, 300),), (k // 2) % 2 == 1))
        idx += 1
    for j in range(20):
        sp_j = dpos - 8000 + j * 300
        st_j = sp_j - 80
        ab_j = "A" if seq[sp_j] != "A" else "C"
        for k in range(40):
            s_ref = seq[st_j : st_j + 200]
            rn.append((f"ND{j}_{k}", st_j, s_ref, ((0, 200),), k % 2 == 1))
            s_t = list(s_ref)
            if k < 12:
                s_t[sp_j - st_j] = ab_j
            rt.append((f"TD{j}_{k}", st_j, "".join(s_t), ((0, 200),), k % 2 == 1))
    tb, nb = tmp_path / "T.bam", tmp_path / "N.bam"
    _write_bam(tb, hdr, rt)
    _write_bam(nb, hdr, rn)
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t10000\t2020000\n")
    od = tmp_path / "out"
    solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), regions_bed=str(bed), threads=2)
    called = _pass_loci(od / "somatic.vcf.gz")
    assert ("chr1", snv_pos + 1, seq[snv_pos], alt_b) in called, f"Tile-edge germline deletion missed ({len(called)} total)"


def test_v081_vectorized_sccnv_empty_cell_and_float_shuffle_invariance():
    """Vectorized 192-bit SplitMix64 scCNV cross-fitting is 0-ULP invariant under row+SNP shuffles for both integer and fractional-float allele counts."""
    gchr = np.repeat(np.array([f"chr{i}" for i in range(1, 23)]), 25)
    gpos = np.tile(np.arange(1, 26) * 100000, 22)
    achr = np.repeat(np.array([f"chr{i}" for i in range(1, 23)]), 40)
    m_c1 = achr == "chr1"
    for is_float in (False, True):
        for s in range(5):
            rng = np.random.default_rng(8150 + 10 * int(is_float) + s)
            Xr = rng.poisson(2.0, size=(100, gchr.size)).astype(float)
            Xq = rng.poisson(2.0, size=(100, gchr.size)).astype(float)
            adp = np.minimum(rng.poisson(0.15, size=(100, achr.size)), 1).astype(float)
            aalt = rng.binomial(adp.astype(int), 0.5).astype(float)
            aalt[:30, m_c1] = rng.binomial(adp[:30, m_c1].astype(int), 0.85).astype(float)
            if is_float:
                adp = adp * 1.25
                aalt = np.minimum(aalt * 1.25, adp)
            Xq[-8:, :] = 0.0
            adp[-8:, :] = 0.0
            aalt[-8:, :] = 0.0
            r0 = call_sc_cnv(Xq, Xr, gchr, gpos, allele_chr=achr, allele_dp=adp, allele_alt=aalt)
            pr = rng.permutation(100)
            ps = rng.permutation(achr.size)
            r1 = call_sc_cnv(Xq[pr], Xr, gchr, gpos, allele_chr=achr[ps], allele_dp=adp[pr][:, ps], allele_alt=aalt[pr][:, ps])
            assert r0["calls"] == r1["calls"]
            for c in r0["chrom_scores"]:
                assert r0["chrom_scores"][c]["posterior"] == pytest.approx(r1["chrom_scores"][c]["posterior"], abs=0.0)


def test_v081_tin_no_collapse_and_region_split_invariance(tmp_path: Path):
    """High-TiN (20% at 100x) does not collapse to 0 and contig-wide TiN is invariant to BED region splits."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(8107)
    L = 260_000
    bases = np.array(list("ACGT"))
    ref_seq = "".join(bases[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)

    # 20 somatic SNVs at 100x tumor (VAF 20%..48%) & 100x normal (20% TiN -> 4..10 normal alt reads,
    # including a clustered pair across the 100 kb chunk boundary to exercise contig-wide +-50 kb window!).
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    som_sites = [12_000 + 12_000 * i for i in range(18)] + [98_000, 102_000]
    som_t_alt = {p: (20 + 4 * (i % 8)) for i, p in enumerate(som_sites)}  # 20..48 / 100
    som_n_alt = {p: max(2, round(0.20 * som_t_alt[p])) for p in som_sites}
    som_set = set(som_sites)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]}

    def make_bam(path: Path, is_tumor: bool) -> None:
        raw = tmp_path / f"{path.stem}_unsorted.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            for ridx, center in enumerate(range(1000, L - 1000, 200)):
                is_som = center in som_set
                ta_c = som_t_alt.get(center, 0)
                na_c = som_n_alt.get(center, 0)
                depth = 100 if is_som else 40
                for k in range(depth):
                    s0 = max(0, min(L - 100, center - 50 + (k % 11) - 5))
                    s = list(ref_seq[s0 : s0 + 100])
                    off = center - s0
                    if is_som and ((is_tumor and k < ta_c) or ((not is_tumor) and k < na_c)):
                        s[off] = alt_map[s[off]]
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"r_{ridx}_{k}"
                    a.query_sequence = "".join(s)
                    a.flag = (99, 147, 83, 163)[k % 4]
                    a.reference_id = 0
                    a.reference_start = s0
                    a.mapping_quality = 60
                    a.cigar = ((0, 100),)
                    a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tb = tmp_path / "T.bam"
    nb = tmp_path / "N.bam"
    make_bam(tb, True)
    make_bam(nb, False)

    r_one = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "o1"), normal_bam=str(nb), region=f"chrT:1-{L}", threads=4)
    bed = tmp_path / "split.bed"
    bed.write_text("chrT\t0\t99000\nchrT\t99000\t199000\nchrT\t199000\t260000\n", encoding="utf-8")
    r_spl = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "o2"), normal_bam=str(nb), regions_bed=str(bed), threads=4)

    tin1 = float(r_one["tin_fraction"])
    tin2 = float(r_spl["tin_fraction"])
    assert tin1 > 0.12, f"Expected non-collapsed TiN at 20% contamination, got {tin1}"
    assert tin1 == pytest.approx(tin2, abs=1e-12), f"Region-split TiN drift: 1-iv={tin1} vs 3-iv={tin2}"
    tp = sum(1 for l in gzip.open(tmp_path / "o1/somatic.vcf.gz", "rt") if l[0] != "#" and l.split("\t")[6] == "PASS" and (int(l.split("\t")[1]) - 1) in som_set)
    assert tp == len(som_sites), f"Expected {len(som_sites)}/{len(som_sites)} true somatic SNVs rescued at 20% TiN, got {tp}"


def test_v081_clustered_tin_no_gate_collapse(tmp_path: Path):
    """Clustered 10% TiN (60 SNVs in 30 kb at 1 Mb; 100 in 50 kb = 1% of 5 Mb) with realistic staggered 150-bp reads.

    Note: v0.9.0's global NoiseField::find_leak() Bayes-factor detector requires ~60 clustered SNVs at 1 Mb
    and ~90-100 at 5 Mb against its genome-wide unexplained-event null competitor (trading smaller isolated
    30-SNV clusters for 0/0 false positives across all 14 normal-vs-normal null pairs).
    """
    pysam = pytest.importorskip("pysam")
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    for span_mb, n_som in ((1, 60), (5, 100)):
        rng = np.random.default_rng(8122 + span_mb)
        L = span_mb * 1_000_000
        ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
        fa = tmp_path / f"ref_{span_mb}m.fa"
        fa.write_text(f">chrC\n{ref_seq}\n", encoding="utf-8")
        subprocess.run(["samtools", "faidx", str(fa)], check=True)
        som_sites = [100_000 + 500 * i for i in range(n_som)]
        som_set = set(som_sites)
        som_arr = np.array(som_sites, dtype=np.int64)
        germ_arr = np.array([p for p in range(1250, L - 1000, 1000) if p not in som_set], dtype=np.int64)
        germ_set = set(germ_arr.tolist())
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrC", "LN": L}]}

        def make_bam(path: Path, dp: int, alt_prob: float, seed: int) -> None:
            rr = np.random.default_rng(seed)
            rlen = 150
            starts = np.sort(rr.integers(0, L - rlen, size=int(L * dp / rlen)))
            qual = pysam.qualitystring_to_array("I" * rlen)
            with pysam.AlignmentFile(str(path), "wb", header=hdr) as ob:
                si = gi = 0
                ns, ng = len(som_arr), len(germ_arr)
                for qid, s0 in enumerate(starts):
                    s0 = int(s0)
                    s1 = s0 + rlen
                    seq = None
                    while gi < ng and germ_arr[gi] < s0:
                        gi += 1
                    j = gi
                    hap = int(rr.random() < 0.5)
                    while j < ng and germ_arr[j] < s1:
                        if hap:
                            if seq is None:
                                seq = list(ref_seq[s0:s1])
                            seq[int(germ_arr[j]) - s0] = alt_map[seq[int(germ_arr[j]) - s0]]
                        j += 1
                    while si < ns and som_arr[si] < s0:
                        si += 1
                    j = si
                    while j < ns and som_arr[j] < s1:
                        if rr.random() < alt_prob:
                            if seq is None:
                                seq = list(ref_seq[s0:s1])
                            seq[int(som_arr[j]) - s0] = alt_map[seq[int(som_arr[j]) - s0]]
                        j += 1
                    if rr.random() < 0.03:
                        if seq is None:
                            seq = list(ref_seq[s0:s1])
                        ep = int(rr.integers(0, rlen))
                        if (s0 + ep) not in som_set and (s0 + ep) not in germ_set:
                            seq[ep] = alt_map[seq[ep]]
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"r_{qid}"
                    a.flag = 0 if (qid & 1) == 0 else 16
                    a.reference_id = 0
                    a.reference_start = s0
                    a.mapping_quality = 60
                    a.cigar = ((0, rlen),)
                    a.query_sequence = "".join(seq) if seq is not None else ref_seq[s0:s1]
                    a.query_qualities = qual
                    ob.write(a)
            pysam.index(str(path))

        tb = tmp_path / f"T_{span_mb}m.bam"
        nb = tmp_path / f"N_{span_mb}m.bam"
        make_bam(tb, 60, 0.50, 201 + span_mb)
        make_bam(nb, 40, 0.05, 202 + span_mb)  # 10% TiN of VAF 0.50
        od = tmp_path / f"out_{span_mb}m"
        res = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region=f"chrC:1-{L}", threads=4)
        tin = float(res["tin_fraction"])
        tp = sum(1 for l in gzip.open(od / "somatic.vcf.gz", "rt") if l[0] != "#" and l.split("\t")[6] == "PASS" and (int(l.split("\t")[1]) - 1) in som_set)
        min_tp = int(round(0.80 * n_som))
        assert tin > 0.04, f"Expected non-collapsed TiN at {span_mb} Mb span (20% TiN), got {tin}"
        assert tp >= min_tp, f"Expected >={min_tp}/{n_som} clustered somatic SNVs rescued at {span_mb} Mb span, got {tp}/{n_som}"


def test_v081_q25_indel_calibration_unbiased(tmp_path: Path):
    """Indel calibration eps_del[0] stays unbiased (~0.001) when 50% of read bases have Q25 quality."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(8125)
    L = 120_000
    # Random sequence (mostly repeat bin 0, avoiding tandem repeats like ACGTACGT)
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrQ\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrQ", "LN": L}]}

    def make_q25_bam(path: Path, del_rate: float, q25_frac: float, seed: int) -> None:
        rr = np.random.default_rng(seed)
        raw = tmp_path / f"{path.stem}_u.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for start in range(200, L - 200, 100):
                for k in range(30):
                    qid += 1
                    rlen = 100
                    q_char = chr(33 + 25) if rr.random() < q25_frac else "I"
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"q_{qid}"
                    a.flag = (99, 147, 83, 163)[k % 4]
                    a.reference_id = 0
                    a.reference_start = start
                    a.mapping_quality = 60
                    if del_rate > 0.0 and rr.random() < del_rate * (rlen - 20):
                        dpos = int(rr.integers(10, rlen - 10))
                        seq = ref_seq[start : start + dpos] + ref_seq[start + dpos + 1 : start + rlen + 1]
                        a.cigar = ((0, dpos), (2, 1), (0, rlen - dpos))
                    else:
                        seq = ref_seq[start : start + rlen]
                        a.cigar = ((0, rlen),)
                    a.query_sequence = seq
                    a.query_qualities = pysam.qualitystring_to_array(q_char * len(seq))
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tb = tmp_path / "T.bam"
    nb = tmp_path / "N.bam"
    # True 0.001 deletion rate per base with 50% Q25 reads; mismatched Q20/Q30 depth would double eps_del[0] to ~0.0020!
    make_q25_bam(tb, 0.001, 0.50, 301)
    make_q25_bam(nb, 0.001, 0.50, 302)
    res = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "out"), normal_bam=str(nb), region=f"chrQ:1-{L}", threads=4)
    eps_d0 = float(res["channel_summary"]["eps_del"][0])
    assert 0.0006 <= eps_d0 <= 0.00135, f"Expected unbiased eps_del[0] near 0.0010 at 50% Q25, got {eps_d0}"


def test_v081_tumor_only_deletion_no_segfault_and_mq25_calibration(tmp_path: Path):
    """Tumor-only calling with a somatic deletion does not segfault on null n_indel and keeps MQ25 indel calibration matched."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(8129)
    L = 120_000
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrTO\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrTO", "LN": L}]}

    del_pos = 60_050  # interior to start=60_000..60_100 reads
    raw = tmp_path / "to_u.bam"
    with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
        qid = 0
        for start in range(200, L - 200, 100):
            for k in range(30):
                qid += 1
                rlen = 100
                mq = 25 if rng.random() < 0.60 else 60
                a = pysam.AlignedSegment(ob.header)
                a.query_name = f"to_{qid}"
                a.flag = (99, 147, 83, 163)[k % 4]
                a.reference_id = 0
                a.reference_start = start
                a.mapping_quality = mq
                if start <= del_pos - 20 and del_pos < start + rlen - 20 and k < 15:
                    dpos = del_pos - start
                    seq = ref_seq[start : start + dpos] + ref_seq[start + dpos + 1 : start + rlen + 1]
                    a.cigar = ((0, dpos), (2, 1), (0, rlen - dpos))
                elif rng.random() < 0.001 * (rlen - 20):
                    dpos = int(rng.integers(10, rlen - 10))
                    seq = ref_seq[start : start + dpos] + ref_seq[start + dpos + 1 : start + rlen + 1]
                    a.cigar = ((0, dpos), (2, 1), (0, rlen - dpos))
                else:
                    seq = ref_seq[start : start + rlen]
                    a.cigar = ((0, rlen),)
                a.query_sequence = seq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                ob.write(a)
    tb = tmp_path / "to.bam"
    pysam.sort("-o", str(tb), str(raw))
    pysam.index(str(tb))

    with pytest.warns(UserWarning, match="tumor-only"):
        res = solvus.call_somatic(str(tb), str(fa), str(tmp_path / "out_to"), normal_bam=None, region=f"chrTO:1-{L}", threads=4)
    eps_d0 = float(res["channel_summary"]["eps_del"][0])
    assert 0.0005 <= eps_d0 <= 0.0015, f"Expected unbiased tumor-only eps_del[0] near 0.0010 at 60% MQ25, got {eps_d0}"
    kappa_d0 = float(res["channel_summary"]["kappa_del"][0])
    assert kappa_d0 > 4000.0, f"Expected matched MQ25 tumor-only kappa_del[0] > 4000, got {kappa_d0}"
    with pysam.AlignmentFile(str(tb), "rb") as chk_b:
        n_del_reads = sum(1 for r in chk_b.fetch("chrTO", del_pos - 2, del_pos + 2) if any(op == 2 for op, _ in (r.cigartuples or ())))
    assert n_del_reads >= 10, f"Test fixture bug: expected >=10 deletion reads at {del_pos}, got {n_del_reads}"
    assert (tmp_path / "out_to/somatic.vcf.gz").is_file() and (tmp_path / "out_to/summary.json").is_file()
