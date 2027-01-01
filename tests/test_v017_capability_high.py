"""Structural variants of any size, high and extreme copy number, many subclones, and focal deletions."""
from __future__ import annotations

import gzip
from pathlib import Path
import random
import re

import numpy as np
import pysam
import pytest

import solvus
from solvus.ploidy import _infer_cnv_ploidy_impl


def _make_nonrepetitive_ref(length: int, seed: int) -> str:
    rng = random.Random(seed)
    bases = "ACGT"
    out = [rng.choice(bases) for _ in range(length)]
    for i in range(4, length):
        if out[i] == out[i - 1] == out[i - 2] == out[i - 3]:
            out[i] = bases[(bases.index(out[i]) + 1) % 4]
    return "".join(out)


def _revcomp(seq: str) -> str:
    tr = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(tr)[::-1]


_QUAL_CACHE: dict[int, object] = {}


def _add_read(
    recs: list[pysam.AlignedSegment],
    hdr: pysam.AlignmentHeader,
    qname: str,
    tid: int,
    pos0: int,
    seq: str,
    cigar: list[tuple[int, int]],
    is_rev: bool,
    *,
    is_supp: bool = False,
    sa_tag: str | None = None,
    mapq: int = 60,
) -> None:
    a = pysam.AlignedSegment(hdr)
    a.query_name = qname
    a.query_sequence = seq
    flag = 16 if is_rev else 0
    if is_supp:
        flag |= 0x800
    a.flag = flag
    a.reference_id = tid
    a.reference_start = pos0
    a.mapping_quality = mapq
    a.cigartuples = cigar
    qlen = len(seq)
    qarr = _QUAL_CACHE.get(qlen)
    if qarr is None:
        qarr = pysam.qualitystring_to_array("I" * qlen)
        _QUAL_CACHE[qlen] = qarr
    a.query_qualities = qarr
    if sa_tag is not None:
        a.set_tag("SA", sa_tag)
    recs.append(a)


def _parse_vcf(vcf_path: Path) -> list[dict]:
    out = []
    with gzip.open(vcf_path, "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            kv = {}
            for item in c[7].split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    kv[k] = v
            out.append({
                "chrom": c[0], "pos1": int(c[1]), "id": c[2], "ref": c[3], "alt": c[4],
                "filter": c[6], "info": kv, "ncols": len(c),
            })
    return out


# ==============================================================================
# STRUCTURAL VARIANTS (Cross-Tile DEL/DUP/INV/BND, Tile-Edge 1,800bp SV, Tumor-Only SVs, Joint CNV-Aware SV CCF)
# ==============================================================================

def test_solvus_h1_large_del_dup_inv_bnd_paired_and_germline_null(tmp_path: Path) -> None:
    """>2.5kb <DEL>, <DUP>, >=50bp <INV>, and inter-chromosomal VCF v4.3 SVTYPE=BND + 0 germline FP."""
    ref1 = _make_nonrepetitive_ref(180_000, seed=1701)
    ref2 = _make_nonrepetitive_ref(120_000, seed=1702)
    refs = [ref1, ref2]
    names = ["chr1", "chr2"]
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref1}\n>chr2\n{ref2}\n")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(names, [len(ref1), len(ref2)])

    t_recs: list[pysam.AlignedSegment] = []
    n_recs: list[pysam.AlignedSegment] = []
    rng = random.Random(2027)
    rlen = 150

    for tid, rseq in enumerate(refs):
        for lib_i, dst in enumerate((t_recs, n_recs)):
            for pos in range(200, len(rseq) - rlen - 200, 12):
                is_rev = ((pos // 12 + lib_i) & 1) == 1
                _add_read(dst, hdr, f"bg_{tid}_{lib_i}_{pos}", tid, pos, rseq[pos : pos + rlen], [(0, rlen)], is_rev)

    # Plant 12 somatic SNVs on chr1 at ~35% VAF
    bases = "ACGT"
    for si in range(12):
        sp = 4_000 + si * 900
        alt_b = bases[(bases.index(ref1[sp]) + 1) % 4]
        for k in range(14):
            rs = sp - 45 - (k * 4)
            s = list(ref1[rs : rs + rlen])
            s[sp - rs] = alt_b
            _add_read(t_recs, hdr, f"som_snv_{si}_{k}", 0, rs, "".join(s), [(0, rlen)], (k & 1) == 1)

    def plant_split_intra(dst: list[pysam.AlignedSegment], pfx: str, mode: str, u0: int, v0: int, n_mols: int) -> None:
        for k in range(n_mols):
            L1 = 65 + (k % 5) * 4
            L2 = rlen - L1
            is_rev = (k & 1) == 1
            if mode == "DEL":
                p1, p2 = u0 - L1, v0
                seq = ref1[p1:u0] + ref1[v0 : v0 + L2]
                st = "-" if is_rev else "+"
                _add_read(dst, hdr, f"{pfx}_{k}", 0, p1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr1,{p2 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(dst, hdr, f"{pfx}_{k}", 0, p2, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{p1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "DUP":
                p1, p2 = v0 - L1, u0
                seq = ref1[p1:v0] + ref1[u0 : u0 + L2]
                st = "-" if is_rev else "+"
                _add_read(dst, hdr, f"{pfx}_{k}", 0, p1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr1,{p2 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(dst, hdr, f"{pfx}_{k}", 0, p2, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{p1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "INV":
                p1_a, p2_a = u0 - L1, v0 - L2
                seq_a = ref1[p1_a:u0] + _revcomp(ref1[p2_a:v0])
                seq_a_s = _revcomp(seq_a)
                if not is_rev:
                    _add_read(dst, hdr, f"{pfx}_a_{k}", 0, p1_a, seq_a, [(0, L1), (4, L2)], False, sa_tag=f"chr1,{p2_a + 1},-,{L2}M{L1}S,60,0;")
                    _add_read(dst, hdr, f"{pfx}_a_{k}", 0, p2_a, seq_a_s, [(0, L2), (4, L1)], True, is_supp=True, sa_tag=f"chr1,{p1_a + 1},+,{L1}M{L2}S,60,0;")
                else:
                    _add_read(dst, hdr, f"{pfx}_a_{k}", 0, p2_a, seq_a_s, [(0, L2), (4, L1)], False, sa_tag=f"chr1,{p1_a + 1},-,{L1}M{L2}S,60,0;")
                    _add_read(dst, hdr, f"{pfx}_a_{k}", 0, p1_a, seq_a, [(0, L1), (4, L2)], True, is_supp=True, sa_tag=f"chr1,{p2_a + 1},+,{L2}M{L1}S,60,0;")
                p1_b, p2_b = u0, v0
                seq_f_u = _revcomp(ref1[p1_b : p1_b + L1]) + ref1[p2_b : p2_b + L2]
                seq_b_u = _revcomp(seq_f_u)
                if not is_rev:
                    _add_read(dst, hdr, f"{pfx}_b_{k}", 0, p1_b, seq_b_u, [(4, L2), (0, L1)], True, sa_tag=f"chr1,{p2_b + 1},+,{L1}S{L2}M,60,0;")
                    _add_read(dst, hdr, f"{pfx}_b_{k}", 0, p2_b, seq_f_u, [(4, L1), (0, L2)], False, is_supp=True, sa_tag=f"chr1,{p1_b + 1},-,{L2}S{L1}M,60,0;")
                else:
                    _add_read(dst, hdr, f"{pfx}_b_{k}", 0, p2_b, seq_f_u, [(4, L1), (0, L2)], True, sa_tag=f"chr1,{p1_b + 1},+,{L2}S{L1}M,60,0;")
                    _add_read(dst, hdr, f"{pfx}_b_{k}", 0, p1_b, seq_b_u, [(4, L2), (0, L1)], False, is_supp=True, sa_tag=f"chr1,{p2_b + 1},-,{L1}S{L2}M,60,0;")

    def plant_bnd(dst: list[pysam.AlignedSegment], pfx: str, u1_0: int, v2_0: int, n_mols: int) -> None:
        for k in range(n_mols):
            L1 = 68 + (k % 5) * 4
            L2 = rlen - L1
            is_rev = (k & 1) == 1
            st = "-" if is_rev else "+"
            p1 = u1_0 - L1
            seq = ref1[p1:u1_0] + ref2[v2_0 : v2_0 + L2]
            _add_read(dst, hdr, f"{pfx}_{k}", 0, p1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr2,{v2_0 + 1},{st},{L1}S{L2}M,60,0;")
            _add_read(dst, hdr, f"{pfx}_{k}", 1, v2_0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{p1 + 1},{st},{L1}M{L2}S,60,0;")

    plant_split_intra(t_recs, "som_del6k", "DEL", 25_000, 31_000, 12)
    plant_split_intra(t_recs, "som_dup9k", "DUP", 55_000, 64_000, 12)
    plant_split_intra(t_recs, "som_inv7k", "INV", 85_000, 92_000, 10)
    plant_split_intra(t_recs, "som_inv400", "INV", 104_000, 104_400, 10)
    plant_bnd(t_recs, "som_bnd", 115_000, 60_000, 12)
    # Normal-only & normal-first germline SVs -> must never crash on empty tumor coords and produce ZERO PASS calls
    plant_split_intra(n_recs, "norm_only_del", "DEL", 10_000, 14_000, 8)
    plant_split_intra(t_recs, "germ_t_del", "DEL", 135_000, 143_000, 12)
    plant_split_intra(n_recs, "germ_n_del", "DEL", 134_999, 143_000, 12)
    plant_bnd(t_recs, "germ_t_bnd", 155_000, 90_000, 12)
    plant_bnd(n_recs, "germ_n_bnd", 155_000, 90_000, 12)

    tbam = tmp_path / "tumor.bam"
    nbam = tmp_path / "normal.bam"
    for p, recs in ((tbam, t_recs), (nbam, n_recs)):
        recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(str(p), "wb", header=hdr) as out_f:
            for r in recs:
                out_f.write(r)
        pysam.index(str(p))

    out_dir = tmp_path / "out_paired"
    solvus.call_somatic(str(tbam), str(fa), str(out_dir), normal_bam=str(nbam), threads=2)
    pass_svs = [r for r in _parse_vcf(out_dir / "somatic.vcf.gz") if r["filter"] == "PASS" and "SVTYPE" in r["info"]]
    assert any(r["alt"] == "<DEL>" and r["pos1"] == 25_000 and int(r["info"]["END"]) == 31_000 for r in pass_svs)
    assert any(r["alt"] == "<DUP>" and abs(r["pos1"] - 55_000) <= 2 and int(r["info"]["END"]) == 64_000 for r in pass_svs)
    assert any(r["alt"] == "<INV>" and abs(r["pos1"] - 85_000) <= 2 and abs(int(r["info"]["END"]) - 92_000) <= 2 for r in pass_svs)
    assert any(r["alt"] == "<INV>" and abs(r["pos1"] - 104_000) <= 2 and abs(int(r["info"]["END"]) - 104_400) <= 2 for r in pass_svs)
    bnds = [r for r in pass_svs if r["info"]["SVTYPE"] == "BND"]
    assert len(bnds) == 2
    by_id = {r["id"]: r for r in bnds}
    for r in bnds:
        assert r["info"]["MATEID"] in by_id and r["ncols"] == 11
    assert any(r["chrom"] == "chr1" and r["pos1"] == 115_000 and "[chr2:60001[" in r["alt"] for r in bnds)
    assert not any(abs(r["pos1"] - 135_000) <= 200 or abs(r["pos1"] - 155_000) <= 200 for r in pass_svs)


def test_solvus_h1_tile_edge_1800bp_sv_crossing_200kb_boundary(tmp_path: Path) -> None:
    """1,800 bp somatic deletion crossing the exact 200,000 bp tile boundary (199,200..201,000)."""
    ref = _make_nonrepetitive_ref(420_000, seed=1801)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(["chr1"], [len(ref)])

    t_recs: list[pysam.AlignedSegment] = []
    n_recs: list[pysam.AlignedSegment] = []
    rlen = 150
    for lib_i, dst in enumerate((t_recs, n_recs)):
        for pos in range(200, len(ref) - rlen - 200, 12):
            is_rev = ((pos // 12 + lib_i) & 1) == 1
            _add_read(dst, hdr, f"bg_{lib_i}_{pos}", 0, pos, ref[pos : pos + rlen], [(0, rlen)], is_rev)

    # Plant 10 somatic SNVs so NoiseField & gap::Model see an active somatic tumor
    bases = "ACGT"
    for si in range(10):
        sp = 20_000 + si * 15_000
        alt_b = bases[(bases.index(ref[sp]) + 1) % 4]
        for k in range(12):
            rs = sp - 45 - (k * 4)
            s = list(ref[rs : rs + rlen])
            s[sp - rs] = alt_b
            _add_read(t_recs, hdr, f"snv_{si}_{k}", 0, rs, "".join(s), [(0, rlen)], (k & 1) == 1)

    # Plant 1,800 bp somatic deletion at [199,200 .. 201,000) straddling kTile = 200,000!
    u0, v0 = 199_200, 201_000
    for k in range(14):
        L1 = 66 + (k % 5) * 4
        L2 = rlen - L1
        is_rev = (k & 1) == 1
        st = "-" if is_rev else "+"
        p1, p2 = u0 - L1, v0
        seq = ref[p1:u0] + ref[v0 : v0 + L2]
        _add_read(t_recs, hdr, f"edge_del1800_{k}", 0, p1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr1,{p2 + 1},{st},{L1}S{L2}M,60,0;")
        _add_read(t_recs, hdr, f"edge_del1800_{k}", 0, p2, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{p1 + 1},{st},{L1}M{L2}S,60,0;")

    tbam = tmp_path / "t_edge.bam"
    nbam = tmp_path / "n_edge.bam"
    for p, recs in ((tbam, t_recs), (nbam, n_recs)):
        recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(str(p), "wb", header=hdr) as out_f:
            for r in recs:
                out_f.write(r)
        pysam.index(str(p))

    out_dir = tmp_path / "out_edge"
    solvus.call_somatic(str(tbam), str(fa), str(out_dir), normal_bam=str(nbam), threads=2)
    recs_out = [r for r in _parse_vcf(out_dir / "somatic.vcf.gz") if r["filter"] == "PASS"]
    edge_hits = [
        r for r in recs_out
        if abs(r["pos1"] - 199_200) <= 5 and abs((len(r["ref"]) - len(r["alt"])) - 1800) <= 5
    ]
    assert len(edge_hits) == 1, f"Expected 1,800 bp tile-edge DEL at 199,200; got: {recs_out}"


def test_solvus_h1_tumor_only_somatic_sv_del_dup_inv_bnd_and_diploid_null(tmp_path: Path) -> None:
    """Tumor-Only mode calls somatic >2.5kb DEL/DUP/INV/BND while returning 0 PASS SVs on a pure diploid normal."""
    ref1 = _make_nonrepetitive_ref(180_000, seed=1901)
    ref2 = _make_nonrepetitive_ref(120_000, seed=1902)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref1}\n>chr2\n{ref2}\n")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(["chr1", "chr2"], [len(ref1), len(ref2)])

    t_recs: list[pysam.AlignedSegment] = []
    n_null_recs: list[pysam.AlignedSegment] = []
    rlen = 150

    # ~50x intact coverage
    for tid, rseq in enumerate((ref1, ref2)):
        for dst in (t_recs, n_null_recs):
            for pos in range(200, len(rseq) - rlen - 200, 3):
                is_rev = ((pos // 3) & 1) == 1
                _add_read(dst, hdr, f"bg_{tid}_{pos}", tid, pos, rseq[pos : pos + rlen], [(0, rlen)], is_rev)

    # Plant germline het SNPs (50% VAF) in BOTH tumor and diploid normal
    bases = "ACGT"
    germ_lines = ["##fileformat=VCFv4.2", "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    for gi in range(60):
        gp = 2_000 + gi * 2_500
        if gp >= len(ref1) - 1000:
            break
        alt_b = bases[(bases.index(ref1[gp]) + 1) % 4]
        germ_lines.append(f"chr1\t{gp + 1}\t.\t{ref1[gp]}\t{alt_b}\t.\tPASS\tAF=0.35")
        for dst in (t_recs, n_null_recs):
            for k in range(25):
                rs = gp - 50 - (k * 2)
                s = list(ref1[rs : rs + rlen])
                s[gp - rs] = alt_b
                _add_read(dst, hdr, f"ghet_{gi}_{k}", 0, rs, "".join(s), [(0, rlen)], (k & 1) == 1)

    # Plant 20 somatic SNVs in tumor ONLY at ~22% VAF (14 alt reads on ~50 ref = 22%)
    for si in range(20):
        sp = 3_100 + si * 7_000
        if sp >= len(ref1) - 1000:
            break
        alt_b = bases[(bases.index(ref1[sp]) + 2) % 4]
        for k in range(14):
            rs = sp - 45 - (k * 3)
            s = list(ref1[rs : rs + rlen])
            s[sp - rs] = alt_b
            _add_read(t_recs, hdr, f"tosom_{si}_{k}", 0, rs, "".join(s), [(0, rlen)], (k & 1) == 1)

    def add_sv(dst: list[pysam.AlignedSegment], pfx: str, mode: str, u0: int, v0: int, n_mols: int) -> None:
        for k in range(n_mols):
            L1 = 68 + (k % 5) * 3
            L2 = rlen - L1
            is_rev = (k & 1) == 1
            st = "-" if is_rev else "+"
            if mode == "DEL":
                seq = ref1[u0 - L1 : u0] + ref1[v0 : v0 + L2]
                _add_read(dst, hdr, f"{pfx}_{k}", 0, u0 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr1,{v0 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(dst, hdr, f"{pfx}_{k}", 0, v0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{u0 - L1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "DUP":
                seq = ref1[v0 - L1 : v0] + ref1[u0 : u0 + L2]
                _add_read(dst, hdr, f"{pfx}_{k}", 0, v0 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr1,{u0 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(dst, hdr, f"{pfx}_{k}", 0, u0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{v0 - L1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "BND":
                seq = ref1[u0 - L1 : u0] + ref2[v0 : v0 + L2]
                _add_read(dst, hdr, f"{pfx}_{k}", 0, u0 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr2,{v0 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(dst, hdr, f"{pfx}_{k}", 1, v0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{u0 - L1 + 1},{st},{L1}M{L2}S,60,0;")

    # Somatic SVs in tumor at ~20% VAF (13 alt molecules)
    add_sv(t_recs, "to_del", "DEL", 30_000, 36_500, 13)
    add_sv(t_recs, "to_dup", "DUP", 60_000, 68_500, 13)
    add_sv(t_recs, "to_bnd", "BND", 110_000, 50_000, 13)

    # Germline 50% VAF SV in diploid normal null (45 alt molecules against ~50 ref = ~47% VAF)
    add_sv(n_null_recs, "dip_germ_del", "DEL", 140_000, 148_000, 45)

    gvcf_raw = tmp_path / "germ.vcf"
    gvcf_gz = tmp_path / "germ.vcf.gz"
    gvcf_raw.write_text("\n".join(germ_lines) + "\n")
    pysam.tabix_compress(str(gvcf_raw), str(gvcf_gz), force=True)
    pysam.tabix_index(str(gvcf_gz), preset="vcf", force=True)

    tbam = tmp_path / "to_tumor.bam"
    nbam_null = tmp_path / "to_diploid_null.bam"
    for p, recs in ((tbam, t_recs), (nbam_null, n_null_recs)):
        recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(str(p), "wb", header=hdr) as out_f:
            for r in recs:
                out_f.write(r)
        pysam.index(str(p))

    out_to = tmp_path / "out_to"
    with pytest.warns(UserWarning, match="tumor-only"):
        solvus.call_somatic(str(tbam), str(fa), str(out_to), germline_vcf=str(gvcf_gz), threads=2)
    to_svs = [r for r in _parse_vcf(out_to / "somatic.vcf.gz") if r["filter"] == "PASS" and "SVTYPE" in r["info"]]
    assert any(r["alt"] == "<DEL>" and r["pos1"] == 30_000 for r in to_svs)
    assert any(r["alt"] == "<DUP>" and abs(r["pos1"] - 60_000) <= 2 for r in to_svs)
    assert any(r["info"]["SVTYPE"] == "BND" and r["chrom"] == "chr1" and r["pos1"] == 110_000 for r in to_svs)

    # Pure diploid normal in Tumor-Only mode WITHOUT germline VCF -> ZERO false SVs!
    out_null = tmp_path / "out_to_null"
    with pytest.warns(UserWarning, match="tumor-only"):
        solvus.call_somatic(str(nbam_null), str(fa), str(out_null), threads=2)
    null_svs = [r for r in _parse_vcf(out_null / "somatic.vcf.gz") if r["filter"] == "PASS" and "SVTYPE" in r["info"]]
    assert null_svs == []


def test_solvus_h1_joint_cnv_aware_sv_ccf_clonal_vs_subclonal(tmp_path: Path) -> None:
    """Joint purity + allele-specific CNV-aware SV CCF & MULT across DEL, DUP, INV, and paired BND."""
    L_chr = 600_000
    refs = [_make_nonrepetitive_ref(L_chr, seed=2100 + i) for i in range(3)]
    names = ["chr1", "chr2", "chr3"]
    fa = tmp_path / "ref.fa"
    fa.write_text("".join(f">{nm}\n{sq}\n" for nm, sq in zip(names, refs)))
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(names, [L_chr] * 3)

    t_recs: list[pysam.AlignedSegment] = []
    n_recs: list[pysam.AlignedSegment] = []
    rng = random.Random(2109)
    rlen = 240
    bases = "ACGT"

    # 60%-purity aneuploid tumor:
    # chr1: [0..220k) (2,1) CN=3; [220k..420k) (2,0) CN=2 (clonal 200kb DEL); [420k..600k) (2,1) CN=3
    # chr2: [0..600k) (3,1) CN=4
    # chr3: [0..600k) (1,1) CN=2
    def local_state(tid: int, pos: int) -> tuple[int, int]:
        if tid == 0:
            return (2, 0) if 220_000 <= pos < 420_000 else (2, 1)
        if tid == 1:
            return (3, 1)
        return (1, 1)

    het_alt: dict[tuple[int, int], tuple[str, int]] = {}
    for tid in range(3):
        for pos in range(5_000, L_chr - 5_000, 4_000):
            het_alt[(tid, pos)] = (bases[(bases.index(refs[tid][pos]) + 1) % 4], rng.randint(0, 1))

    som_snv: dict[tuple[int, int], tuple[str, float]] = {}
    for s_i in range(25):
        pos = 12_000 + s_i * 22_000
        if pos < L_chr - 10_000:
            som_snv[(2, pos)] = (bases[(bases.index(refs[2][pos]) + 2) % 4], 1.0)
    for s_i in range(15):
        pos = 14_000 + s_i * 35_000
        if pos < L_chr - 10_000:
            som_snv[(2, pos)] = (bases[(bases.index(refs[2][pos]) + 3) % 4], 0.35)

    def mut_seq(tid: int, rs: int, is_tumor: bool, is_maj: bool, u_rnd: float) -> str:
        s = list(refs[tid][rs : rs + rlen])
        p_lo = ((rs // 4_000) * 4_000) + 1_000
        for gp in (p_lo - 4_000, p_lo, p_lo + 4_000):
            h = het_alt.get((tid, gp))
            if h is not None and rs <= gp < rs + rlen:
                if (h[1] == 1 and is_maj) or (h[1] == 0 and not is_maj):
                    s[gp - rs] = h[0]
        if is_tumor:
            for off in range(rlen):
                hit = som_snv.get((tid, rs + off))
                if hit is not None and is_maj and u_rnd < hit[1]:
                    s[off] = hit[0]
        return "".join(s)

    for tid in range(3):
        for pos in range(200, L_chr - rlen - 200, 8):
            is_rev = ((pos // 8) & 1) == 1
            _add_read(n_recs, hdr, f"n_{tid}_{pos}", tid, pos, mut_seq(tid, pos, False, ((pos // 8) & 1) == 0, 1.0), [(0, rlen)], is_rev)
            na, nb = local_state(tid, pos)
            d_eff = 0.60 * (na + nb) + 0.80
            n_copies = int(d_eff * 0.5) + (1 if rng.random() < (d_eff * 0.5 - int(d_eff * 0.5)) else 0)
            p_tum = (0.60 * (na + nb)) / d_eff
            p_maj_t = na / max(1, na + nb)
            for ci in range(n_copies):
                # At clonal INV (chr3:120k, 129k) or clonal BND (chr1:100k, chr2:250k), tumor copy A is rearranged (not intact ref)!
                is_t = rng.random() < p_tum
                is_m = (rng.random() < p_maj_t) if is_t else (rng.random() < 0.5)
                if is_t and is_m:
                    if tid == 0 and (pos < 220_000 < pos + rlen or pos < 420_000 < pos + rlen):
                        continue
                    if tid == 2 and (pos < 120_000 < pos + rlen or pos < 129_000 < pos + rlen):
                        continue
                    if (tid == 0 and pos < 100_000 < pos + rlen) or (tid == 1 and pos < 250_000 < pos + rlen):
                        continue
                _add_read(t_recs, hdr, f"t_{tid}_{pos}_{ci}", tid, pos, mut_seq(tid, pos, is_t, is_m, rng.random()), [(0, rlen)], ((pos + ci) & 1) == 1)

    def plant_sv(pfx: str, tid: int, mode: str, u0: int, v0: int, n_mols: int) -> None:
        ch = names[tid]
        rseq = refs[tid]
        for k in range(n_mols):
            L1 = 68 + (k % 5) * 3
            L2 = rlen - L1
            is_rev = (k & 1) == 1
            st = "-" if is_rev else "+"
            if mode == "DEL":
                seq = rseq[u0 - L1 : u0] + rseq[v0 : v0 + L2]
                _add_read(t_recs, hdr, f"{pfx}_{k}", tid, u0 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"{ch},{v0 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(t_recs, hdr, f"{pfx}_{k}", tid, v0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"{ch},{u0 - L1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "DUP":
                seq = rseq[v0 - L1 : v0] + rseq[u0 : u0 + L2]
                _add_read(t_recs, hdr, f"{pfx}_{k}", tid, v0 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"{ch},{u0 + 1},{st},{L1}S{L2}M,60,0;")
                _add_read(t_recs, hdr, f"{pfx}_{k}", tid, u0, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"{ch},{v0 - L1 + 1},{st},{L1}M{L2}S,60,0;")
            elif mode == "INV":
                p1_a, p2_a = u0 - L1, v0 - L2
                seq_a = rseq[p1_a:u0] + _revcomp(rseq[p2_a:v0])
                seq_a_s = _revcomp(seq_a)
                if not is_rev:
                    _add_read(t_recs, hdr, f"{pfx}_a_{k}", tid, p1_a, seq_a, [(0, L1), (4, L2)], False, sa_tag=f"{ch},{p2_a + 1},-,{L2}M{L1}S,60,0;")
                    _add_read(t_recs, hdr, f"{pfx}_a_{k}", tid, p2_a, seq_a_s, [(0, L2), (4, L1)], True, is_supp=True, sa_tag=f"{ch},{p1_a + 1},+,{L1}M{L2}S,60,0;")
                else:
                    _add_read(t_recs, hdr, f"{pfx}_a_{k}", tid, p2_a, seq_a_s, [(0, L2), (4, L1)], False, sa_tag=f"{ch},{p1_a + 1},-,{L1}M{L2}S,60,0;")
                    _add_read(t_recs, hdr, f"{pfx}_a_{k}", tid, p1_a, seq_a, [(0, L1), (4, L2)], True, is_supp=True, sa_tag=f"{ch},{p2_a + 1},+,{L2}M{L1}S,60,0;")
                p1_b, p2_b = u0, v0
                seq_f_u = _revcomp(rseq[p1_b : p1_b + L1]) + rseq[p2_b : p2_b + L2]
                seq_b_u = _revcomp(seq_f_u)
                if not is_rev:
                    _add_read(t_recs, hdr, f"{pfx}_b_{k}", tid, p1_b, seq_b_u, [(4, L2), (0, L1)], True, sa_tag=f"{ch},{p2_b + 1},+,{L1}S{L2}M,60,0;")
                    _add_read(t_recs, hdr, f"{pfx}_b_{k}", tid, p2_b, seq_f_u, [(4, L1), (0, L2)], False, is_supp=True, sa_tag=f"{ch},{p1_b + 1},-,{L2}S{L1}M,60,0;")
                else:
                    _add_read(t_recs, hdr, f"{pfx}_b_{k}", tid, p2_b, seq_f_u, [(4, L1), (0, L2)], True, sa_tag=f"{ch},{p1_b + 1},+,{L2}S{L1}M,60,0;")
                    _add_read(t_recs, hdr, f"{pfx}_b_{k}", tid, p1_b, seq_b_u, [(4, L2), (0, L1)], False, is_supp=True, sa_tag=f"{ch},{p2_b + 1},-,{L1}S{L2}M,60,0;")

    plant_sv("clonal_del", 0, "DEL", 220_000, 420_000, 12)
    plant_sv("clonal_dup", 1, "DUP", 150_000, 162_000, 11)
    plant_sv("clonal_inv", 2, "INV", 120_000, 129_000, 9)
    plant_sv("sub_del", 2, "DEL", 350_000, 357_000, 4)
    for k in range(12):
        L1 = 68 + (k % 5) * 3
        L2 = rlen - L1
        is_rev = (k & 1) == 1
        st = "-" if is_rev else "+"
        seq = refs[0][100_000 - L1 : 100_000] + refs[1][250_000 : 250_000 + L2]
        _add_read(t_recs, hdr, f"clonal_bnd_{k}", 0, 100_000 - L1, seq, [(0, L1), (4, L2)], is_rev, sa_tag=f"chr2,250001,{st},{L1}S{L2}M,60,0;")
        _add_read(t_recs, hdr, f"clonal_bnd_{k}", 1, 250_000, seq, [(4, L1), (0, L2)], is_rev, is_supp=True, sa_tag=f"chr1,{100_000 - L1 + 1},{st},{L1}M{L2}S,60,0;")

    tbam = tmp_path / "t_ccf.bam"
    nbam = tmp_path / "n_ccf.bam"
    for p, recs in ((tbam, t_recs), (nbam, n_recs)):
        recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(str(p), "wb", header=hdr) as out_f:
            for r in recs:
                out_f.write(r)
        pysam.index(str(p))

    out_dir = tmp_path / "out_ccf"
    summary = solvus.call_somatic(str(tbam), str(fa), str(out_dir), normal_bam=str(nbam), threads=2)
    assert 0.50 <= summary["purity"] <= 0.70

    svs = [r for r in _parse_vcf(out_dir / "somatic.vcf.gz") if r["filter"] == "PASS" and "SVTYPE" in r["info"]]
    del_c = [r for r in svs if r["chrom"] == "chr1" and r["info"]["SVTYPE"] == "DEL" and abs(r["pos1"] - 220_000) <= 5][0]
    dup_c = [r for r in svs if r["chrom"] == "chr2" and r["info"]["SVTYPE"] == "DUP" and abs(r["pos1"] - 150_000) <= 5][0]
    inv_c = [r for r in svs if r["chrom"] == "chr3" and r["info"]["SVTYPE"] == "INV" and abs(r["pos1"] - 120_000) <= 5][0]
    bnds_c = [r for r in svs if r["info"]["SVTYPE"] == "BND"]
    sub_c = [r for r in svs if r["chrom"] == "chr3" and r["info"]["SVTYPE"] == "DEL" and abs(r["pos1"] - 350_000) <= 5][0]

    assert float(del_c["info"]["CCF"]) >= 0.80 and int(del_c["info"]["MULT"]) == 1
    assert float(dup_c["info"]["CCF"]) >= 0.80 and int(dup_c["info"]["MULT"]) == 1
    assert float(inv_c["info"]["CCF"]) >= 0.80 and int(inv_c["info"]["MULT"]) == 1
    assert len(bnds_c) == 2 and float(bnds_c[0]["info"]["CCF"]) == float(bnds_c[1]["info"]["CCF"]) >= 0.80
    assert 0.20 <= float(sub_c["info"]["CCF"]) <= 0.60 and float(sub_c["info"]["CCF"]) < float(del_c["info"]["CCF"]) - 0.25


# ==============================================================================
# COPY NUMBER, PLOIDY AND SUBCLONES (CN=32/60 ecDNA, Near-Haploid psi=1.15 & Pentaploid psi=5.4, 7-Clone BIC, 30kb Focal CDKN2A Homdel)
# ==============================================================================

def test_solvus_h2_high_copy_ecdna_cn32_and_cn60() -> None:
    """High-copy focal ecDNA oncogene amplifications (CN = 32 and CN = 60) are accurately resolved."""
    rng = np.random.default_rng(17021)
    rho = 0.70
    c_true = np.array([32, 60, 2, 2, 3, 1, 2, 2, 3, 2, 1, 2, 2], dtype=np.float64)
    na_true = np.array([31, 59, 1, 1, 2, 1, 1, 1, 2, 1, 1, 1, 1], dtype=np.float64)
    w = np.array([0.0, 0.0] + [1e6] * 11, dtype=np.float64)
    psi_bulk = float(np.mean(c_true[2:]))
    dg = rho * psi_bulk + 2.0 * (1.0 - rho)
    ds = rho * c_true + 2.0 * (1.0 - rho)
    lrr = np.log2(ds / dg) + rng.normal(0.0, 0.012, size=c_true.size)
    se = np.full(c_true.size, 0.012)
    sseg, sdp, salt = [], [], []
    for s in range(c_true.size):
        p_m = (rho * na_true[s] + (1.0 - rho)) / ds[s]
        d_s = rng.integers(90, 120, size=60)
        k_s = rng.binomial(d_s, np.where(rng.integers(0, 2, size=60) == 1, p_m, 1.0 - p_m))
        sseg.extend([s] * 60)
        sdp.extend(d_s.tolist())
        salt.extend(k_s.tolist())

    res = _infer_cnv_ploidy_impl(lrr, w, np.asarray(sseg), np.asarray(sdp), np.asarray(salt), seg_lrr_se=se)
    assert abs(float(res["purity"]) - rho) <= 0.04
    assert 30 <= int(res["total_cn"][0]) <= 34 and int(res["n_minor"][0]) == 1
    assert 56 <= int(res["total_cn"][1]) <= 64 and int(res["n_minor"][1]) == 1


def test_solvus_h2_near_haploid_and_pentaploid_domains() -> None:
    """Near-haploid (psi = 1.15) and pentaploid+ (psi = 5.40) karyotypes are inferred cleanly."""
    rng = np.random.default_rng(17022)

    # Near-haploid: 17 segments at (1, 0) + 3 segments at (1, 1) -> psi = 1.15
    rho_h = 0.75
    na_h = np.ones(20, dtype=np.float64)
    nb_h = np.array([0] * 17 + [1] * 3, dtype=np.float64)
    ct_h = na_h + nb_h
    psi_h = float(np.mean(ct_h))
    dg_h = rho_h * psi_h + 2.0 * (1.0 - rho_h)
    ds_h = rho_h * ct_h + 2.0 * (1.0 - rho_h)
    lrr_h = np.log2(ds_h / dg_h) + rng.normal(0.0, 0.01, size=20)
    w_h = np.full(20, 1e6)
    se_h = np.full(20, 0.01)
    sseg_h, sdp_h, salt_h = [], [], []
    for s in range(20):
        p_m = (rho_h * na_h[s] + (1.0 - rho_h)) / ds_h[s]
        d_s = rng.integers(90, 120, size=60)
        k_s = rng.binomial(d_s, np.where(rng.integers(0, 2, size=60) == 1, p_m, 1.0 - p_m))
        sseg_h.extend([s] * 60); sdp_h.extend(d_s.tolist()); salt_h.extend(k_s.tolist())
    vseg_h = np.repeat(np.arange(20), 4)
    vdp_h = np.full(80, 110, dtype=np.int32)
    valt_h = rng.binomial(vdp_h, rho_h / ds_h[vseg_h])
    res_h = _infer_cnv_ploidy_impl(lrr_h, w_h, np.asarray(sseg_h), np.asarray(sdp_h), np.asarray(salt_h), snv_seg=vseg_h, snv_dp_t=vdp_h, snv_alt_t=valt_h, seg_lrr_se=se_h)
    assert 1.05 <= float(res_h["ploidy"]) <= 1.25

    # Pentaploid+: 12 segments at (4, 1) + 8 segments at (4, 2) -> psi = 5.40 with pre-WGD m=4 + post-WGD m=1 SNVs
    rho_p = 0.80
    na_p = np.full(20, 4.0, dtype=np.float64)
    nb_p = np.array([1] * 12 + [2] * 8, dtype=np.float64)
    ct_p = na_p + nb_p
    psi_p = float(np.mean(ct_p))
    dg_p = rho_p * psi_p + 2.0 * (1.0 - rho_p)
    ds_p = rho_p * ct_p + 2.0 * (1.0 - rho_p)
    lrr_p = np.log2(ds_p / dg_p) + rng.normal(0.0, 0.01, size=20)
    w_p = np.full(20, 1e6)
    se_p = np.full(20, 0.01)
    sseg_p, sdp_p, salt_p = [], [], []
    for s in range(20):
        p_m = (rho_p * na_p[s] + (1.0 - rho_p)) / ds_p[s]
        d_s = rng.integers(120, 150, size=80)
        k_s = rng.binomial(d_s, np.where(rng.integers(0, 2, size=80) == 1, p_m, 1.0 - p_m))
        sseg_p.extend([s] * 80); sdp_p.extend(d_s.tolist()); salt_p.extend(k_s.tolist())
    vseg_p = np.repeat(np.arange(20), 6)
    vdp_p = np.full(120, 150, dtype=np.int32)
    vm_p = np.where(np.arange(120) % 2 == 0, 4, 1)
    valt_p = rng.binomial(vdp_p, (rho_p * vm_p) / ds_p[vseg_p])
    res_p = _infer_cnv_ploidy_impl(lrr_p, w_p, np.asarray(sseg_p), np.asarray(sdp_p), np.asarray(salt_p), snv_seg=vseg_p, snv_dp_t=vdp_p, snv_alt_t=valt_p, seg_lrr_se=se_p)
    assert 5.20 <= float(res_p["ploidy"]) <= 5.60


def test_solvus_h2_polyclonal_7_clone_bic_mixture() -> None:
    """Clonal subpopulation selection stops strictly by BIC without the hard n_clones < 5 cap."""
    rng = np.random.default_rng(17023)
    rho = 0.90
    na = np.array([2, 2] + [1] * 8, dtype=np.float64)
    nb = np.ones(10, dtype=np.float64)
    ct = na + nb
    dg = rho * float(np.mean(ct)) + 2.0 * (1.0 - rho)
    ds = rho * ct + 2.0 * (1.0 - rho)
    lrr = np.log2(ds / dg)
    w = np.full(10, 1e6)
    se = np.full(10, 0.01)
    sseg, sdp, salt = [], [], []
    for s in range(10):
        p_m = (rho * na[s] + (1.0 - rho)) / ds[s]
        d_s = np.full(60, 120, dtype=np.int32)
        k_s = rng.binomial(d_s, np.where(rng.integers(0, 2, size=60) == 1, p_m, 1.0 - p_m))
        sseg.extend([s] * 60); sdp.extend(d_s.tolist()); salt.extend(k_s.tolist())

    ccfs_true = [1.0, 0.84, 0.70, 0.56, 0.42, 0.28, 0.14]
    vseg, vdp, valt = [], [], []
    for c_phi in ccfs_true:
        for _ in range(90):
            s_i = int(rng.integers(2, 10))
            d_i = 900
            k_i = int(rng.binomial(d_i, (rho * c_phi) / ds[s_i]))
            vseg.append(s_i); vdp.append(d_i); valt.append(k_i)

    res_7 = _infer_cnv_ploidy_impl(lrr, w, np.asarray(sseg), np.asarray(sdp), np.asarray(salt), snv_seg=np.asarray(vseg), snv_dp_t=np.asarray(vdp), snv_alt_t=np.asarray(valt), seg_lrr_se=se)
    assert 6 <= int(res_7["n_clones"]) <= 8, f"Expected ~7 BIC clones (>5), got {res_7['n_clones']}: {res_7['clone_ccfs']}"


def test_solvus_h2_focal_30kb_cdkn2a_homdel_and_diploid_null_end_to_end(tmp_path: Path) -> None:
    """End-to-end call_somatic resolves a 30 kb focal CDKN2A homozygous deletion (CN=0) while keeping 0 false CNVs on diploid normal."""
    L_chr = 1_400_000
    ref = _make_nonrepetitive_ref(L_chr, seed=17024)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr9\n{ref}\n")
    pysam.faidx(str(fa))
    hdr = pysam.AlignmentHeader.from_references(["chr9"], [L_chr])

    t_recs: list[pysam.AlignedSegment] = []
    n1_recs: list[pysam.AlignedSegment] = []
    n2_recs: list[pysam.AlignedSegment] = []
    rng = random.Random(17025)
    rlen = 250
    bases = "ACGT"

    # Purity = 70%:
    # [0..350k): (2, 1) CN = 3; [350k..700k): (1, 0) CN = 1 LOH;
    # [700k..1,400k): (1, 1) CN = 2 EXCEPT focal 30 kb CDKN2A homdel [920,000 .. 950,000) where tumor CN = (0, 0)!
    het_alt: dict[int, tuple[str, int]] = {}
    for pos in range(1_200, L_chr - 1_200, 1_200):
        het_alt[pos] = (bases[(bases.index(ref[pos]) + 1) % 4], rng.randint(0, 1))

    def build_seq(rs: int, is_maj: bool) -> str:
        s = list(ref[rs : rs + rlen])
        base_g = (rs // 1_200) * 1_200
        for gp in (base_g, base_g + 1_200):
            h = het_alt.get(gp)
            if h is not None and rs <= gp < rs + rlen:
                if (h[1] == 1 and is_maj) or (h[1] == 0 and not is_maj):
                    s[gp - rs] = h[0]
        return "".join(s)

    rho = 0.70
    for pos in range(200, L_chr - rlen - 200, 10):
        # Matched normal 1 & normal 2 (~25x = 1,000 reads per 10 kb bin)
        _add_read(n1_recs, hdr, f"n1_{pos}", 0, pos, build_seq(pos, ((pos // 10) & 1) == 0), [(0, rlen)], ((pos // 10) & 1) == 1)
        _add_read(n2_recs, hdr, f"n2_{pos}", 0, pos, build_seq(pos, ((pos // 10) & 1) == 1), [(0, rlen)], ((pos // 10) & 1) == 0)

        # Tumor: 30 kb focal homdel at [920,000 .. 950,000) -> na=0, nb=0 (only 30% stromal reads remain!)
        if 920_000 <= pos < 950_000:
            na, nb = 0, 0
        elif pos < 350_000:
            na, nb = 2, 1
        elif pos < 700_000:
            na, nb = 1, 0
        else:
            na, nb = 1, 1
        d_eff = rho * (na + nb) + 2.0 * (1.0 - rho)  # 0.60 in homdel vs 2.00 diploid vs 2.70 gain
        mean_reads = d_eff * 0.5
        n_r = int(mean_reads) + (1 if rng.random() < (mean_reads - int(mean_reads)) else 0)
        p_t = (rho * (na + nb)) / d_eff if (na + nb) > 0 else 0.0
        p_m = na / max(1, na + nb)
        for ci in range(n_r):
            is_t = rng.random() < p_t
            is_m = (rng.random() < p_m) if is_t else (rng.random() < 0.5)
            _add_read(t_recs, hdr, f"tf_{pos}_{ci}", 0, pos, build_seq(pos, is_m), [(0, rlen)], ((pos + ci) & 1) == 1)

    # Plant 15 clonal somatic SNVs in tumor so SNV + CNV signal is realistic
    for si in range(15):
        sp = 40_000 + si * 55_000
        if 915_000 <= sp <= 955_000 or sp >= L_chr - 2_000:
            continue
        alt_b = bases[(bases.index(ref[sp]) + 2) % 4]
        for k in range(10):
            rs = sp - 60 - k * 6
            s = list(build_seq(rs, True))
            s[sp - rs] = alt_b
            _add_read(t_recs, hdr, f"f_snv_{si}_{k}", 0, rs, "".join(s), [(0, rlen)], (k & 1) == 1)

    tbam = tmp_path / "t_focal.bam"
    n1bam = tmp_path / "n1_focal.bam"
    n2bam = tmp_path / "n2_focal.bam"
    for p, recs in ((tbam, t_recs), (n1bam, n1_recs), (n2bam, n2_recs)):
        recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(str(p), "wb", header=hdr) as out_f:
            for r in recs:
                out_f.write(r)
        pysam.index(str(p))

    out_tum = tmp_path / "out_focal_tum"
    solvus.call_somatic(str(tbam), str(fa), str(out_tum), normal_bam=str(n1bam), threads=2)
    segs = []
    for ln in (out_tum / "segments.tsv").read_text().splitlines()[1:]:
        c = ln.split("\t")
        segs.append({"start": int(c[1]), "end": int(c[2]), "total_cn": int(c[8])})
    homdels = [s for s in segs if s["total_cn"] == 0]
    assert len(homdels) == 1, f"Expected 1 focal 30 kb CDKN2A homdel (total_cn=0), got segments: {segs}"
    assert abs(homdels[0]["start"] - 920_000) <= 10_000 and abs(homdels[0]["end"] - 950_000) <= 10_000

    # Diploid Normal vs Normal control -> ZERO false CNVs (all total_cn == 2, purity == 0.0)!
    out_null = tmp_path / "out_focal_null"
    sum_null = solvus.call_somatic(str(n2bam), str(fa), str(out_null), normal_bam=str(n1bam), threads=2)
    assert sum_null["purity"] == 0.0
    for ln in (out_null / "segments.tsv").read_text().splitlines()[1:]:
        assert int(ln.split("\t")[8]) == 2


def _mirrored(src: Path, dst: Path, size: list[int]) -> None:
    """The same molecules on the other strand of every contig."""
    with pysam.AlignmentFile(str(src), "rb") as inp:
        header, recs = inp.header, []
        for r in inp:
            m = pysam.AlignedSegment(header)
            m.query_name, m.flag, m.reference_id, m.mapping_quality = r.query_name, r.flag ^ 16, r.reference_id, r.mapping_quality
            m.reference_start = size[r.reference_id] - r.reference_end
            m.cigartuples = r.cigartuples[::-1]
            m.query_sequence = _revcomp(r.query_sequence)
            m.query_qualities = r.query_qualities[::-1]
            if r.has_tag("SA"):
                contig, pos, strand, cigar, *rest = r.get_tag("SA").rstrip(";").split(",")
                ops = re.findall(r"(\d+)([A-Z])", cigar)
                end = int(pos) - 1 + sum(int(n) for n, op in ops if op in "MDN=X")
                there = [contig, str(size[header.get_tid(contig)] - end + 1), "+-"[strand == "+"], "".join(n + op for n, op in ops[::-1]), *rest]
                m.set_tag("SA", ",".join(there) + ";")
            recs.append(m)
    recs.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
    with pysam.AlignmentFile(str(dst), "wb", header=header) as out:
        for r in recs:
            out.write(r)
    pysam.index(str(dst))


def _junctions(out: Path, size: dict[str, int], mirror: bool) -> list[tuple]:
    """Of every junction called, the kind, the two contigs, on which side of each place it keeps the DNA (-1: before), and the places."""
    found = []
    for r in _parse_vcf(out / "somatic.vcf.gz"):
        kind = r["info"].get("SVTYPE")
        if r["filter"] != "PASS" or kind is None:
            continue
        if kind == "BND":
            mate, at = re.search(r"[\[\]](\w+):(\d+)[\[\]]", r["alt"]).groups()
            ends = [(r["chrom"], r["pos1"], -1 if r["alt"][0] in "ACGTN" else 1), (mate, int(at), 1 if "[" in r["alt"] else -1)]
        else:
            first, second = {"DEL": (-1, 1), "DUP": (1, -1), "INV": (-1, -1)}[kind]
            ends = [(r["chrom"], r["pos1"], first), (r["chrom"], int(r["info"]["END"]), second)]
        if mirror:
            ends = [(c, size[c] - p, -side) for c, p, side in ends]
        if kind == "INV":  # both of its junctions are told
            ends = [(c, p, 0) for c, p, _ in ends]
        found.append((kind, *(q for e in zip(*sorted((c, p, side) for c, p, side in ends)) for q in e)))
    return sorted(found)


def test_junctions_are_the_same_on_the_other_strand(tmp_path: Path) -> None:
    test_solvus_h1_large_del_dup_inv_bnd_paired_and_germline_null(tmp_path)
    with pysam.FastaFile(str(tmp_path / "ref.fa")) as fa:
        size = dict(zip(fa.references, fa.lengths))
        (tmp_path / "mirror.fa").write_text("".join(f">{c}\n{_revcomp(fa.fetch(c))}\n" for c in fa.references))
    pysam.faidx(str(tmp_path / "mirror.fa"))
    for name in ("tumor", "normal"):
        _mirrored(tmp_path / f"{name}.bam", tmp_path / f"m_{name}.bam", list(size.values()))
    solvus.call_somatic(str(tmp_path / "m_tumor.bam"), str(tmp_path / "mirror.fa"), str(tmp_path / "m"), normal_bam=str(tmp_path / "m_normal.bam"), threads=2)
    here, there = _junctions(tmp_path / "out_paired", size, False), _junctions(tmp_path / "m", size, True)
    assert len(here) >= 5
    assert [x[:3] + x[5:] for x in here] == [x[:3] + x[5:] for x in there]
    assert all(abs(p - q) <= 5 for x, y in zip(here, there) for p, q in zip(x[3:5], y[3:5]))
