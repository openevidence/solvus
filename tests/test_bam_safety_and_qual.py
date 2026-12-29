"""Regression tests for BAM memory safety (SEQ='*'), missing QUAL='*' (0xFF), and Q0 UMI consensus."""
from __future__ import annotations

import gzip
import math
from pathlib import Path

import numpy as np
import pytest

import solvus
from solvus import _core

pytestmark = pytest.mark.filterwarnings("error")

# _core.scan_somatic_htslib call tuple indices
IDX_POS1 = 1
IDX_REF = 2
IDX_ALT = 3
IDX_FLT = 4
IDX_NDP = 9
IDX_NAD = 10
IDX_F1R2 = 13
IDX_F2R1 = 14
IDX_FWD = 15
IDX_REV = 16


def _balanced_flag(i: int) -> int:
    m = i % 4
    if m == 0:
        return 0x1 | 0x2 | 0x40 | 0x20  # R1 fwd (F1R2)
    if m == 1:
        return 0x1 | 0x2 | 0x80 | 0x10  # R2 rev (F1R2)
    if m == 2:
        return 0x1 | 0x2 | 0x40 | 0x10  # R1 rev (F2R1)
    return 0x1 | 0x2 | 0x80 | 0x20  # R2 fwd (F2R1)


def _write_bam(path: Path, hdr, reads: list):
    import pysam

    reads.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))


def _parse_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for tok in info.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_missing_qual_star_tumor_suppressed_normal_preserves_germline_veto_and_seq_star_safe(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(401)
    L = 16_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[4000] = "A"   # site 1: tumor QUAL='*' alt reads (must NOT PASS)
    sl[8000] = "C"   # site 2: true somatic SNV with Q40 bases (positive control, must PASS)
    sl[11000] = "G"  # site 3: germline het SNV where matched normal has QUAL='*' (must NOT PASS)
    # site 4 (pos 13000): true somatic 4bp deletion with overlapping SEQ='*' and QUAL='*' reads
    for k, b in enumerate("ACGTACGT"):
        sl[13000 + k] = b
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads, n_reads = [], []

    def add_seq_star(dst: list, name: str, start: int):
        a = pysam.AlignedSegment(hdr)
        a.query_name = name
        a.reference_id = 0
        a.reference_start = start
        a.query_sequence = None
        a.query_qualities = None
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = 0x1 | 0x2 | 0x40 | 0x20
        dst.append(a)

    # Legal SAMv1 SEQ='*' records in both BAMs (far and overlapping SNV/indel candidates)
    for idx, st in enumerate((1000, 3950, 7950, 10950, 12950)):
        add_seq_star(t_reads, f"t_seq_star_{idx}", st)
        add_seq_star(n_reads, f"n_seq_star_{idx}", st)

    # Site 1 (pos 4000): 40 Q40 ref + 8 QUAL='*' alt reads in tumor; 40 Q40 ref in normal
    for i in range(48):
        st = 4000 - 50 + (i % 10)
        q = list(seq[st : st + 100])
        is_alt = i < 8
        if is_alt:
            q[4000 - st] = "G"
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"s1_t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(q)
        a.query_qualities = None if is_alt else pysam.qualitystring_to_array("I" * 100)
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = _balanced_flag(i)
        t_reads.append(a)
        if i < 40:
            an = pysam.AlignedSegment(hdr)
            an.query_name = f"s1_n_{i}"
            an.reference_id = 0
            an.reference_start = st
            an.query_sequence = seq[st : st + 100]
            an.query_qualities = pysam.qualitystring_to_array("I" * 100)
            an.mapping_quality = 60
            an.cigar = [(0, 100)]
            an.flag = _balanced_flag(i)
            n_reads.append(an)

    # Site 2 (pos 8000): positive-control somatic SNV C>T with real Q40
    for i in range(50):
        st = 8000 - 50 + (i % 10)
        q = list(seq[st : st + 100])
        if i < 12:
            q[8000 - st] = "T"
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"s2_t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(q)
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = _balanced_flag(i)
        t_reads.append(a)
        if i < 40:
            an = pysam.AlignedSegment(hdr)
            an.query_name = f"s2_n_{i}"
            an.reference_id = 0
            an.reference_start = st
            an.query_sequence = seq[st : st + 100]
            an.query_qualities = pysam.qualitystring_to_array("I" * 100)
            an.mapping_quality = 60
            an.cigar = [(0, 100)]
            an.flag = _balanced_flag(i)
            n_reads.append(an)

    # Site 3 (pos 11000): germline het G>A (50% VAF in both tumor Q40 and normal QUAL='*')
    for i in range(40):
        st = 11000 - 50 + (i % 10)
        q = list(seq[st : st + 100])
        if i < 20:
            q[11000 - st] = "A"
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"s3_t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(q)
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = _balanced_flag(i)
        t_reads.append(a)

        an = pysam.AlignedSegment(hdr)
        an.query_name = f"s3_n_{i}"
        an.reference_id = 0
        an.reference_start = st
        an.query_sequence = "".join(q)
        an.query_qualities = None  # Stripped QUAL='*' in matched normal
        an.mapping_quality = 60
        an.cigar = [(0, 100)]
        an.flag = _balanced_flag(i)
        n_reads.append(an)

    # Site 4 (pos 13000): somatic 4bp deletion (with 2 extra QUAL='*' alt reads exercising realign Q0 floor)
    for i in range(40):
        st = 13000 - 50 + (i % 8)
        for dst, pfx in ((t_reads, "s4_tr"), (n_reads, "s4_nr")):
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{pfx}_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 100]
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = _balanced_flag(i)
            dst.append(a)
    for i in range(12):
        st = 13000 - 45 + (i % 6)
        pre = 13001 - st
        post = 100 - pre
        qseq = seq[st : 13001] + seq[13005 : 13005 + post]
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"s4_ta_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = qseq
        a.query_qualities = None if i >= 10 else pysam.qualitystring_to_array("I" * len(qseq))
        a.mapping_quality = 60
        a.cigar = [(0, pre), (2, 4), (0, post)]
        a.flag = _balanced_flag(i)
        t_reads.append(a)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, hdr, t_reads)
    _write_bam(nb, hdr, n_reads)

    out = tmp_path / "out"
    res = solvus.call_somatic(str(tb), str(fa), str(out), normal_bam=str(nb), region=f"chrT:1-{L}", threads=1)
    assert math.isfinite(res["purity"]) and math.isfinite(res["ploidy"])

    pass_pos = set()
    with gzip.open(out / "somatic.vcf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            info = _parse_info(p[7])
            for k in ("VAF", "LOGBF", "POST"):
                assert math.isfinite(float(info[k])), f"Non-finite {k} in VCF record: {ln}"
            if p[6] == "PASS":
                pass_pos.add(int(p[1]))

    assert 4001 not in pass_pos, "Tumor QUAL='*' (0xFF) alt reads were falsely promoted to high-Q PASS"
    assert 11001 not in pass_pos, "Germline het with normal QUAL='*' lost normal veto and passed as somatic"
    assert 8001 in pass_pos, "Positive-control true somatic SNV should PASS"
    assert any(abs(pos - 13001) <= 4 for pos in pass_pos), (
        f"Positive-control somatic 4bp deletion with SEQ='*'/QUAL='*' neighbors should PASS; got {pass_pos}"
    )


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
@pytest.mark.parametrize("minority_first", [True, False])
def test_make_sscs_bq_zero_picks_supporting_representative(tmp_path: Path, minority_first: bool):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(402)
    L = 10_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "A"
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads, n_reads = [], []
    st = 5000 - 50

    # 40 clean Q40 ref UMI molecules + 16 balanced Q40 alt UMI molecules (8 F1R2, 8 F2R1; 8 fwd, 8 rev)
    for i in range(56):
        q = list(seq[st : st + 100])
        if i < 16:
            q[50] = "G"
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"clean_t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(q)
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = _balanced_flag(i)
        a.set_tag("MI", f"M{i}/A")
        t_reads.append(a)

        an = pysam.AlignedSegment(hdr)
        an.query_name = f"clean_n_{i}"
        an.reference_id = 0
        an.reference_start = st
        an.query_sequence = seq[st : st + 100]
        an.query_qualities = pysam.qualitystring_to_array("I" * 100)
        an.mapping_quality = 60
        an.cigar = [(0, 100)]
        an.flag = _balanced_flag(i)
        an.set_tag("MI", f"N{i}/A")
        n_reads.append(an)

    # 8 synthetic UMI families with all BQ=0 reads: 3 majority alt ('G', F1R2 fwd) and 1 minority ref ('A', F2R1 rev).
    # Note: opposite read orientations share /A intentionally to verify rep metadata comes from a supporting read.
    # Identical query_name per family ensures sort falls through to allele (ref=0 before alt=2) regardless of append order.
    n_q0_fams = 8
    for fi in range(n_q0_fams):
        r_min = pysam.AlignedSegment(hdr)
        r_min.query_name = f"q0fam{fi}_same"
        r_min.reference_id = 0
        r_min.reference_start = st
        r_min.query_sequence = seq[st : st + 100]
        r_min.query_qualities = pysam.qualitystring_to_array("!" * 100)  # BQ = 0
        r_min.mapping_quality = 60
        r_min.cigar = [(0, 100)]
        r_min.flag = 0x1 | 0x2 | 0x40 | 0x10  # R1 rev -> F2R1
        r_min.set_tag("MI", f"Q0F{fi}/A")

        majs = []
        for _ri in range(3):
            q = list(seq[st : st + 100])
            q[50] = "G"
            r_maj = pysam.AlignedSegment(hdr)
            r_maj.query_name = f"q0fam{fi}_same"
            r_maj.reference_id = 0
            r_maj.reference_start = st
            r_maj.query_sequence = "".join(q)
            r_maj.query_qualities = pysam.qualitystring_to_array("!" * 100)  # BQ = 0
            r_maj.mapping_quality = 60
            r_maj.cigar = [(0, 100)]
            r_maj.flag = 0x1 | 0x2 | 0x40 | 0x20  # R1 fwd -> F1R2
            r_maj.set_tag("MI", f"Q0F{fi}/A")
            majs.append(r_maj)

        if minority_first:
            t_reads.append(r_min)
            t_reads.extend(majs)
        else:
            t_reads.extend(majs)
            t_reads.append(r_min)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, hdr, t_reads)
    _write_bam(nb, hdr, n_reads)

    scan = _core.scan_somatic_htslib(str(tb), str(nb), str(fa), [("chrT", 0, L, 0)], 1)
    hits = [c for c in scan["calls"] if c[IDX_POS1] == 5001 and c[IDX_REF] == "A" and c[IDX_ALT] == "G"]
    assert len(hits) == 1
    hit = hits[0]
    f1r2, f2r1, fwd, rev = hit[IDX_F1R2], hit[IDX_F2R1], hit[IDX_FWD], hit[IDX_REV]
    assert f1r2 == 8 + n_q0_fams
    assert f2r1 == 8
    assert fwd == 8 + n_q0_fams
    assert rev == 8


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_normal_qual_star_veto_concordant_overlapping_mates(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(403)
    L = 12_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "G"  # site 1: germline het G>A with pure QUAL='*' overlapping mates (Pass-2 veto)
    sl[6500] = "T"  # site 2: mixed real-Q0 + QUAL='*' overlapping alt mates (all_no_qual=0 -> excluded)
    sl[8000] = "C"  # site 3: positive-control somatic SNV C>T with pure QUAL='*' normal ref mates
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads, n_reads = [], []

    def add_pair(dst: list, qname: str, st1: int, st2: int, pos0: int, alt_base: str | None, q1: str | None, q2: str | None):
        for is_r2, st, qs in ((False, st1, q1), (True, st2, q2)):
            mpos = st2 if not is_r2 else st1
            bseq = list(seq[st : st + 100])
            if alt_base is not None:
                bseq[pos0 - st] = alt_base
            a = pysam.AlignedSegment(hdr)
            a.query_name = qname
            a.reference_id = 0
            a.reference_start = st
            a.next_reference_id = 0
            a.next_reference_start = mpos
            tlen = (max(st1, st2) + 100) - min(st1, st2)
            a.template_length = tlen if not is_r2 else -tlen
            a.query_sequence = "".join(bseq)
            a.query_qualities = None if qs is None else pysam.qualitystring_to_array(qs)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = (0x1 | 0x2 | 0x40 | 0x20) if not is_r2 else (0x1 | 0x2 | 0x80 | 0x10)
            dst.append(a)

    # Tumor: site 1 (5000 G>A, 20/40), site 2 (6500 T>C, 20/40), site 3 (8000 C>T, 12/50)
    for pos0, alt_b, n_tot, n_alt, pfx in ((5000, "A", 40, 20, "t_g"), (6500, "C", 40, 20, "t_m"), (8000, "T", 50, 12, "t_s")):
        for i in range(n_tot):
            st = pos0 - 50 + (i % 10)
            q = list(seq[st : st + 100])
            if i < n_alt:
                q[pos0 - st] = alt_b
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{pfx}_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = "".join(q)
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = _balanced_flag(i)
            t_reads.append(a)

    # Normal at 5000: keep Pass-1 normal alt fraction < 0.30 so the locus enters Pass-2 collapse_observations/make_sscs.
    # 30 pure QUAL='*' concordant ref mate pairs + 6 pure QUAL='*' concordant alt mate pairs (all_no_qual=1 -> counted, vetoed)
    for i in range(30):
        add_pair(n_reads, f"n_g_ref_{i}", 4940, 4960, 5000, None, None, None)
    for i in range(6):
        add_pair(n_reads, f"n_g_alt_{i}", 4940, 4960, 5000, "A", None, None)

    # Normal at 6500: 10 pure QUAL='*' concordant ref mate pairs + 6 mixed concordant alt mate pairs
    # (3 with R1 real-Q0 / R2 QUAL='*', 3 with R1 QUAL='*' / R2 real-Q0).
    # Pass 1 sees 6/(20+6) = 23.1% < 30%, so locus enters Pass 2.
    # Under all_no_qual semantics, all 6 mixed pairs collapse to no_qual=0, bq=0 and are excluded deterministically,
    # leaving ndp=10, nad=0, PASS (whereas Q255 or R1-first tie-break leaks nad=6 and suppresses the call).
    q0_str = "!" * 100
    # 16 ref pairs so 0.5^16 clears H_ghet under the v0.3.0 Jeffreys prior (6/38 < 30% in Pass 1).
    for i in range(16):
        add_pair(n_reads, f"n_m_ref_{i}", 6440, 6460, 6500, None, None, None)
    for i in range(3):
        add_pair(n_reads, f"n_m_mix_a_{i}", 6440, 6460, 6500, "C", q0_str, None)
        add_pair(n_reads, f"n_m_mix_b_{i}", 6440, 6460, 6500, "C", None, q0_str)

    # Normal at 8000: 10 pure QUAL='*' concordant ref mate pairs (positive control: ndp=10, nad=0, PASS)
    # 16 ref pairs so 0.5^16 clears H_ghet under the v0.3.0 Jeffreys prior.
    for i in range(16):
        add_pair(n_reads, f"n_s_ref_{i}", 7940, 7960, 8000, None, None, None)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, hdr, t_reads)
    _write_bam(nb, hdr, n_reads)

    scan = _core.scan_somatic_htslib(str(tb), str(nb), str(fa), [("chrT", 0, L, 0)], 1)
    by_pos = {c[IDX_POS1]: c for c in scan["calls"]}
    # Site 1 (5001): vetoed by pure QUAL='*' overlapping mates (bindings omits post < 0.05 non-PASS)
    assert 5001 not in by_pos or by_pos[5001][IDX_FLT] != "PASS", (
        "Germline het supported by pure QUAL='*' overlapping mates must be vetoed"
    )

    # Site 2 (6501): all 6 mixed real-Q0 + QUAL='*' overlapping pairs deterministically excluded (ndp=10, nad=0)
    assert 6501 in by_pos, f"Expected 6501 PASS with mixed real-Q0+QUAL='*' pairs excluded; got {by_pos}"
    mix = by_pos[6501]
    assert mix[IDX_REF] == "T" and mix[IDX_ALT] == "C"
    assert mix[IDX_NDP] == 16, f"Expected 16 pure QUAL='*' ref pairs (6 mixed excluded), got {mix[IDX_NDP]}"
    assert mix[IDX_NAD] == 0, f"Expected 0 mixed alt pairs counted, got {mix[IDX_NAD]}"
    assert mix[IDX_FLT] == "PASS"

    assert 8001 in by_pos
    som = by_pos[8001]
    assert som[IDX_REF] == "C" and som[IDX_ALT] == "T"
    assert som[IDX_NDP] == 16 and som[IDX_NAD] == 0
    assert som[IDX_FLT] == "PASS"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_normal_qual_star_veto_umi_families_and_mixed_no_qual_determinism(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(404)
    L = 12_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "G"  # site 1: germline het G>A with pure QUAL='*' UMI families (Pass-2 veto)
    sl[6500] = "T"  # site 2: mixed real-Q0 + QUAL='*' UMI families (determinism & all_no_qual=0)
    sl[8000] = "C"  # site 3: positive-control somatic SNV C>T with pure QUAL='*' normal ref UMI families
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads = []

    # Tag all tumor reads with MI so calibrate_chunk enables has_umi on the matched normal too
    for pos0, alt_b, n_tot, n_alt, pfx in ((5000, "A", 40, 20, "TG"), (6500, "C", 40, 20, "TM"), (8000, "T", 50, 12, "TS")):
        for i in range(n_tot):
            st = pos0 - 50 + (i % 10)
            q = list(seq[st : st + 100])
            if i < n_alt:
                q[pos0 - st] = alt_b
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"t_{pfx}_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = "".join(q)
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = _balanced_flag(i)
            a.set_tag("MI", f"{pfx}{i}/A")
            t_reads.append(a)

    tb = tmp_path / "t.bam"
    _write_bam(tb, hdr, t_reads)

    scans = {}
    for q0_first in (True, False):
        n_reads = []
        # Normal at 5000: keep Pass-1 normal alt fraction < 0.30 so the locus enters Pass-2 make_sscs.
        # 30 pure QUAL='*' ref UMI families + 6 pure QUAL='*' alt UMI families at 5000
        for fi in range(30):
            for ri in range(2):
                st = 5000 - 50
                ar = pysam.AlignedSegment(hdr)
                ar.query_name = f"n_gr_{fi}_{ri}"
                ar.reference_id = 0
                ar.reference_start = st
                ar.query_sequence = seq[st : st + 100]
                ar.query_qualities = None
                ar.mapping_quality = 60
                ar.cigar = [(0, 100)]
                ar.flag = _balanced_flag(fi * 2 + ri)
                ar.set_tag("MI", f"NGR{fi}/A")
                n_reads.append(ar)
        for fi in range(6):
            for ri in range(2):
                st = 5000 - 50
                qa = list(seq[st : st + 100])
                qa[50] = "A"
                aa = pysam.AlignedSegment(hdr)
                aa.query_name = f"n_ga_{fi}_{ri}"
                aa.reference_id = 0
                aa.reference_start = st
                aa.query_sequence = "".join(qa)
                aa.query_qualities = None
                aa.mapping_quality = 60
                aa.cigar = [(0, 100)]
                aa.flag = _balanced_flag(fi * 2 + ri)
                aa.set_tag("MI", f"NGA{fi}/A")
                n_reads.append(aa)

        # Normal at 6500: 10 pure QUAL='*' ref UMI families + 6 mixed alt UMI families
        # Each mixed family has 1 real BQ=0 read + 1 QUAL='*' read sharing MI, QNAME, is_r2, and allele
        # so sort falls through and tie-break order directly governs res.no_qual unless broken deterministically.
        # Pass 1 sees 6/(20+6) = 23.1% < 30%, so locus enters Pass 2 make_sscs.
        # 16 ref UMI families so 0.5^16 clears H_ghet under the v0.3.0 Jeffreys prior (6/38 < 30% in Pass 1).
        for fi in range(16):
            for ri in range(2):
                st = 6500 - 50
                ar = pysam.AlignedSegment(hdr)
                ar.query_name = f"n_mr_{fi}_{ri}"
                ar.reference_id = 0
                ar.reference_start = st
                ar.query_sequence = seq[st : st + 100]
                ar.query_qualities = None
                ar.mapping_quality = 60
                ar.cigar = [(0, 100)]
                ar.flag = _balanced_flag(fi * 2 + ri)
                ar.set_tag("MI", f"NMR{fi}/A")
                n_reads.append(ar)
        for fi in range(6):
            st = 6500 - 50
            qm = list(seq[st : st + 100])
            qm[50] = "C"
            qseq = "".join(qm)

            r_q0 = pysam.AlignedSegment(hdr)
            r_q0.query_name = f"n_mmix_{fi}_same"
            r_q0.reference_id = 0
            r_q0.reference_start = st
            r_q0.query_sequence = qseq
            r_q0.query_qualities = pysam.qualitystring_to_array("!" * 100)  # real BQ = 0
            r_q0.mapping_quality = 60
            r_q0.cigar = [(0, 100)]
            r_q0.flag = 0x1 | 0x2 | 0x40 | 0x20  # R1 fwd
            r_q0.set_tag("MI", f"NMM{fi}/A")

            r_star = pysam.AlignedSegment(hdr)
            r_star.query_name = f"n_mmix_{fi}_same"
            r_star.reference_id = 0
            r_star.reference_start = st
            r_star.query_sequence = qseq
            r_star.query_qualities = None  # QUAL='*' (bq=0, no_qual=1)
            r_star.mapping_quality = 60
            r_star.cigar = [(0, 100)]
            r_star.flag = 0x1 | 0x2 | 0x40 | 0x10  # R1 rev
            r_star.set_tag("MI", f"NMM{fi}/A")

            if q0_first:
                n_reads.extend([r_q0, r_star])
            else:
                n_reads.extend([r_star, r_q0])

        # Normal at 8000: 10 pure QUAL='*' ref UMI families
        # 16 ref UMI families so 0.5^16 clears H_ghet under the v0.3.0 Jeffreys prior.
        for fi in range(16):
            for ri in range(2):
                st = 8000 - 50
                ar = pysam.AlignedSegment(hdr)
                ar.query_name = f"n_sr_{fi}_{ri}"
                ar.reference_id = 0
                ar.reference_start = st
                ar.query_sequence = seq[st : st + 100]
                ar.query_qualities = None
                ar.mapping_quality = 60
                ar.cigar = [(0, 100)]
                ar.flag = _balanced_flag(fi * 2 + ri)
                ar.set_tag("MI", f"NSR{fi}/A")
                n_reads.append(ar)

        nb = tmp_path / f"n_{'q0first' if q0_first else 'starfirst'}.bam"
        _write_bam(nb, hdr, n_reads)

        # Also add 4 tumor-side mixed alt UMI families at 6500 so rep-preference (!no_qual over QUAL='*')
        # is directly observable via F1R2/F2R1/FWD/REV counts across both input orders.
        t_mix = list(t_reads)
        for fi in range(4):
            st = 6500 - 50
            qm = list(seq[st : st + 100])
            qm[50] = "C"
            qseq = "".join(qm)

            tr_q0 = pysam.AlignedSegment(hdr)
            tr_q0.query_name = f"t_mmix_{fi}_same"
            tr_q0.reference_id = 0
            tr_q0.reference_start = st
            tr_q0.query_sequence = qseq
            tr_q0.query_qualities = pysam.qualitystring_to_array("!" * 100)  # real BQ = 0
            tr_q0.mapping_quality = 60
            tr_q0.cigar = [(0, 100)]
            tr_q0.flag = 0x1 | 0x2 | 0x40 | 0x20  # R1 fwd -> F1R2
            tr_q0.set_tag("MI", f"TMM{fi}/A")

            tr_star = pysam.AlignedSegment(hdr)
            tr_star.query_name = f"t_mmix_{fi}_same"
            tr_star.reference_id = 0
            tr_star.reference_start = st
            tr_star.query_sequence = qseq
            tr_star.query_qualities = None  # QUAL='*' (bq=0, no_qual=1)
            tr_star.mapping_quality = 60
            tr_star.cigar = [(0, 100)]
            tr_star.flag = 0x1 | 0x2 | 0x40 | 0x10  # R1 rev -> F2R1
            tr_star.set_tag("MI", f"TMM{fi}/A")

            if q0_first:
                t_mix.extend([tr_q0, tr_star])
            else:
                t_mix.extend([tr_star, tr_q0])

        tb_ord = tmp_path / f"t_{'q0first' if q0_first else 'starfirst'}.bam"
        _write_bam(tb_ord, hdr, t_mix)
        scans[q0_first] = _core.scan_somatic_htslib(str(tb_ord), str(nb), str(fa), [("chrT", 0, L, 0)], 1)["calls"]

    assert scans[True] == scans[False], "Mixed real-Q0 + QUAL='*' UMI family output depended on input read order"
    by_pos = {c[IDX_POS1]: c for c in scans[True]}
    assert 5001 not in by_pos or by_pos[5001][IDX_FLT] != "PASS", (
        "Germline het supported by pure QUAL='*' UMI families must be vetoed"
    )

    assert 6501 in by_pos, f"Expected 6501 PASS with mixed real-Q0+QUAL='*' UMI families excluded; got {by_pos}"
    mix = by_pos[6501]
    assert mix[IDX_REF] == "T" and mix[IDX_ALT] == "C"
    assert mix[IDX_NDP] == 16, f"Expected 16 pure QUAL='*' ref UMI families (6 mixed excluded), got {mix[IDX_NDP]}"
    assert mix[IDX_NAD] == 0, f"Expected 0 mixed alt UMI families counted, got {mix[IDX_NAD]}"
    assert mix[IDX_F1R2] == 14 and mix[IDX_F2R1] == 10
    assert mix[IDX_FWD] == 14 and mix[IDX_REV] == 10
    assert mix[IDX_FLT] == "PASS"

    assert 8001 in by_pos
    som = by_pos[8001]
    assert som[IDX_NDP] == 16 and som[IDX_NAD] == 0
    assert som[IDX_FLT] == "PASS"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_normal_qual_star_veto_germline_indel(tmp_path: Path):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(405)
    L = 14_000
    sl = list(rng.choice(list("ACGT"), size=L))
    for k, b in enumerate("ACGTACGT"):
        sl[3000 + k] = b  # germline 4bp deletion at 3000 (50% normal VAF -> Pass-1 veto)
        sl[5000 + k] = b  # germline 4bp deletion at 5000 (20% normal VAF -> Pass-2 veto)
        sl[7000 + k] = b  # matched somatic control at 7000 (same 20/40 tumor, 32/0 normal QUAL='*' -> PASS)
        sl[9000 + k] = b  # somatic 4bp deletion at 9000 (positive control -> PASS)
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads, n_reads = [], []

    def add_del_site(pos0: int, n_t_ref: int, n_t_alt: int, n_n_ref: int, n_n_alt: int, tag: str):
        for i in range(n_t_ref):
            st = pos0 - 50 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{tag}_tr_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 100]
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = _balanced_flag(i)
            t_reads.append(a)
        for i in range(n_t_alt):
            st = pos0 - 45 + (i % 6)
            pre = pos0 + 1 - st
            post = 100 - pre
            qseq = seq[st : pos0 + 1] + seq[pos0 + 5 : pos0 + 5 + post]
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{tag}_ta_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = qseq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
            a.mapping_quality = 60
            a.cigar = [(0, pre), (2, 4), (0, post)]
            a.flag = _balanced_flag(i)
            t_reads.append(a)
        for i in range(n_n_ref):
            st = pos0 - 50 + (i % 8)
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{tag}_nr_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = seq[st : st + 100]
            a.query_qualities = None  # QUAL='*' in matched normal
            a.mapping_quality = 60
            a.cigar = [(0, 100)]
            a.flag = _balanced_flag(i)
            n_reads.append(a)
        for i in range(n_n_alt):
            st = pos0 - 45 + (i % 6)
            pre = pos0 + 1 - st
            post = 100 - pre
            qseq = seq[st : pos0 + 1] + seq[pos0 + 5 : pos0 + 5 + post]
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"{tag}_na_{i}"
            a.reference_id = 0
            a.reference_start = st
            a.query_sequence = qseq
            a.query_qualities = None  # QUAL='*' in matched normal
            a.mapping_quality = 60
            a.cigar = [(0, pre), (2, 4), (0, post)]
            a.flag = _balanced_flag(i)
            n_reads.append(a)

    add_del_site(3000, n_t_ref=20, n_t_alt=20, n_n_ref=20, n_n_alt=20, tag="germ_p1")
    add_del_site(5000, n_t_ref=20, n_t_alt=20, n_n_ref=32, n_n_alt=8, tag="germ_p2")
    add_del_site(7000, n_t_ref=20, n_t_alt=20, n_n_ref=32, n_n_alt=0, tag="som_matched")
    add_del_site(9000, n_t_ref=38, n_t_alt=12, n_n_ref=40, n_n_alt=0, tag="som")

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, hdr, t_reads)
    _write_bam(nb, hdr, n_reads)

    scan = _core.scan_somatic_htslib(str(tb), str(nb), str(fa), [("chrT", 0, L, 0)], 1)
    # 50% normal VAF germline deletion is vetoed at Pass 1 (never emitted as PASS)
    p1_pass = [c for c in scan["calls"] if abs(c[IDX_POS1] - 3001) <= 4 and c[IDX_FLT] == "PASS"]
    assert p1_pass == [], f"50% germline 4bp deletion with normal QUAL='*' must not PASS: {p1_pass}"

    # 20% normal VAF germline deletion enters Pass 2 and must be vetoed (bindings omits post < 0.05 non-PASS)
    p2_pass = [c for c in scan["calls"] if abs(c[IDX_POS1] - 5001) <= 4 and c[IDX_FLT] == "PASS"]
    assert p2_pass == [], f"20% germline 4bp deletion with normal QUAL='*' must not PASS: {p2_pass}"

    # Matched control (identical 20/40 tumor deletion, 32 pure QUAL='*' ref and 0 alt in normal) must PASS
    matched_hits = [c for c in scan["calls"] if abs(c[IDX_POS1] - 7001) <= 4 and len(c[IDX_REF]) == 5 and len(c[IDX_ALT]) == 1]
    assert len(matched_hits) == 1
    assert matched_hits[0][IDX_NDP] == 32
    assert matched_hits[0][IDX_NAD] == 0
    assert matched_hits[0][IDX_FLT] == "PASS"

    som_hits = [c for c in scan["calls"] if abs(c[IDX_POS1] - 9001) <= 4 and len(c[IDX_REF]) == 5 and len(c[IDX_ALT]) == 1]
    assert len(som_hits) == 1
    assert som_hits[0][IDX_NDP] == 40
    assert som_hits[0][IDX_NAD] == 0
    assert som_hits[0][IDX_FLT] == "PASS"


@pytest.mark.skipif(not _core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_all_qual_star_tumor_warns_and_counts_its_bases_as_q30(tmp_path: Path, capsys):
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(406)
    L = 10_000
    sl = list(rng.choice(list("ACGT"), size=L))
    sl[5000] = "A"
    for k, b in enumerate("ACGTACGT"):
        sl[7000 + k] = b  # 4bp deletion with all QUAL='*' tumor reads
    seq = "".join(sl)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrT\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrT", "LN": L}]})
    t_reads, n_reads = [], []
    for i in range(50):
        st = 5000 - 50 + (i % 10)
        q = list(seq[st : st + 100])
        if i < 12:
            q[5000 - st] = "G"
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"t_{i}"
        a.reference_id = 0
        a.reference_start = st
        a.query_sequence = "".join(q)
        a.query_qualities = None  # every tumor read lacks QUAL
        a.mapping_quality = 60
        a.cigar = [(0, 100)]
        a.flag = _balanced_flag(i)
        t_reads.append(a)
        if i < 40:
            an = pysam.AlignedSegment(hdr)
            an.query_name = f"n_{i}"
            an.reference_id = 0
            an.reference_start = st
            an.query_sequence = seq[st : st + 100]
            an.query_qualities = pysam.qualitystring_to_array("I" * 100)
            an.mapping_quality = 60
            an.cigar = [(0, 100)]
            an.flag = _balanced_flag(i)
            n_reads.append(an)

    # Also add a somatic 4bp deletion with all QUAL='*' tumor reads: 12 of 50 show it, none of the normal's 40
    for i in range(50):
        st = 7000 - 45 + (i % 6)
        a = pysam.AlignedSegment(hdr)
        a.query_name = f"tdel_{i}"
        a.reference_id = 0
        a.reference_start = st
        if i < 12:
            pre = 7001 - st
            post = 100 - pre
            a.query_sequence = seq[st : 7001] + seq[7005 : 7005 + post]
            a.cigar = [(0, pre), (2, 4), (0, post)]
        else:
            a.query_sequence = seq[st : st + 100]
            a.cigar = [(0, 100)]
        a.query_qualities = None
        a.mapping_quality = 60
        a.flag = _balanced_flag(i)
        t_reads.append(a)
        if i < 40:
            an = pysam.AlignedSegment(hdr)
            an.query_name = f"ndel_{i}"
            an.reference_id = 0
            an.reference_start = st
            an.query_sequence = seq[st : st + 100]
            an.query_qualities = pysam.qualitystring_to_array("I" * 100)
            an.mapping_quality = 60
            an.cigar = [(0, 100)]
            an.flag = _balanced_flag(i)
            n_reads.append(an)

    tb, nb = tmp_path / "t.bam", tmp_path / "n.bam"
    _write_bam(tb, hdr, t_reads)
    _write_bam(nb, hdr, n_reads)

    out = tmp_path / "out"
    res = solvus.call_somatic(str(tb), str(fa), str(out), normal_bam=str(nb), region=f"chrT:1-{L}", threads=1, verbose=False)
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "QUAL='*'" in captured.err
    assert res["n_snvs_pass"] == 1
    assert res["n_indels_pass"] == 1
    assert res["diagnostics"]["nan_count"] == 0
    assert res["diagnostics"]["inf_count"] == 0
    assert math.isfinite(res["purity"]) and math.isfinite(res["ploidy"])
    assert any("QUAL='*'" in w for w in res["diagnostics"]["warnings"])

    with gzip.open(out / "somatic.vcf.gz", "rt") as f:
        pass_lines = [ln for ln in f if not ln.startswith("#") and ln.split("\t")[6] == "PASS"]
    assert [(ln.split("\t")[1], len(ln.split("\t")[3]) - len(ln.split("\t")[4])) for ln in pass_lines] == [("5001", 0), ("7000", 4)]
