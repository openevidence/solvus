"""SOLVUS v0.9.0 hardening tests: >32-chunk normal-dup invariance, tumor-only edge cases, reverse-complement strand symmetry, clustered TiN with germline background, and bimodal-VAF subclonal recovery."""

from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import numpy as np
import pytest

import solvus

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def test_v090_calibrate_chunk_gt32_normal_dup_invariance(tmp_path: Path, capsys):
    """Above 32 BED chunks, calibrate_chunk must estimate normal_est_dup_rate identically to <=32 chunks."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9001)
    L = 360_000
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrD\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrD", "LN": L}]}

    def make_unmarked_dup_bam(path: Path, dup_copies: int) -> None:
        raw = tmp_path / f"{path.stem}_u.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            # Proper paired-end R1+R2 templates with unmarked PCR duplicates across 36 x 10 kb chunks
            for pos in range(500, L - 500, 150):
                mpos = pos + 200
                tlen = 300
                s1 = ref_seq[pos : pos + 100]
                s2 = ref_seq[mpos : mpos + 100]
                q100 = pysam.qualitystring_to_array("I" * 100)
                for c in range(dup_copies):
                    qid += 1
                    r1 = pysam.AlignedSegment(ob.header)
                    r1.query_name = f"p_{qid}"
                    r1.flag = 99
                    r1.reference_id = 0
                    r1.reference_start = pos
                    r1.next_reference_id = 0
                    r1.next_reference_start = mpos
                    r1.template_length = tlen
                    r1.mapping_quality = 60
                    r1.cigar = ((0, 100),)
                    r1.query_sequence = s1
                    r1.query_qualities = q100
                    ob.write(r1)

                    r2 = pysam.AlignedSegment(ob.header)
                    r2.query_name = f"p_{qid}"
                    r2.flag = 147
                    r2.reference_id = 0
                    r2.reference_start = mpos
                    r2.next_reference_id = 0
                    r2.next_reference_start = pos
                    r2.template_length = -tlen
                    r2.mapping_quality = 60
                    r2.cigar = ((0, 100),)
                    r2.query_sequence = s2
                    r2.query_qualities = q100
                    ob.write(r2)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tb = tmp_path / "T.bam"
    nb = tmp_path / "N.bam"
    make_unmarked_dup_bam(tb, 1)
    make_unmarked_dup_bam(nb, 2)  # 50% unmarked duplicates in normal!

    bed1 = tmp_path / "b1.bed"
    bed1.write_text(f"chrD\t0\t{L}\n", encoding="utf-8")
    bed36 = tmp_path / "b36.bed"
    bed36.write_text("\n".join(f"chrD\t{i * 10_000}\t{(i + 1) * 10_000}" for i in range(36)) + "\n", encoding="utf-8")

    import re as _re
    def _extract_normal_dup_pct(err_text: str) -> float:
        m = _re.search(r"in normal, yet ([0-9.]+)% of sampled proper-pair", err_text)
        return float(m.group(1)) if m else 0.0

    capsys.readouterr()
    solvus.call_somatic(str(tb), str(fa), str(tmp_path / "o1"), normal_bam=str(nb), regions_bed=str(bed1), threads=4)
    d1 = _extract_normal_dup_pct(capsys.readouterr().err)
    solvus.call_somatic(str(tb), str(fa), str(tmp_path / "o36"), normal_bam=str(nb), regions_bed=str(bed36), threads=4)
    d36 = _extract_normal_dup_pct(capsys.readouterr().err)
    assert d1 >= 40.0, f"Expected >=40% unmarked normal dup warning at 1 chunk, got {d1}%"
    assert d36 >= 40.0, f"Normal dup diagnostic collapsed above 32 chunks: 1-chunk={d1}%, 36-chunk={d36}%"
    assert abs(d1 - d36) < 5.0, f"Chunk-count drift in normal dup warning: {d1}% vs {d36}%"


def test_v090_tumor_only_adversarial_edge_cases(tmp_path: Path):
    """tumor-only mode survives 1-read, 0-variant, 5x shallow, and 100% FFPE C>T BAMs."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9002)
    L = 40_000
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrE\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrE", "LN": L}]}

    def write_bam(name: str, builder) -> Path:
        raw = tmp_path / f"{name}_u.bam"
        out = tmp_path / f"{name}.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            builder(ob)
        pysam.sort("-o", str(out), str(raw))
        pysam.index(str(out))
        return out

    def emit(ob, qn: str, pos: int, seq: str, flag: int = 99, cig=None):
        a = pysam.AlignedSegment(ob.header)
        a.query_name = qn
        a.flag = flag
        a.reference_id = 0
        a.reference_start = pos
        a.mapping_quality = 60
        a.cigar = cig if cig is not None else ((0, len(seq)),)
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        ob.write(a)

    # 1. 1-read contig
    b_1r = write_bam("one_read", lambda ob: emit(ob, "r0", 1000, ref_seq[1000:1100]))
    # 2. 0-variant clean 20x contig (plus 2-read right soft clip to exercise clip branch!)
    def build_0var(ob):
        q = 0
        for p in range(500, L - 500, 100):
            for k in range(20):
                q += 1
                cig = ((0, 90), (4, 10)) if (p == 10_000 and k < 3) else ((0, 100),)
                emit(ob, f"z_{q}", p, ref_seq[p : p + 100], flag=(99, 147, 83, 163)[k % 4], cig=cig)
    b_0v = write_bam("zero_var", build_0var)
    # 3. 5x shallow BAM with a deletion
    def build_5x(ob):
        q = 0
        for p in range(500, L - 500, 100):
            for k in range(5):
                q += 1
                if p == 20_000 and k < 3:
                    seq = ref_seq[p : p + 40] + ref_seq[p + 41 : p + 101]
                    emit(ob, f"s_{q}", p, seq, flag=(99, 147, 83, 163)[k % 4], cig=((0, 40), (2, 1), (0, 60)))
                else:
                    emit(ob, f"s_{q}", p, ref_seq[p : p + 100], flag=(99, 147, 83, 163)[k % 4])
    b_5x = write_bam("shallow_5x", build_5x)
    # 4. 100% FFPE single-orientation F1R2 C>T damage BAM
    def build_ffpe(ob):
        q = 0
        for p in range(500, L - 500, 100):
            for k in range(25):
                q += 1
                s = list(ref_seq[p : p + 100])
                fl = (99, 147, 83, 163)[k % 4]
                if fl in (99, 147):  # F1R2 only C>T damage
                    for j in range(10, 90):
                        if s[j] == "C" and rng.random() < 0.04:
                            s[j] = "T"
                emit(ob, f"f_{q}", p, "".join(s), flag=fl)
    b_ffpe = write_bam("ffpe_100pct", build_ffpe)

    for tag, bam_p in [("one_read", b_1r), ("zero_var", b_0v), ("shallow_5x", b_5x), ("ffpe_100pct", b_ffpe)]:
        od = tmp_path / f"to_{tag}"
        with pytest.warns(UserWarning, match="tumor-only"):
            res = solvus.call_somatic(str(bam_p), str(fa), str(od), normal_bam=None, region=f"chrE:1-{L}", threads=2)
        assert (od / "somatic.vcf.gz").is_file() and (od / "summary.json").is_file()
        if tag in ("one_read", "zero_var", "ffpe_100pct"):
            assert int(res["n_snvs_pass"]) == 0, f"Unexpected tumor-only SNV FP on {tag}: {res['n_snvs_pass']}"


def test_v090_50pct_rc_strand_symmetry_invariance(tmp_path: Path):
    """flipping half of somatic loci onto the reverse-complement contig preserves identical calls."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9003)
    L = 120_001
    seq_fwd = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    seq_rc = _revcomp(seq_fwd)
    fa_f = tmp_path / "fwd.fa"
    fa_r = tmp_path / "rc.fa"
    fa_f.write_text(f">chrS\n{seq_fwd}\n", encoding="utf-8")
    fa_r.write_text(f">chrS\n{seq_rc}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa_f)], check=True)
    subprocess.run(["samtools", "faidx", str(fa_r)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrS", "LN": L}]}

    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    som_sites = [10_000 + 8_000 * i for i in range(12)]
    som_set = set(som_sites)

    def make_pair(prefix: str, ref: str, is_rc: bool):
        sites = {L - 1 - p for p in som_sites} if is_rc else som_set
        paths = []
        for role, is_t in [("T", True), ("N", False)]:
            raw = tmp_path / f"{prefix}_{role}_u.bam"
            out = tmp_path / f"{prefix}_{role}.bam"
            with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
                q = 0
                for c in range(1000, L - 1000, 100):
                    is_s = c in sites
                    for k in range(40):
                        q += 1
                        s0 = c - 50
                        s = list(ref[s0 : s0 + 100])
                        if is_s and is_t and k < 14:
                            s[50] = alt_map[s[50]]
                        a = pysam.AlignedSegment(ob.header)
                        a.query_name = f"rc_{q}"
                        # Exact 50% F1R2 / 50% F2R1 balanced strands
                        a.flag = (99, 147, 83, 163)[k % 4]
                        a.reference_id = 0
                        a.reference_start = s0
                        a.mapping_quality = 60
                        a.cigar = ((0, 100),)
                        a.query_sequence = "".join(s)
                        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                        ob.write(a)
            pysam.sort("-o", str(out), str(raw))
            pysam.index(str(out))
            paths.append(out)
        return paths

    tf, nf = make_pair("fwd", seq_fwd, False)
    tr, nr = make_pair("rc", seq_rc, True)
    solvus.call_somatic(str(tf), str(fa_f), str(tmp_path / "of"), normal_bam=str(nf), region=f"chrS:1-{L}", threads=4)
    solvus.call_somatic(str(tr), str(fa_r), str(tmp_path / "or"), normal_bam=str(nr), region=f"chrS:1-{L}", threads=4)

    pf = {int(l.split("\t")[1]) - 1 for l in gzip.open(tmp_path / "of/somatic.vcf.gz", "rt") if l[0] != "#" and l.split("\t")[6] == "PASS"}
    pr = {L - 1 - (int(l.split("\t")[1]) - 1) for l in gzip.open(tmp_path / "or/somatic.vcf.gz", "rt") if l[0] != "#" and l.split("\t")[6] == "PASS"}
    assert pf == som_set and pr == som_set, f"RC symmetry mismatch: fwd={len(pf)}/12 rc={len(pr)}/12"


def test_v090_clustered_tin_with_1het_per_kb_germline_background(tmp_path: Path):
    """Clustered 10% TiN (60 SNVs in 30 kb at 1 Mb; 100 in 50 kb = 1% of 5 Mb) with 1-het/kb germline background yields 0 germline FPs.

    Note: v0.9.0's global NoiseField::find_leak() Bayes-factor detector requires ~60 clustered SNVs at 1 Mb
    and ~90-100 at 5 Mb against its genome-wide unexplained-event null competitor (trading smaller isolated
    30-SNV clusters for 0/0 false positives across all 14 normal-vs-normal null pairs).
    """
    pysam = pytest.importorskip("pysam")
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    for span_mb, n_som in ((1, 60), (5, 100)):
        rng = np.random.default_rng(9004 + span_mb)
        L = span_mb * 1_000_000
        ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
        fa = tmp_path / f"ref_{span_mb}m.fa"
        fa.write_text(f">chrG\n{ref_seq}\n", encoding="utf-8")
        subprocess.run(["samtools", "faidx", str(fa)], check=True)
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrG", "LN": L}]}
        som_sites = [100_000 + 500 * i for i in range(n_som)]
        som_set = set(som_sites)
        som_arr = np.array(som_sites, dtype=np.int64)
        germ_arr = np.array([p for p in range(1250, L - 1000, 1000) if p not in som_set], dtype=np.int64)
        germ_set = set(germ_arr.tolist())

        def make_bam(path: Path, dp: int, som_prob: float, seed: int) -> None:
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
                        if rr.random() < som_prob:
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
                    a.query_name = f"g_{qid}"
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
        make_bam(tb, 60, 0.50, 911 + span_mb)
        make_bam(nb, 40, 0.05, 912 + span_mb)  # 10% TiN of VAF 0.50
        od = tmp_path / f"out_{span_mb}m"
        res = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region=f"chrG:1-{L}", threads=4)
        tin = float(res["tin_fraction"])
        pass_pos = {int(l.split("\t")[1]) - 1 for l in gzip.open(od / "somatic.vcf.gz", "rt") if l[0] != "#" and l.split("\t")[6] == "PASS"}
        tp = len(pass_pos & som_set)
        fp_germ = len(pass_pos & germ_set)
        min_tp = int(round(0.80 * n_som))
        sm = res.get("snv_model", {})
        assert tin > 0.04, f"Expected non-collapsed TiN at {span_mb} Mb with 1-het/kb germline background, got {tin}"
        assert float(sm.get("somatic_population_probability", 0.0)) > 0.99, f"Expected post-TiN population prob >0.99, got {sm.get('somatic_population_probability')}"
        assert float(sm.get("log_evidence_somatic_population", -1.0)) > 0.0, f"Expected post-TiN log_evidence >0, got {sm.get('log_evidence_somatic_population')}"
        assert tp >= min_tp, f"Expected >={min_tp}/{n_som} somatic SNVs rescued at {span_mb} Mb, got {tp}/{n_som}"
        assert fp_germ == 0, f"Expected 0 germline background FPs at {span_mb} Mb, got {fp_germ}"


def test_v090_bimodal_vaf_subclonal_mixture_guard(tmp_path: Path):
    """bimodal 20% clonal + 3% subclonal SNV mixture recovers both tiers with 0 background FPs."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9031)
    L = 100_000
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrB\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrB", "LN": L}]}

    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}
    clonal_sites = [10_000 + 2_000 * i for i in range(15)]     # 15 clonal @ 20% VAF (60/300)
    subclonal_sites = [50_000 + 2_000 * i for i in range(15)]  # 15 subclonal @ 3% VAF (9/300)
    clonal_set = set(clonal_sites)
    subclonal_set = set(subclonal_sites)

    def make_bam(path: Path, is_tumor: bool) -> None:
        raw = tmp_path / f"{path.stem}_u.bam"
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            # Dense 300x coverage at variant windows + clean 40x background across contig
            for center in range(1_000, L - 1_000, 100):
                in_c = center in clonal_set
                in_s = center in subclonal_set
                dp = 300 if (in_c or in_s) else 24
                n_alt = (60 if in_c else (9 if in_s else 0)) if is_tumor else 0
                for k in range(dp):
                    qid += 1
                    s0 = center - 50 + ((k % 9) - 4)
                    s = list(ref_seq[s0 : s0 + 100])
                    if k < n_alt:
                        s[center - s0] = alt_map[s[center - s0]]
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"bm_{qid}"
                    a.flag = (99, 147, 83, 163)[k % 4]
                    a.reference_id = 0
                    a.reference_start = s0
                    a.mapping_quality = 60
                    a.cigar = ((0, 100),)
                    a.query_sequence = "".join(s)
                    a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))

    tb = tmp_path / "T.bam"
    nb = tmp_path / "N.bam"
    make_bam(tb, True)
    make_bam(nb, False)

    od = tmp_path / "out_bm"
    solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region=f"chrB:1-{L}", threads=4)
    pass_pos = {
        int(l.split("\t")[1]) - 1
        for l in gzip.open(od / "somatic.vcf.gz", "rt")
        if l[0] != "#" and l.split("\t")[6] == "PASS"
    }
    tp_c = len(pass_pos & clonal_set)
    tp_s = len(pass_pos & subclonal_set)
    fp = len(pass_pos - clonal_set - subclonal_set)
    assert tp_c >= 14, f"Expected >=14/15 clonal 20% SNVs, got {tp_c}/15"
    assert tp_s >= 12, f"Expected >=12/15 subclonal 3% SNVs in bimodal mixture, got {tp_s}/15"
    assert fp == 0, f"Expected 0 background FPs in bimodal mixture, got {fp}"


def test_v090_indel_long_multi_repeat_no_nan_emission(tmp_path: Path):
    """Guard Model::look against 0*Inf=NaN overflow/underflow on dense ~80-repeat stretches (HG008 ONT chr20 reproducer)."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9071)
    # Build a 60 kb contig containing an 80-homopolymer-tract cluster (~80 separate repeats inside one 1 kb stretch)
    # with diverse multi-repeat indels so Model::look hits times >> 4 and high level^times without producing NaN/Inf.
    bases = np.array(list("ACGT"))
    flank_l = "".join(bases[rng.integers(0, 4, size=25_000)])
    flank_r = "".join(bases[rng.integers(0, 4, size=25_000)])
    # 80 distinct short homopolymers separated by 2 non-repeat bases -> 80 repeat entries inside one merged stretch
    tracts = [b * 6 + ("CG" if b in "AT" else "AT") for b in ("A", "C", "G", "T") * 20]
    cluster = "".join(tracts)
    ref_seq = flank_l + cluster + flank_r
    L = len(ref_seq)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrR\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrR", "LN": L}]}

    # Create long reads spanning the entire 80-tract cluster with 1-bp deletions in 75 of the 80 tracts (times >= 75!)
    c_start = len(flank_l)
    c_end = c_start + len(cluster)
    # Build mutant cluster with 1-bp deletion in 75 of the 80 tracts
    mut_tracts = [t[1:] if idx < 75 else t for idx, t in enumerate(tracts)]
    mut_cluster = "".join(mut_tracts)
    cigar_mut = [(0, 400)]
    for idx in range(80):
        if idx < 75:
            cigar_mut += [(0, 5), (2, 1), (0, 2)]
        else:
            cigar_mut += [(0, 8)]
    cigar_mut.append((0, 400))
    # Merge adjacent M operations in CIGAR
    merged_cigar = []
    for op, ln in cigar_mut:
        if merged_cigar and merged_cigar[-1][0] == op:
            merged_cigar[-1] = (op, merged_cigar[-1][1] + ln)
        else:
            merged_cigar.append((op, ln))

    def mk_lr_bam(path: Path, n_mut: int, n_ref: int, seed: int) -> None:
        rr = np.random.default_rng(seed)
        r_start = c_start - 400
        r_end = c_end + 400
        ref_read = ref_seq[r_start:r_end]
        mut_read = ref_seq[r_start:c_start] + mut_cluster + ref_seq[c_end:r_end]
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as ob:
            qid = 0
            # Background coverage across contig
            for pos in range(0, L - 2000, 500):
                for k in range(10):
                    qid += 1
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"bg_{qid}"
                    a.flag = 0 if (k & 1) == 0 else 16
                    a.reference_id = 0
                    a.reference_start = pos + k * 17
                    a.mapping_quality = 60
                    a.cigar = ((0, 1500),)
                    a.query_sequence = ref_seq[pos + k * 17 : pos + k * 17 + 1500]
                    a.query_qualities = pysam.qualitystring_to_array("I" * 1500)
                    ob.write(a)
            for k in range(n_ref + n_mut):
                qid += 1
                is_m = k < n_mut
                seq = mut_read if is_m else ref_read
                a = pysam.AlignedSegment(ob.header)
                a.query_name = f"cl_{qid}"
                a.flag = 0 if (k & 1) == 0 else 16
                a.reference_id = 0
                a.reference_start = r_start
                a.mapping_quality = 60
                a.cigar = merged_cigar if is_m else ((0, len(ref_read)),)
                a.query_sequence = seq
                a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                ob.write(a)
        raw = path.with_suffix(".u.bam")
        path.rename(raw)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb = tmp_path / "T.bam", tmp_path / "N.bam"
    mk_lr_bam(tb, n_mut=15, n_ref=25, seed=71)
    mk_lr_bam(nb, n_mut=15, n_ref=25, seed=72)  # germline 75-repeat event in both T & N -> must not emit NaN or FP!
    od = tmp_path / "out"
    res = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region=f"chrR:1-{L}", threads=4)
    assert res["diagnostics"]["nan_count"] == 0 and res["diagnostics"]["inf_count"] == 0
    with gzip.open(od / "somatic.vcf.gz", "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            assert "nan" not in ln.lower() and "inf" not in ln.lower(), f"Non-finite VCF record: {ln[:140]}"


def test_v090_weigh_lost_copy_exact_bayes_and_dedup():
    """Guard exact Bayes formula for >250 bp deletions in normal-LOH regions and overlap deduplication."""
    from solvus.somatic import _merge_paired_calls, _weigh_lost_copy_call

    def _mk_call(chrom, pos1, ref, alt, flt, post):
        return (chrom, pos1, ref, alt, flt, 0.45, 50, 27, 23, 40, 0, 25.0, post, 11, 12, 12, 11, 0, 0, True)

    lost = [("chr16", 34_000_000, 39_000_000)]
    chance = 1e-6 / (1e-6 + 0.5 * 7e-4)
    c_hi = _mk_call("chr16", 35_000_000, "A" * 301, "A", "PASS", 0.999999)
    w_hi = _weigh_lost_copy_call(c_hi, lost, chance)
    assert w_hi[4] == "GERMLINE", f"Expected GERMLINE at c=0.999999 in normal-LOH, got {w_hi[4]} (post={w_hi[12]})"
    assert abs(w_hi[12] - chance) < 1e-5, f"Expected exact Bayes post~{chance:.6f}, got {w_hi[12]:.6f}"
    assert w_hi[11] < c_hi[11] - 15.0, f"Expected large negative log_bf shift on GERMLINE lost-copy call, got {w_hi[11]} vs {c_hi[11]}"
    w_id = _weigh_lost_copy_call(c_hi, lost, 1.0)
    assert w_id[4] == "PASS" and abs(w_id[12] - 0.999999) < 1e-12 and abs(w_id[11] - c_hi[11]) < 1e-12
    c_scan = _mk_call("chr1", 1000, "A" * 301, "A", "PASS", 0.80)
    c_pair = _mk_call("chr1", 1000, "A" * 301, "A", "PASS", 0.95)
    merged = _merge_paired_calls([c_scan], [c_pair], [], chance, {"chr1": 0})
    assert len(merged) == 1 and abs(merged[0][12] - 0.95) < 1e-12


def test_v090_ploidy_em_max_iter_ll_snap_consistency():
    """Guard Beta-Binomial 1D-Newton _em_step so reported log-likelihood matches returned clone parameters even at max_iter=1."""
    from scipy.special import betaln, gammaln
    from solvus.ploidy import _fit_snv_clones_bic, _logsumexp

    rng = np.random.default_rng(9091)
    n_var = 200
    dp = rng.integers(50, 90, size=n_var).astype(np.int64)
    true_p = np.where(np.arange(n_var) < 120, 0.35, 0.10)
    alt = rng.binomial(dp, true_p).astype(np.int64)
    alt[0] = 1  # ensures k_min_trunc == 0 for closed-form exact marginal LL verification
    snv_seg = np.zeros(n_var, dtype=np.int64)
    n_maj = np.array([1.0], dtype=np.float64)
    n_min = np.array([1.0], dtype=np.float64)
    res = _fit_snv_clones_bic(
        snv_seg, dp, alt, n_maj, n_min, rho=0.70, conc=25.0, max_iter=1,
    )
    ccfs = np.asarray(res["clone_ccfs"], dtype=np.float64)
    wts = np.asarray(res["clone_weights"], dtype=np.float64)
    unit = (0.70 * 1.0) / (0.70 * 2.0 + 2.0 * (1.0 - 0.70))
    assert np.isfinite(res["ll"]) and len(ccfs) >= 2
    alt_f = alt.astype(np.float64)
    dp_f = dp.astype(np.float64)
    lcomb = gammaln(dp_f + 1.0) - gammaln(alt_f + 1.0) - gammaln(dp_f - alt_f + 1.0)
    conc = 25.0
    cols = []
    for k in range(len(ccfs)):
        p = np.clip(unit * ccfs[k], 1e-6, 0.999)
        a_p = p * conc
        b_p = (1.0 - p) * conc
        ll_u = lcomb + betaln(alt_f + a_p, (dp_f - alt_f) + b_p) - betaln(a_p, b_p)
        cols.append(ll_u + np.log(max(wts[k], 1e-9)))
    ll_exact = float(np.sum(_logsumexp(np.column_stack(cols), axis=1)))
    assert abs(res["ll"] - ll_exact) < 0.05, (
        f"Reported LL ({res['ll']:.6f}) disagrees with returned params exact LL ({ll_exact:.6f})"
    )


def test_v090_deep_shared_artifact_no_nan_meet(tmp_path: Path):
    """Guard NoiseField::meet() against 0.0/0.0=NaN on ultra-deep shared artifact loci (m == 0 linked reads)."""
    pysam = pytest.importorskip("pysam")
    rng = np.random.default_rng(9092)
    L = 120_000
    ref_seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=L)])
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chrD\n{ref_seq}\n", encoding="utf-8")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrD", "LN": L}]}
    alt_map = {"A": "G", "C": "T", "G": "A", "T": "C"}

    het_pos = {10_000 + 800 * i for i in range(100)}
    deep_pos = 55_000

    def mk_bam(path: Path, seed: int) -> None:
        rr = np.random.default_rng(seed)
        rlen = 1000
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as ob:
            qid = 0
            for s0 in range(0, L - rlen, 25):
                qid += 1
                seq = list(ref_seq[s0 : s0 + rlen])
                hap = int(rr.random() < 0.5)
                if hap:
                    for hp in het_pos:
                        if s0 <= hp < s0 + rlen:
                            seq[hp - s0] = alt_map[seq[hp - s0]]
                a = pysam.AlignedSegment(ob.header)
                a.query_name = f"bg_{qid}"
                a.flag = 0 if (qid & 1) == 0 else 16
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigar = ((0, rlen),)
                a.query_sequence = "".join(seq)
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                ob.write(a)
            for k in range(620):
                qid += 1
                off = 8 + (k % 7)
                s0 = deep_pos - off
                seq = list(ref_seq[s0 : s0 + rlen])
                if k < 220:
                    seq[off] = alt_map[seq[off]]
                a = pysam.AlignedSegment(ob.header)
                a.query_name = f"dp_{qid}"
                a.flag = 0 if (k & 1) == 0 else 16
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigar = ((0, rlen),)
                a.query_sequence = "".join(seq)
                a.query_qualities = pysam.qualitystring_to_array("I" * rlen)
                ob.write(a)
        raw = path.with_suffix(".u.bam")
        path.rename(raw)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb = tmp_path / "T.bam", tmp_path / "N.bam"
    mk_bam(tb, 11)
    mk_bam(nb, 12)
    od = tmp_path / "out"
    res = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), region=f"chrD:1-{L}", threads=4)
    assert res["diagnostics"]["nan_count"] == 0 and res["diagnostics"]["inf_count"] == 0
    assert res["n_snvs_pass"] == 0, f"Expected 0 PASS SNVs on deep shared read-end artifact null, got {res['n_snvs_pass']}"


def test_v090_fit_shapes_deep_5000x_log_space_no_nan(tmp_path: Path):
    """Guard NoiseField::fit_shapes() against 0.0*(+Inf)=NaN overflow on 5,000x deep panels and multi-shard judge() LOH."""
    import shutil as _sh
    gxx = _sh.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    src_dir = Path(__file__).resolve().parents[1] / "src"
    if not (src_dir / "solvus_core/noise_field.hpp").exists():
        pytest.skip("C++ headers not adjacent to installed test path")

    cpp = tmp_path / "test_fit_shapes_5000x.cpp"
    bin_p = tmp_path / "test_fit_shapes_5000x"
    cpp.write_text(
        r'''#include <cmath>
#include <cstdio>
#include <vector>
#define private public
#include "solvus_core/noise_field.hpp"
#undef private
using namespace solvus::noise;

static uint32_t mk_code(int bq, int strand) {
    return (static_cast<uint32_t>(bq) << kShift[kBaseQ]) | (static_cast<uint32_t>(strand) << kShift[kStrand]);
}
static Site add_s(Evidence& ev, int32_t pos, int16_t place, uint8_t ref, uint8_t alt, int kT, int rT, int kN, int rN) {
    Site s{};
    s.chrom = 0; s.pos = pos; s.place = place; s.part = 0;
    s.ref = ref; s.alt = alt; s.cls = static_cast<uint8_t>(pyrimidine_class(ref, alt));
    s.group = 0; s.cell = 0; s.copy = 0;
    s.k[0] = kT; s.r[0] = rT; s.credible[0] = kT; s.event[0] = (kT >= 2);
    s.k[1] = kN; s.r[1] = rN; s.credible[1] = kN; s.event[1] = (kN >= 2);
    auto& g = ev.groups[0];
    std::vector<uint32_t> v;
    for (int l = 0; l < 2; ++l) {
        int kk = l == 0 ? kT : kN, rr = l == 0 ? rT : rN;
        s.at[l][0] = static_cast<uint32_t>(g.size());
        v.clear();
        for (int j = 0; j < kk; ++j) v.push_back(static_cast<uint32_t>(j & 1));
        if (!v.empty()) add_groups(g, v);
        s.at[l][1] = static_cast<uint32_t>(g.size());
        v.clear();
        for (int j = 0; j < rr; ++j) v.push_back(static_cast<uint32_t>(j & 1));
        if (!v.empty()) add_groups(g, v);
        s.at[l][2] = static_cast<uint32_t>(g.size());
    }
    return s;
}
int main() {
    // 1. Direct 5,000x deep-panel NoiseField::fit_shapes() overflow guard:
    //    15 overdispersed C>A error hotspots (p[kError]=1) + 15 deep clonal C>A somatic SNVs (kT=2500, p[kSomatic]=1, p[kError]=0).
    //    Linear-space exp(chance(now) - q.now) overflows to +Inf -> 0.0 * (+Inf) = NaN cliff (-690.78 nats/site) pinning shape[0] > 3.0;
    //    log-space fit_shapes() drops cleanly to shape[0] < 0.25 with zero NaN.
    Evidence ev{};
    ev.callable = 1e4; ev.believed = {1, 1}; ev.error = {3e-4, 3e-4}; ev.span = {150.0, 150.0};
    for (int l = 0; l < 2; ++l) for (size_t i = 0; i < kDistances; ++i) ev.shared[l][i] = distances()[i] < 150.0 ? std::max(0.0, 1.0 - distances()[i] / 150.0) : 0.0;
    ev.chroms = {"chr1"}; ev.groups.assign(1, {}); ev.code = {mk_code(6, 0), mk_code(6, 1)};
    ev.depth[static_cast<size_t>(depth_bin(5000)) * kDepthBins + depth_bin(5000)] = 1e4;
    ev.cell_share[0] = 1.0; for (int r = 0; r < 4; ++r) ev.copy_share[r][0] = 1.0;
    for (int l = 0; l < 2; ++l) {
        ev.need[l].fill(10);
        ev.lib[l].count.assign(2, {});
        for (int ci = 0; ci < 2; ++ci) {
            for (int b = 0; b < 4; ++b) ev.lib[l].count[ci][b] = 1.25e9;
            for (int sub = 0; sub < 12; ++sub) ev.lib[l].count[ci][4 + sub] = 3.75e5;
        }
        for (int r2 = 0; r2 < 2; ++r2)
            for (int sub = 0; sub < 12; ++sub)
                for (int ctx = 0; ctx < 256; ++ctx) {
                    const size_t k = static_cast<size_t>((r2 * 12 + sub) * kContexts + ctx);
                    ev.lib[l].ctx_bases[k * 8 + 6] = 1e6;
                    ev.lib[l].ctx_errors[k * 8 + 6] = 300.0;
                }
    }
    Probe pr{}; pr.cell = 0;
    for (int ax = 0; ax < kAxes; ++ax) {
        if (ax == kBaseQ) pr.n[ax][6] = 5000;
        else if (ax == kStrand) { pr.n[ax][0] = 2500; pr.n[ax][1] = 2500; }
        else pr.n[ax][0] = 5000;
    }
    ev.probe.assign(200, pr); ev.place = {1e4}; ev.place_key = {0};
    int32_t pos = 1000;
    for (int i = 0; i < 15; ++i, pos += 100) ev.sites.push_back(add_s(ev, pos, 0, 1, 0, 15 + (i % 11), 4985 - (i % 11), 15 + (i % 11), 4985 - (i % 11)));
    Evidence ev_ref = ev;
    for (int i = 0; i < 15; ++i, pos += 100) ev.sites.push_back(add_s(ev, pos, 0, 1, 0, 2500, 2500, 0, 5000));

    NoiseField nf_ref(ev_ref, 2);
    nf_ref.callable = ev_ref.callable;
    nf_ref.setup();
    for (size_t i = 0; i < 15; ++i) { nf_ref.post[i] = Posterior{}; nf_ref.post[i].p[kError] = 1.0f; }
    nf_ref.shape[0] = 10.0;
    nf_ref.even[0] = 0.0;
    nf_ref.fit_shapes();

    NoiseField nf(ev, 2);
    nf.callable = ev.callable;
    nf.setup();
    for (size_t i = 0; i < 15; ++i) { nf.post[i] = Posterior{}; nf.post[i].p[kError] = 1.0f; }
    for (size_t i = 15; i < 30; ++i) { nf.post[i] = Posterior{}; nf.post[i].p[kSomatic] = 1.0f; }
    nf.shape[0] = 10.0;
    nf.even[0] = 0.0;
    nf.fit_shapes();
    if (!std::isfinite(nf.shape[0]) || std::fabs(nf.shape[0] - nf_ref.shape[0]) > 0.25) {
        std::fprintf(stderr, "FAIL fit_shapes 5000x invariance: with_clonal=%.5f vs ref=%.5f\n", nf.shape[0], nf_ref.shape[0]);
        return 1;
    }

    // 2. Multi-shard judge() normal-LOH with disjoint rate_used + empty-shard-1 judge() safety!
    auto build_shard = [&](int bq, double k_err, bool add_loh) {
        Evidence s{};
        s.callable = 1e6; s.believed = {1, 1}; s.error = {1e-3, 1e-3}; s.span = {150.0, 150.0};
        for (int l = 0; l < 2; ++l) for (size_t i = 0; i < kDistances; ++i) s.shared[l][i] = distances()[i] < 150.0 ? std::max(0.0, 1.0 - distances()[i] / 150.0) : 0.0;
        s.chroms = {"chr1"}; s.groups.assign(1, {}); s.code = {mk_code(bq, 0), mk_code(bq, 1)};
        s.depth[static_cast<size_t>(depth_bin(50)) * kDepthBins + depth_bin(50)] = 1e6;
        s.cell_share[0] = 1.0; for (int r = 0; r < 4; ++r) s.copy_share[r][0] = 1.0;
        for (int l = 0; l < 2; ++l) {
            s.need[l].fill(2); s.lib[l].count.assign(2, {});
            for (int ci = 0; ci < 2; ++ci) { s.lib[l].count[ci][0] = 2.5e7; s.lib[l].count[ci][4] = 0.5 * k_err; }
            for (int r2 = 0; r2 < 2; ++r2)
                for (int sub = 0; sub < 12; ++sub) {
                    const size_t k = static_cast<size_t>((r2 * 12 + sub) * kContexts + 0);
                    s.lib[l].ctx_bases[k * 8 + static_cast<size_t>(bq)] = 1e6;
                    s.lib[l].ctx_errors[k * 8 + static_cast<size_t>(bq)] = k_err * 0.02;
                }
        }
        Probe p2{}; p2.cell = 0;
        for (int ax = 0; ax < kAxes; ++ax) {
            if (ax == kBaseQ) p2.n[ax][bq] = 50;
            else if (ax == kStrand) { p2.n[ax][0] = 25; p2.n[ax][1] = 25; }
            else p2.n[ax][0] = 50;
        }
        s.probe.assign(200, p2); s.place = {5e5, 5e5}; s.place_key = {0, 1};
        int32_t q = 1000;
        for (int i = 0; i < 100; ++i, q += 500) s.sites.push_back(add_s(s, q, 0, 0, 1, 25, 25, 25, 25));
        for (int i = 0; i < 60; ++i, q += 500)  s.sites.push_back(add_s(s, q, 0, 0, 1, 50, 0, 50, 0));
        for (int i = 0; i < 30; ++i, q += 500)  s.sites.push_back(add_s(s, q, 0, 0, 1, 20, 30, 0, 50));
        if (add_loh) {
            q = 100000;
            for (int i = 0; i < 40; ++i, q += 500) s.sites.push_back(add_s(s, q, 1, 0, 1, 25, 25, 50, 0));
            for (int i = 0; i < 30; ++i, q += 500) s.sites.push_back(add_s(s, q, 1, 0, 1, 50, 0, 50, 0));
            for (int i = 0; i < 20; ++i, q += 500) s.sites.push_back(add_s(s, q, 1, 0, 1, 25, 25, 0, 50));
        }
        return s;
    };
    Evidence ev1 = build_shard(1, 3e6, false);
    Evidence ev2 = build_shard(6, 5000, true);
    NoiseField nf2(ev1, 2);
    nf2.run(40);
    auto post2 = nf2.judge(ev2);
    int lost_fp = 0;
    for (size_t i = post2.size() - 20; i < post2.size(); ++i) if (post2[i].p[kSomatic] >= 0.5f) ++lost_fp;
    if (lost_fp != 0) { std::fprintf(stderr, "FAIL multi-shard judge LOH: lost_fp=%d/20\n", lost_fp); return 2; }
    Evidence empty_ev{}; empty_ev.callable = 0;
    NoiseField nf_empty(empty_ev, 2); nf_empty.run(40);
    if (!nf_empty.judge(ev2).empty()) return 3;
    return 0;
}
''',
        encoding="utf-8",
    )
    subprocess.run([gxx, "-std=c++20", "-O2", "-fopenmp", f"-I{src_dir}", str(cpp), "-o", str(bin_p)], check=True)
    pr = subprocess.run([str(bin_p)], capture_output=True, text=True)
    assert pr.returncode == 0, f"C++ guard failed (rc={pr.returncode}): {pr.stderr}"

def test_v090_rc4_weigh_lost_copy_saturated_p0_and_span_overlap():
    """Guard _weigh_lost_copy_call for saturated p0==1.0 log_bf (no -690 cliff) and full deleted-span overlap."""
    import math
    from solvus.somatic import _weigh_lost_copy_call

    lost = [("chr1", 1200, 2000)]
    c_sat = ("chr1", 1500, "A" + "C" * 400, "A", "PASS", 50, 25, 50, 0, 0.5, 0.0, 35.0, 1.0, 0.0, 1, 0, 12, 13, 12, 13, 12, 13, 0, 0)
    w_sat = _weigh_lost_copy_call(c_sat, lost, 0.00285)
    assert w_sat[4] == "GERMLINE"
    assert abs(w_sat[12] - 0.00285) < 1e-6
    expected_lbf = -math.log((1.0 - 0.00285) / 0.00285)
    assert math.isfinite(w_sat[11]) and abs(w_sat[11] - expected_lbf) < 1e-4, f"got lbf={w_sat[11]}"
    w_one = _weigh_lost_copy_call(c_sat, lost, 1.0)
    assert w_one[11] == 35.0 and w_one[4] == "PASS"

    c_span = ("chr1", 999, "A" + "G" * 500, "A", "PASS", 50, 25, 50, 0, 0.5, 0.0, 20.0, 0.999999, 0.0, 1, 0, 12, 13, 12, 13, 12, 13, 0, 0)
    w_span = _weigh_lost_copy_call(c_span, lost, 0.00285)
    assert w_span[4] == "GERMLINE" and abs(w_span[12] - 0.00285) < 1e-5


def test_v090_rc4_ploidy_pure_binomial_closed_form():
    """Guard _fit_snv_clones_bic pure Binomial mode (conc=0.0) uses exact closed-form update & empty-safe _counts."""
    import numpy as np
    from solvus.ploidy import _fit_snv_clones_bic

    rng = np.random.default_rng(7)
    n_c, n_s = 120, 80
    dp = np.full(n_c + n_s, 100, dtype=np.int32)
    alt = np.concatenate([rng.binomial(100, 0.40, n_c), rng.binomial(100, 0.16, n_s)]).astype(np.int32)
    seg = np.zeros(n_c + n_s, dtype=np.int32)
    n_maj = np.array([1], dtype=np.int32)
    n_min = np.array([1], dtype=np.int32)
    res = _fit_snv_clones_bic(seg, dp, alt, n_maj, n_min, rho=0.80, conc=0.0)
    assert res["converged"] and res["n_clones"] == 2
    assert any(abs(c - 0.40) < 0.08 for c in res["clone_ccfs"])
    res_1 = _fit_snv_clones_bic(seg, dp, alt, n_maj, n_min, rho=0.80, conc=0.0, max_iter=1)
    assert np.isfinite(res_1["ll"]) and res_1["n_clones"] >= 1
    res_tiny = _fit_snv_clones_bic(np.array([0], dtype=np.int32), np.array([50], dtype=np.int32),
                                   np.array([20], dtype=np.int32), n_maj, n_min, rho=0.80, conc=0.0)
    assert np.isfinite(res_tiny["ll"])


def test_v090_rc4_cpp_edge_guards(tmp_path: Path):
    """Guard RC4 C++ fixes: indel_model TiN leak isolation on tumor-only artifacts, explicit operator+=, BamWindow >16kb limit, align_gaps boundary, and contig-start pos0==0."""
    import shutil as _sh
    gxx = _sh.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    src_dir = Path(__file__).resolve().parents[1] / "src"
    if not (src_dir / "solvus_core/indel_model.hpp").exists():
        pytest.skip("C++ headers not adjacent to installed test path")

    bs_txt = (src_dir / "solvus_core/bam_scanner.hpp").read_text()
    assert "limit = std::max(hi, lo + (1 << 14));" in bs_txt
    ir_txt = (src_dir / "solvus_core/indel_reads.hpp").read_text()
    assert "if (g.r < from || g.r >= to + kPad ||" in ir_txt
    assert "reinterpret_cast<int64_t*>" not in ir_txt
    im_txt = (src_dir / "solvus_core/indel_model.hpp").read_text()
    assert "reinterpret_cast<double*>" not in im_txt
    ic_txt = (src_dir / "solvus_core/indel_caller.cpp").read_text()
    assert "if (p.s.from + g.at > 0)" in ic_txt

    chk_hts = subprocess.run([gxx, "-std=c++20", "-fsyntax-only", "-x", "c++", "-"], input="#include <htslib/bgzf.h>\n", capture_output=True, text=True)
    if chk_hts.returncode != 0:
        pytest.skip("htslib headers not installed")

    cpp = tmp_path / "test_rc4_indel_guards.cpp"
    bin_p = tmp_path / "test_rc4_indel_guards"
    cpp.write_text(
        r'''#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <span>
#include <string>
#include <utility>
#include <vector>
#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#define private public
#include "solvus_core/indel_model.hpp"
#undef private

using namespace solvus::indel;

int main() {
    // A. Explicit operator+= checks under UBSan (Habits, LookSums, EventSums)
    Habits h1{}, h2{};
    h1.bases[0] = 10; h2.bases[0] = 5; h1.born_gaps = 2; h2.born_gaps = 3; h1.positions = 100; h2.positions = 50;
    h1 += h2;
    if (h1.bases[0] != 15 || h1.born_gaps != 5 || h1.positions != 150) return 1;

    Model::LookSums l1{}, l2{};
    l1.seen[1][0] = 2.5; l2.seen[1][0] = 1.5; l1.sort[0][0] = 3.0; l2.sort[0][0] = 4.0;
    l1 += l2;
    if (std::fabs(l1.seen[1][0] - 4.0) > 1e-12 || std::fabs(l1.sort[0][0] - 7.0) > 1e-12) return 2;

    Model::EventSums e1{}, e2{};
    e1.som[0] = 1.25; e2.som[0] = 2.75; e1.fit = -10.0; e2.fit = -5.5;
    e1 += e2;
    if (std::fabs(e1.som[0] - 4.0) > 1e-12 || std::fabs(e1.fit + 15.5) > 1e-12) return 3;

    // B. TiN leakage isolation in further(): with leak=0.20, p.stack=1, tumor alt=50/100, normal alt=10/100 (10% TiN leak),
    //    fit[kFitOf[0]] (somatic, allowed to leak into normal) MUST exceed fit[0] (tumor-only artifact, MUST NOT leak)!
    Hints hints{};
    hints.leak = 0.20;
    hints.leak_spread = 200.0;
    Model m(1, hints, {});
    Stretch s{};
    s.chrom = 0; s.from = 1000; s.to = 1010; s.before = 'A';
    s.allele = {"ACGTACGTAC", "ACGTTACGTAC"};
    s.intron = {0, 0};
    s.first = {0, 1, 2};
    s.set = {0, 1};
    s.seen = {
        {0, 0, 2, 50.0},
        {1, 0, 2, 50.0},
        {0, 1, 2, 90.0},
        {1, 1, 2, 10.0},
    };
    std::vector<Stretch> vs;
    vs.push_back(std::move(s));
    m.take(std::span<Stretch>(vs));
    m.totals.positions = 1e6;
    m.start();
    m.places[0].stack = 1;
    m.take_logs();
    Model::Sight x;
    m.look(m.places[0], x);
    Kept k{};
    m.find(m.places[0], x, k);
    if (k.slots.empty() || k.slots[0].further.empty()) {
        std::fprintf(stderr, "FAIL: no further candidate generated under TiN\n");
        return 4;
    }
    const auto& f0 = k.slots[0].further[0];
    double max_som = -1e300, max_art = -1e300;
    for (int i = 0; i < kShares; ++i) {
        max_som = std::max(max_som, f0.fit[kFitOf[0]][i]);
        max_art = std::max(max_art, f0.fit[0][i]);
    }
    if (!(max_som > max_art + 5.0)) {
        std::fprintf(stderr, "FAIL TiN leak isolation: max_som=%.3f vs max_art=%.3f (expected max_som >> max_art)\n", max_som, max_art);
        return 5;
    }
    return 0;
}
''',
        encoding="utf-8",
    )
    cp = subprocess.run([gxx, "-std=c++20", "-O2", "-fopenmp", "-fsanitize=undefined", f"-I{src_dir}", str(cpp), "-lhts", "-o", str(bin_p)], capture_output=True, text=True)
    assert cp.returncode == 0, f"g++ compile failed:\n{cp.stderr}"
    pr = subprocess.run([str(bin_p)], capture_output=True, text=True)
    assert pr.returncode == 0, f"RC4 C++ guard failed (rc={pr.returncode}): {pr.stderr}"


def test_v090_rc4_tile_boundary_and_contig_start_indel(tmp_path: Path):
    """Guard Tile::align_gaps at exact tile boundary g.r==65536 and indel_caller right-anchor at contig start pos0==0 (never POS=0)."""
    import gzip, random
    pysam = pytest.importorskip("pysam")
    from solvus import call_somatic

    rng = random.Random(904)
    seq = "".join(rng.choice("ACGT") for _ in range(140_000))
    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref_fa))

    t_bam = tmp_path / "t.bam"
    n_bam = tmp_path / "n.bam"

    def _mk_bam(path: Path, is_tumor: bool):
        hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": len(seq)}]}
        recs = []
        r = random.Random(1001 if is_tumor else 2002)
        for lo, hi in [(0, 2000), (64500, 66500)]:
            for pos in range(lo, hi - 150, 4):
                is_alt = is_tumor and (r.random() < 0.48)
                if lo == 64500 and is_alt and pos + 20 <= 65536 <= pos + 130:
                    off = 65536 - pos
                    s_read = seq[pos:65536] + seq[65539:pos + 153]
                    cigar = [(0, off), (2, 3), (0, 150 - off)]
                else:
                    s_read = seq[pos:pos + 150]
                    cigar = [(0, 150)]
                a = pysam.AlignedSegment()
                a.query_name = f"r_{lo}_{pos}_{len(recs)}"
                a.query_sequence = s_read
                a.flag = 16 if (len(recs) & 1) else 0
                a.reference_id = 0
                a.reference_start = pos
                a.mapping_quality = 60
                a.cigartuples = cigar
                a.query_qualities = pysam.qualitystring_to_array("I" * len(s_read))
                recs.append(a)
        recs.sort(key=lambda x: x.reference_start)
        with pysam.AlignmentFile(str(path), "wb", header=hdr) as out:
            for a in recs:
                out.write(a)
        pysam.index(str(path))

    _mk_bam(t_bam, True)
    _mk_bam(n_bam, False)
    out_dir = tmp_path / "out"
    call_somatic(str(t_bam), str(ref_fa), str(out_dir), normal_bam=str(n_bam), threads=2)
    vcf_lines = [l for l in gzip.open(out_dir / "somatic.vcf.gz", "rt") if not l.startswith("#")]
    for l in vcf_lines:
        assert int(l.split("\t")[1]) >= 1, f"Invalid VCF POS<=0: {l}"
    found_boundary = any(
        abs(int(l.split("\t")[1]) - 65536) <= 10 and len(l.split("\t")[3]) - len(l.split("\t")[4]) == 3
        for l in vcf_lines
    )
    assert found_boundary, f"Tile-boundary deletion at g.r==65536 was dropped! VCF lines: {vcf_lines}"
