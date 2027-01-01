"""Public archive pairs (QUAL='*' & cross-platform soft-clip germline indels/Alus) and unilateral FFPE indels."""
from __future__ import annotations

import gzip
import subprocess
from pathlib import Path

import numpy as np
import pysam
import solvus


def _read_pass_calls(vcf_path: Path) -> list[tuple[str, int, str, str, str]]:
    out = []
    opener = gzip.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            cols = ln.rstrip("\n").split("\t")
            if cols[6] == "PASS":
                out.append((cols[0], int(cols[1]), cols[3], cols[4], cols[7]))
    return out


def test_v017_cross_platform_softclipped_germline_indels_and_alu_tsd_zero_fp(tmp_path: Path) -> None:
    """Cross-platform HiFi-like spanning CIGAR vs 2x150 short-read Normal soft-clips at 14bp INS, 85bp repeat INS, & 320bp Alu DEL (22bp TSD) must emit 0 FPs while calling true somatic 75bp INS."""
    rng = np.random.default_rng(18001)
    L = 320_000
    bases = np.array(list("ACGT"))
    seq_arr = bases[rng.integers(0, 4, size=L)]
    # Plant 22 bp identical Alu TSD microhomology at 180,000 and 180,320!
    tsd = list("TCACTGCAACCTCCGCCTCCTG")
    for k, ch in enumerate(tsd):
        seq_arr[180_000 + k] = ch
        seq_arr[180_320 + k] = ch
    seq = "".join(seq_arr)

    fa = tmp_path / "ref.fa"
    with open(fa, "w") as f:
        f.write(">chr20\n")
        for i in range(0, L, 80):
            f.write(seq[i : i + 80] + "\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr20", "LN": L}], "RG": [{"ID": "1", "SM": "S"}]})

    ins14 = "GACCATCCTGGCTA"
    ins85 = "GAAGA" * 17
    som75 = "CCGTA" * 15

    recs_t: list[pysam.AlignedSegment] = []
    recs_n: list[pysam.AlignedSegment] = []

    def add_seg(lst: list[pysam.AlignedSegment], qname: str, flag: int, pos0: int, cigar: list[tuple[int, int]], rseq: str) -> None:
        a = pysam.AlignedSegment(hdr)
        a.query_name = qname
        a.flag = flag
        a.reference_id = 0
        a.reference_start = pos0
        a.mapping_quality = 60
        a.cigartuples = cigar
        a.query_sequence = rseq
        a.query_qualities = pysam.qualitystring_to_array("I" * len(rseq))
        a.set_tag("RG", "1")
        lst.append(a)

    # Background 40x Tumor + 40x Normal
    for i in range(85_000):
        pos0 = int(rng.integers(500, L - 1500))
        fl = 16 if (i % 2 == 1) else 0
        add_seg(recs_t if (i % 2 == 0) else recs_n, f"bg_{i}", fl, pos0, [(0, 150)], seq[pos0 : pos0 + 150])

    # 1. Germline 14 bp insertion at 60,000: spanning CIGAR in Tumor, right-soft-clipped in Normal (with long 66bp matching post-indel tail > 14+10!)
    for j in range(18):
        fl = 16 if (j % 2 == 1) else 0
        s0 = 60_000 - 70 - (j % 10)
        l_pre = 60_000 - s0
        r_suf = 150 - l_pre - len(ins14)
        t_seq = seq[s0:60_000] + ins14 + seq[60_000 : 60_000 + r_suf]
        add_seg(recs_t, f"g14_t_{j}", fl, s0, [(0, l_pre), (1, len(ins14)), (0, r_suf)], t_seq)
        add_seg(recs_n, f"g14_n_{j}", fl, s0, [(0, l_pre), (4, len(ins14) + r_suf)], t_seq)

    # 2. Germline 85 bp repeat insertion at 120,000: spanning long reads in Tumor, 150bp soft-clipped short reads in Normal (clip=65bp < 85bp!)
    for j in range(18):
        fl = 16 if (j % 2 == 1) else 0
        s_t = 120_000 - 250
        t_seq = seq[s_t:120_000] + ins85 + seq[120_000 : 120_000 + 250]
        add_seg(recs_t, f"g85_t_{j}", fl, s_t, [(0, 250), (1, len(ins85)), (0, 250)], t_seq)
        if j % 2 == 0:
            s_n = 120_000 - 85
            n_seq = seq[s_n:120_000] + ins85[:65]
            add_seg(recs_n, f"g85_n_{j}", fl, s_n, [(0, 85), (4, 65)], n_seq)
        else:
            n_seq = ins85[-65:] + seq[120_000 : 120_000 + 85]
            add_seg(recs_n, f"g85_n_{j}", fl, 120_000, [(4, 65), (0, 85)], n_seq)

    # 3. Germline 320 bp Alu deletion at 180,000..180,320 with 22 bp TSD microhomology: spanning CIGAR in Tumor, soft-clipped after 22bp TSD in Normal!
    for j in range(16):
        fl = 16 if (j % 2 == 1) else 0
        s_t = 180_000 - 120
        t_seq = seq[s_t:180_000] + seq[180_320 : 180_320 + 120]
        add_seg(recs_t, f"galu_t_{j}", fl, s_t, [(0, 120), (2, 320), (0, 120)], t_seq)
        # Normal aligns right through all 22 identical TSD bases (ending at 180,022, 22bp > kFar=10 past 180,000!) then soft-clips 48bp!
        s_n = 180_000 - 80
        n_seq = seq[s_n:180_022] + seq[180_342 : 180_342 + 48]
        add_seg(recs_n, f"galu_n_{j}", fl, s_n, [(0, 102), (4, 48)], n_seq)

    # 4. True somatic 75 bp insertion at 240,000 (Tumor only, Normal wild-type!)
    for j in range(18):
        fl = 16 if (j % 2 == 1) else 0
        s_t = 240_000 - 200
        t_seq = seq[s_t:240_000] + som75 + seq[240_000 : 240_000 + 200]
        add_seg(recs_t, f"som75_t_{j}", fl, s_t, [(0, 200), (1, len(som75)), (0, 200)], t_seq)

    for p_out, rlist in [(tmp_path / "t.bam", recs_t), (tmp_path / "n.bam", recs_n)]:
        rlist.sort(key=lambda x: (x.reference_start, x.query_name))
        with pysam.AlignmentFile(str(p_out), "wb", header=hdr) as ob:
            for r in rlist:
                ob.write(r)
        subprocess.run(["samtools", "index", str(p_out)], check=True)

    out_dir = tmp_path / "out"
    solvus.call_somatic(tumor_bam=str(tmp_path / "t.bam"), normal_bam=str(tmp_path / "n.bam"), ref_fasta=str(fa), out_dir=str(out_dir), threads=2)
    calls = _read_pass_calls(out_dir / "somatic.vcf.gz")
    germline_leaks = [c for c in calls if any(abs(c[1] - gp) < 500 for gp in (60_000, 120_000, 180_000))]
    som_hits = [c for c in calls if abs(c[1] - 240_000) < 200 and len(c[3]) > 50]
    assert len(germline_leaks) == 0, f"Expected 0 germline soft-clip leaks, got {germline_leaks}"
    assert len(som_hits) >= 1, f"Expected true somatic 75bp insertion near 240,000, got {calls}"


def test_v017_qual_star_ffpe_normal_vs_fresh_normal_zero_fp_and_somatic_recall(tmp_path: Path) -> None:
    """QUAL='*' (missing base qualities) FFPE normal vs calibrated fresh normal must emit 0 FPs on 2-3 read unilateral cycle errors & FFPE indels while recalling real double-stranded somatic SNVs."""
    rng = np.random.default_rng(18002)
    L = 300_000
    bases = np.array(list("ACGT"))
    seq = "".join(bases[rng.integers(0, 4, size=L)])

    fa = tmp_path / "ref.fa"
    with open(fa, "w") as f:
        f.write(">chr20\n")
        for i in range(0, L, 80):
            f.write(seq[i : i + 80] + "\n")
    subprocess.run(["samtools", "faidx", str(fa)], check=True)
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr20", "LN": L}], "RG": [{"ID": "1", "SM": "S"}]})

    def build_pair(with_somatic: bool, sub_dir: Path) -> list[tuple[str, int, str, str, str]]:
        sub_dir.mkdir(parents=True, exist_ok=True)
        recs_t: list[pysam.AlignedSegment] = []
        recs_n: list[pysam.AlignedSegment] = []

        # 55x Tumor (QUAL='*', query_qualities=None!) + 45x Normal (Q37!)
        for i in range(200_000):
            pos0 = int(rng.integers(400, L - 400))
            is_t = (i % 20) < 11
            a = pysam.AlignedSegment(hdr)
            a.query_name = f"bg_{i}"
            a.flag = 16 if ((i // 2) % 2 == 1) else 0
            a.reference_id = 0
            a.reference_start = pos0
            a.mapping_quality = 60
            a.cigartuples = [(0, 150)]
            a.query_sequence = seq[pos0 : pos0 + 150]
            if not is_t:
                a.query_qualities = pysam.qualitystring_to_array("I" * 150)
            a.set_tag("RG", "1")
            (recs_t if is_t else recs_n).append(a)

        # 80 unilateral 2..3-read A->C / T->G uncalibrated cycle-error clusters in QUAL='*' Tumor + 15 unilateral FFPE deletions!
        alt_map = {"A": "C", "T": "G", "C": "A", "G": "T"}
        for idx in range(80):
            p0 = 5_000 + idx * 3_200
            n_err = 2 if (idx % 3 != 0) else 3
            fl = 16 if (idx % 2 == 1) else 0
            for j in range(n_err):
                s0 = p0 - 40 - j * 7
                rseq = list(seq[s0 : s0 + 150])
                rseq[p0 - s0] = alt_map[rseq[p0 - s0]]
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"qstar_err_{idx}_{j}"
                a.flag = fl
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigartuples = [(0, 150)]
                a.query_sequence = "".join(rseq)
                a.set_tag("RG", "1")
                recs_t.append(a)

        for idx in range(15):
            p0 = 6_200 + idx * 17_000
            fl = 16 if (idx % 2 == 1) else 0
            for j in range(3):
                s0 = p0 - 50 - j * 3
                ll = p0 - s0
                rl = 148 - ll
                a = pysam.AlignedSegment(hdr)
                a.query_name = f"qstar_ind_{idx}_{j}"
                a.flag = fl
                a.reference_id = 0
                a.reference_start = s0
                a.mapping_quality = 60
                a.cigartuples = [(0, ll), (2, 2), (0, rl)]
                a.query_sequence = seq[s0:p0] + seq[p0 + 2 : p0 + 2 + rl]
                a.set_tag("RG", "1")
                recs_t.append(a)

        if with_somatic:
            for idx in range(6):
                p0 = 20_000 + idx * 40_000
                for j in range(16):
                    s0 = p0 - 60 - (j % 15) * 2
                    rseq = list(seq[s0 : s0 + 150])
                    rseq[p0 - s0] = alt_map[rseq[p0 - s0]]
                    a = pysam.AlignedSegment(hdr)
                    a.query_name = f"som_snv_{idx}_{j}"
                    a.flag = 16 if (j % 2 == 1) else 0
                    a.reference_id = 0
                    a.reference_start = s0
                    a.mapping_quality = 60
                    a.cigartuples = [(0, 150)]
                    a.query_sequence = "".join(rseq)
                    a.set_tag("RG", "1")
                    recs_t.append(a)

        for p_out, rlist in [(sub_dir / "t.bam", recs_t), (sub_dir / "n.bam", recs_n)]:
            rlist.sort(key=lambda x: (x.reference_start, x.query_name))
            with pysam.AlignmentFile(str(p_out), "wb", header=hdr) as ob:
                for r in rlist:
                    ob.write(r)
            subprocess.run(["samtools", "index", str(p_out)], check=True)

        solvus.call_somatic(tumor_bam=str(sub_dir / "t.bam"), normal_bam=str(sub_dir / "n.bam"), ref_fasta=str(fa), out_dir=str(sub_dir / "out"), threads=2)
        return _read_pass_calls(sub_dir / "out" / "somatic.vcf.gz")

    nvn_calls = build_pair(False, tmp_path / "nvn")
    assert len(nvn_calls) == 0, f"Expected 0 FPs on QUAL='*' NvN, got {len(nvn_calls)}: {nvn_calls[:5]}"

    som_calls = build_pair(True, tmp_path / "som")
    som_tp = [c for c in som_calls if any(abs(c[1] - (20_000 + idx * 40_000 + 1)) == 0 for idx in range(6))]
    assert len(som_tp) >= 5, f"Expected >=5/6 true double-stranded somatic SNVs in QUAL='*' BAM, got {som_calls}"


def test_long_deletions_stay_new_where_short_gaps_are_shared_artifacts(tmp_path: Path) -> None:
    rng = np.random.default_rng(1400)
    size, read, cut = 2_000_000, 10_000, 1_400
    genome = "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=size)])
    (tmp_path / "r.fa").write_text(">chr1\n" + "\n".join(genome[i : i + 80] for i in range(0, size, 80)) + "\n")
    pysam.faidx(str(tmp_path / "r.fa"))
    shared = {p: 0.05 + 0.15 * rng.random() for p in range(20_000, size - 20_000, 4_000)}  # a gap in this share of either library
    new = range(21_000, size - 20_000, 50_000)  # a short gap in the tumour alone, as the long ones
    deleted = [150_500, 350_500, 550_500, 750_500]  # in the tumour alone, in three of ten molecules
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": size}], "RG": [{"ID": "1", "SM": "S"}]})
    for name, depth in (("t", 100), ("n", 35)):
        with pysam.AlignmentFile(str(tmp_path / f"{name}.bam"), "wb", header=header) as out:
            for i, start in enumerate(sorted(rng.integers(0, size - read - 2 * cut, size=depth * size // read))):
                start, at, bases, cigar = int(start), int(start), [], []
                gaps = [(p, 3) for p, f in shared.items() if start + 100 < p < start + read - 100 and rng.random() < f]
                gaps += [(p, cut) for p in deleted if name == "t" and start + 500 < p < start + read - 500 and rng.random() < 0.3]
                gaps += [(p, 4) for p in new if name == "t" and start + 100 < p < start + read - 100 and rng.random() < 0.3]
                for p, n in sorted(gaps):
                    if p <= at + 20:
                        continue
                    bases.append(genome[at:p])
                    cigar += [(0, p - at), (2, n)]
                    at = p + n
                bases.append(genome[at : start + read + cut])
                cigar.append((0, start + read + cut - at))
                a = pysam.AlignedSegment(header)
                a.query_name, a.flag, a.reference_id, a.reference_start, a.mapping_quality = f"{name}{i}", 16 * int(rng.integers(0, 2)), 0, start, 60
                a.cigartuples, a.query_sequence = cigar, "".join(bases)
                a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
                a.set_tag("RG", "1")
                out.write(a)
        pysam.index(str(tmp_path / f"{name}.bam"))
    solvus.call_somatic(str(tmp_path / "t.bam"), str(tmp_path / "r.fa"), str(tmp_path / "o"), normal_bam=str(tmp_path / "n.bam"), threads=4)
    calls = _read_pass_calls(tmp_path / "o" / "somatic.vcf.gz")
    assert [p for _, p, ref, alt, _ in calls if len(ref) - len(alt) == cut] == deleted
    assert sum(any(abs(p - q) < 5 for _, p, *_ in calls) for q in new) >= 0.9 * len(new)
    assert len(calls) <= len(deleted) + len(new)
