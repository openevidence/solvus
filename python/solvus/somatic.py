"""Unified somatic SNV/indel calling with zero tuning knobs."""
from __future__ import annotations

import gzip
import math
import os
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

from solvus import _core
from solvus._io import (
    CorruptInputError,
    InputMissingError,
    atomic_write_bytes,
    atomic_write_json,
    build_vcf_v43,
    check_safe_out_dir,
    is_cram_file,
    open_alignment_pysam,
    sanitize_json,
    validate_bam_and_fasta,
    write_vcf_gz_atomic,
)
from solvus.ploidy import _infer_cnv_ploidy_impl, segment_bins_joint


# Gaps of more bases than this, gained or lost, are the scanner's to call; so far it follows deletions of that size only.
_LONGEST_GAP = 2500


def _weigh_lost_copy_call(c: tuple, lost: list[tuple[str, int, int]], chance: float) -> tuple:
    """Exact Bayes update for an insertion or deletion where the normal lost a parental copy; an insertion covers its anchor."""
    pos0 = int(c[1]) - 1
    del_start = pos0 + 1
    del_end = del_start + max(1, len(c[2]) - len(c[3]))
    if not any(c[0] == name and del_start < end and del_end > start for name, start, end in lost):
        return c
    p0 = float(c[12])
    ch = float(chance)
    post = (p0 * ch) / max(p0 + (1.0 - p0) * ch, 1e-300)
    if ch >= 1.0:
        delta_lbf = 0.0
    elif ch <= 0.0:
        delta_lbf = math.log(1e-300)
    else:
        lo_0 = (
            math.log(max(p0, 1e-300) / (1.0 - p0))
            if p0 < 1.0 - 1e-12
            else max(float(c[11]), 27.631021115928547)
        )
        if lo_0 >= 0.0:
            lo_post = -math.log((1.0 - ch) / ch + math.exp(-min(lo_0, 700.0)))
        else:
            lo_post = lo_0 - math.log(1.0 + math.exp(max(lo_0, -700.0)) * (1.0 - ch) / ch)
        delta_lbf = lo_post - lo_0
    lbf = float(c[11]) + delta_lbf
    return (*c[:4], "GERMLINE" if c[4] == "PASS" and post < 0.5 else c[4], *c[5:11], lbf, post, *c[13:])


def _merge_paired_calls(
    scan_calls: list[tuple],
    paired_calls: list[tuple],
    lost: list[tuple[str, int, int]],
    chance: float,
    contig_order: dict[str, int],
) -> list[tuple]:
    """Combine scanner calls whose length changes by more than 900 bases (with normal-LOH Bayes update) and paired SNV/indel calls, deduplicating overlaps."""
    merged: dict[tuple[str, int, str, str], tuple] = {}
    for c in paired_calls:
        key = (c[0], int(c[1]), c[2], c[3])
        prev = merged.get(key)
        if prev is None or float(c[12]) > float(prev[12]):
            merged[key] = c
    for c in scan_calls:
        if abs(len(c[2]) - len(c[3])) <= _LONGEST_GAP:
            continue
        w = _weigh_lost_copy_call(c, lost, chance)
        key = (w[0], int(w[1]), w[2], w[3])
        prev = merged.get(key)
        if prev is None or float(w[12]) > float(prev[12]):
            merged[key] = w
    out = list(merged.values())
    out.sort(key=lambda c: (contig_order[c[0]], c[1], c[2], c[3]))
    return out


def _parse_region(region: str, contig_lens: dict[str, int]) -> list[tuple[str, int, int]]:
    s = region.strip()
    if ":" not in s:
        if s not in contig_lens:
            raise InputMissingError(f"Unknown contig in region: {region}")
        return [(s, 0, contig_lens[s])]
    chrom, span = s.split(":", 1)
    if chrom not in contig_lens:
        raise InputMissingError(f"Unknown contig in region: {region}")
    if "-" not in span:
        raise InputMissingError(f"Invalid region span (expected chrom:start-end): {region}")
    a_s, b_s = span.replace(",", "").split("-", 1)
    start1 = max(1, int(a_s))
    end1 = min(contig_lens[chrom], int(b_s))
    if end1 < start1:
        raise InputMissingError(f"Empty region: {region}")
    return [(chrom, start1 - 1, end1)]


def _parse_bed(bed_path: str, contig_lens: dict[str, int]) -> list[tuple[str, int, int]]:
    if not os.path.isfile(bed_path):
        raise InputMissingError(f"Missing regions_bed: {bed_path}")
    ivs: list[tuple[str, int, int]] = []
    with open(bed_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                p = line.split()
            if len(p) < 3:
                continue
            ch = p[0]
            if ch not in contig_lens:
                continue
            s0 = max(0, int(p[1]))
            e0 = min(contig_lens[ch], int(p[2]))
            if e0 > s0:
                ivs.append((ch, s0, e0))
    if not ivs:
        raise CorruptInputError(f"No valid intervals found in BED: {bed_path}")
    # Merge/keep in canonical contig order preserving segment boundaries
    contig_rank = {c: i for i, c in enumerate(contig_lens.keys())}
    ivs.sort(key=lambda x: (contig_rank[x[0]], x[1], x[2]))
    return ivs


def _load_vcf_variant_set(vcf_path: str) -> set[tuple[str, int, str, str]]:
    if not os.path.isfile(vcf_path):
        raise InputMissingError(f"Missing VCF: {vcf_path}")
    out: set[tuple[str, int, str, str]] = set()
    opener = gzip.open if vcf_path.endswith(".gz") else open
    with opener(vcf_path, "rt", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            ch, pos1, ref = p[0], int(p[1]), p[3].upper()
            for a in p[4].upper().split(","):
                if a and a != "*" and a != ref:
                    out.add((ch, pos1, ref, a))
    return out


def _compute_bin_lrr(depth_bins: list[tuple], mappable_bin: np.ndarray | None = None) -> np.ndarray:
    """Compute per-bin GC-corrected, total-depth-ratio-normalized LRR (NaN on invalid bins)."""
    nb = len(depth_bins)
    out = np.full(nb, np.nan, dtype=np.float64)
    if nb == 0:
        return out
    t_r = np.array([b[4] for b in depth_bins], dtype=np.float64)
    n_r = np.array([b[5] for b in depth_bins], dtype=np.float64)
    gc_b = np.array([b[6] for b in depth_bins], dtype=np.float64)
    ac_b = np.array([b[7] for b in depth_bins], dtype=np.float64)

    valid = (n_r >= 20.0) & (ac_b >= 5000.0) & (t_r >= 0.0)
    if mappable_bin is not None:
        valid &= np.asarray(mappable_bin, dtype=bool)
    if int(valid.sum()) < 3:
        return out

    sum_t = float(t_r[valid].sum())
    sum_n = float(n_r[valid].sum())
    if sum_t <= 0.0 or sum_n <= 0.0:
        return out

    ratio = (t_r[valid] / sum_t) / (n_r[valid] / sum_n)
    raw_lrr = np.log2(np.maximum(ratio, 0.02))
    gc = gc_b[valid] / np.maximum(ac_b[valid], 1.0)
    corr_lrr = raw_lrr.copy()

    # Robust degree-2 GC trend correction via IRLS (Cauchy weights) on standardized GC
    gc_sd = float(np.std(gc))
    if int(valid.sum()) >= 25 and gc_sd >= 0.015:
        x = (gc - float(np.median(gc))) / gc_sd
        X = np.column_stack([np.ones_like(x), x, x * x])
        w = np.ones_like(x)
        coef = np.zeros(3, dtype=np.float64)
        reg = np.diag([0.0, 1.0, 5.0])
        for _ in range(6):
            Xw = X * w[:, None]
            coef = np.linalg.solve(Xw.T @ X + reg, Xw.T @ raw_lrr)
            resid = raw_lrr - X @ coef
            mad = max(0.02, float(np.median(np.abs(resid))) * 1.4826)
            w = 1.0 / (1.0 + (resid / (2.0 * mad)) ** 2)
        corr_lrr = raw_lrr - X @ coef
        # Re-normalize so mean depth ratio equals 1.0 (matches log2((rho*c+2(1-rho))/(rho*psi+2(1-rho))))
        mean_r = float(np.mean(np.power(2.0, np.clip(corr_lrr, -3.0, 3.0))))
        if mean_r > 1e-4:
            corr_lrr -= math.log2(mean_r)

    out[valid] = corr_lrr
    return out


def _segment_lrr_se(bin_lrr: np.ndarray, seg_ids: np.ndarray, n_segs: int, mappable_seg: np.ndarray | None = None) -> np.ndarray:
    """Empirical within-segment LRR median SE from 100 kb bins, shrunk toward global bin MAD."""
    seg_mad = np.zeros(n_segs, dtype=np.float64)
    seg_nb = np.zeros(n_segs, dtype=np.int32)
    valid = np.isfinite(bin_lrr) & (seg_ids >= 0) & (seg_ids < n_segs)
    by_seg: dict[int, list[float]] = defaultdict(list)
    for sid, val in zip(seg_ids[valid].tolist(), bin_lrr[valid].tolist()):
        by_seg[sid].append(val)
    for s, vals in by_seg.items():
        arr = np.asarray(vals, dtype=np.float64)
        seg_nb[s] = int(arr.size)
        if arr.size >= 3:
            seg_mad[s] = 1.4826 * float(np.median(np.abs(arr - float(np.median(arr)))))
    ref_mask = (seg_nb >= 3) & (seg_mad > 0.0)
    if mappable_seg is not None and int((ref_mask & mappable_seg).sum()) >= 1:
        ref_mask &= mappable_seg
    med_mad = float(np.median(seg_mad[ref_mask])) if ref_mask.any() else 0.0
    if med_mad <= 0.0:
        return np.zeros(n_segs, dtype=np.float64)
    # Empirical-Bayes shrinkage toward global bin MAD (4 pseudo-bins) scaled by 1/sqrt(n_bins)
    n0 = 4.0
    nb_f = seg_nb.astype(np.float64)
    sig_b = np.where(seg_nb >= 3, np.sqrt((nb_f * seg_mad * seg_mad + n0 * med_mad * med_mad) / (nb_f + n0)), med_mad)
    return np.where(seg_nb > 0, sig_b / np.sqrt(np.maximum(nb_f, 1.0)), med_mad)


def _cauchy_segment_location(vals: Any) -> float:
    """Robust Cauchy M-estimator for segment LRR location (same 2*MAD scale as _compute_bin_lrr)."""
    arr = np.asarray(vals, dtype=np.float64)
    if arr.size == 0:
        return 0.0
    mu = float(np.median(arr))
    if arr.size < 3:
        return mu
    mad = max(0.01, 1.4826 * float(np.median(np.abs(arr - mu))))
    inv_scale = 1.0 / (2.0 * mad)
    for _ in range(5):
        u = (arr - mu) * inv_scale
        w = 1.0 / (1.0 + u * u)
        w_sum = float(np.sum(w))
        if w_sum <= 0.0:
            break
        mu = float(np.sum(w * arr) / w_sum)
    return mu


def _gc_correct_lrr(
    depth_bins: list[tuple], n_segs: int, mappable_bin: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute GC-corrected segment robust-Cauchy LRR, weights, and per-bin LRR array."""
    seg_lrr = np.zeros(n_segs, dtype=np.float64)
    seg_w = np.zeros(n_segs, dtype=np.float64)
    if not depth_bins or n_segs <= 0:
        return seg_lrr, seg_w, np.zeros(0, dtype=np.float64)

    seg_ids = np.array([b[0] for b in depth_bins], dtype=np.int32)
    for b in depth_bins:
        seg_w[b[0]] += max(1.0, float(b[3] - b[2]))

    bin_lrr = _compute_bin_lrr(depth_bins, mappable_bin)
    valid = np.isfinite(bin_lrr)
    by_seg: dict[int, list[float]] = defaultdict(list)
    for sid, val in zip(seg_ids[valid].tolist(), bin_lrr[valid].tolist()):
        by_seg[sid].append(val)
    for s in range(n_segs):
        if by_seg.get(s):
            seg_lrr[s] = _cauchy_segment_location(by_seg[s])
    return seg_lrr, seg_w, bin_lrr


def _map_positions_to_intervals(
    chroms: list[str],
    positions: np.ndarray,
    intervals: list[tuple[str, int, int]],
) -> np.ndarray:
    """Map (chrom, pos0) queries to half-open [start, end) interval indices (-1 if unmatched)."""
    out = np.full(positions.size, -1, dtype=np.int32)
    if positions.size == 0 or not intervals:
        return out
    by_ch: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for idx, (ch, s0, e0) in enumerate(intervals):
        by_ch[ch].append((s0, e0, idx))
    ch_tables = {
        ch: (
            np.array([x[0] for x in rows], dtype=np.int64),
            np.array([x[1] for x in rows], dtype=np.int64),
            np.array([x[2] for x in rows], dtype=np.int32),
        )
        for ch, rows in by_ch.items()
    }
    q_by_ch: dict[str, list[int]] = defaultdict(list)
    for qi, ch in enumerate(chroms):
        q_by_ch[ch].append(qi)
    for ch, qis in q_by_ch.items():
        tbl = ch_tables.get(ch)
        if tbl is None:
            continue
        starts, ends, orig_idx = tbl
        qi_arr = np.asarray(qis, dtype=np.int64)
        qp = positions[qi_arr]
        loc = np.searchsorted(ends, qp, side="right")
        ok = loc < ends.size
        if ok.any():
            loc_ok = loc[ok]
            inside = qp[ok] >= starts[loc_ok]
            if inside.any():
                out[qi_arr[ok][inside]] = orig_idx[loc_ok[inside]]
    return out


def _scan_somatic_pysam(
    tumor_bam: str,
    normal_bam: str | None,
    ref_fasta: str,
    intervals: list[tuple[str, int, int, int]],
) -> dict[str, Any]:
    """Portable pure-Python/pysam fallback when compiled without htslib."""
    import pysam

    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}
    channel = {
        "eps_f1r2": [5e-4] * 12, "eps_f2r1": [5e-4] * 12, "kappa_sub": [800.0] * 12,
        "eps_n": [5e-4] * 12, "kappa_n": [800.0] * 12, "eps_ss": 0.002, "eps_dup": 1e-6,
        "tin_fraction": 0.0, "pi_som": 1.5e-6, "pi_som_indel": 1.5e-6, "has_umi": False, "duplex_detected": False,
        "bg_f1r2": 0.5, "bg_fwd": 0.5,
    }
    calls: list[tuple] = []
    het_seg: list[int] = []
    het_tdp: list[int] = []
    het_talt: list[int] = []
    het_ndp: list[int] = []
    het_nalt: list[int] = []
    depth_bins: list[tuple] = []
    total_bp = sum(e - s for _, s, e, _ in intervals)

    ref = pysam.FastaFile(ref_fasta)
    tf = open_alignment_pysam(tumor_bam, ref_fasta)
    nf = open_alignment_pysam(normal_bam, ref_fasta) if normal_bam else None
    tf_pileup_kw = {"multiple_iterators": False} if is_cram_file(tumor_bam) else {}
    nf_pileup_kw = {"multiple_iterators": False} if (normal_bam and is_cram_file(normal_bam)) else {}
    try:
        for chrom, s0, e0, sid in intervals:
            rseq = ref.fetch(chrom, s0, e0).upper()
            gc = rseq.count("G") + rseq.count("C")
            acgt = gc + rseq.count("A") + rseq.count("T")
            tr = sum(1 for r in tf.fetch(chrom, s0, e0) if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail) and r.mapping_quality >= 20)
            nr = sum(1 for r in nf.fetch(chrom, s0, e0) if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail) and r.mapping_quality >= 20) if nf else 0
            depth_bins.append((sid, chrom, s0, e0, tr, nr, gc, acgt))

            for col in tf.pileup(chrom, s0, e0, truncate=True, stepper="nofilter", max_depth=10000, **tf_pileup_kw):
                pos0 = col.reference_pos
                if pos0 < s0 or pos0 - s0 >= len(rseq):
                    continue
                rb_c = rseq[pos0 - s0]
                rb = base_map.get(rb_c, -1)
                if rb < 0:
                    continue
                cnts = [0, 0, 0, 0]
                obs = []
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip:
                        continue
                    r = pr.alignment
                    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                        continue
                    qseq = r.query_sequence
                    qpos = pr.query_position
                    if qseq is None or qpos is None or qpos < 0 or qpos >= len(qseq):
                        continue
                    qb_c = qseq[qpos].upper()
                    qb = base_map.get(qb_c, -1)
                    if qb < 0:
                        continue
                    cnts[qb] += 1
                    qqual = r.query_qualities
                    bq = qqual[qpos] if (qqual is not None and qpos < len(qqual)) else 0
                    f1r2 = (not r.is_reverse) if not r.is_paired else ((r.is_read1 and not r.is_reverse) or (r.is_read2 and r.is_reverse))
                    obs.append((qb, bq, r.mapping_quality, f1r2, r.is_reverse, min(qpos, len(qseq) - 1 - qpos)))
                best_a = max([a for a in range(4) if a != rb], key=lambda a: cnts[a])
                if cnts[best_a] < 2:
                    continue
                ndp = 0
                nalt = 0
                if nf:
                    for ncol in nf.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter", max_depth=10000, **nf_pileup_kw):
                        for pr in ncol.pileups:
                            if pr.is_del or pr.is_refskip:
                                continue
                            r = pr.alignment
                            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                                continue
                            qseq = r.query_sequence
                            qpos = pr.query_position
                            if qseq is None or qpos is None or qpos < 0 or qpos >= len(qseq):
                                continue
                            qb = base_map.get(qseq[qpos].upper(), -1)
                            if qb >= 0:
                                ndp += 1
                                if qb == best_a:
                                    nalt += 1
                lc: dict[str, Any] = {
                    "has_normal": nf is not None, "ref_idx": rb, "alt_idx": best_a,
                    "k_q": [0, 0, 0], "n_q": [0, 0, 0], "k_q3_f1r2": 0, "n_q3_f1r2": 0, "k_q3_f2r1": 0, "n_q3_f2r1": 0,
                    "t_ss_ref": 0, "t_ss_alt": 0, "t_other_alt": sum(cnts[a] for a in range(4) if a not in (rb, best_a)),
                    "t_alt_f1r2": 0, "t_alt_f2r1": 0, "t_ref_f1r2": 0, "t_ref_f2r1": 0,
                    "t_alt_fwd": 0, "t_alt_rev": 0, "t_ref_fwd": 0, "t_ref_rev": 0,
                    "end_ref": [0, 0, 0], "end_alt": [0, 0, 0], "clip_ref": [0, 0, 0], "clip_alt": [0, 0, 0],
                    "bq_ref": [0, 0, 0], "bq_alt": [0, 0, 0], "mq_ref": [0, 0, 0], "mq_alt": [0, 0, 0],
                    "nm_ref": [0, 0, 0], "nm_alt": [0, 0, 0], "n_dp": ndp, "n_alt": nalt,
                }
                for qb, bq, mq, f1r2, rev, ed in obs:
                    if qb not in (rb, best_a):
                        continue
                    is_a = qb == best_a
                    suf = "alt" if is_a else "ref"
                    eb = 0 if ed <= 3 else (1 if ed <= 11 else 2)
                    lc[f"end_{suf}"][eb] += 1
                    lc[f"clip_{suf}"][2] += 1
                    lc[f"bq_{suf}"][0 if bq < 15 else (1 if bq < 25 else 2)] += 1
                    lc[f"mq_{suf}"][0 if mq < 15 else (1 if mq < 35 else 2)] += 1
                    lc[f"nm_{suf}"][2] += 1
                    lc[f"t_ss_{suf}"] += 1
                    lc[f"t_{suf}_{'f1r2' if f1r2 else 'f2r1'}"] += 1
                    lc[f"t_{suf}_{'rev' if rev else 'fwd'}"] += 1
                    qe = min(bq, mq)
                    if qe < 10:
                        lc["n_q"][0] += 1; lc["k_q"][0] += int(is_a)
                    elif qe < 20:
                        lc["n_q"][1] += 1; lc["k_q"][1] += int(is_a)
                    elif qe < 30:
                        lc["n_q"][2] += 1; lc["k_q"][2] += int(is_a)
                    elif f1r2:
                        lc["n_q3_f1r2"] += 1; lc["k_q3_f1r2"] += int(is_a)
                    else:
                        lc["n_q3_f2r1"] += 1; lc["k_q3_f2r1"] += int(is_a)
                lbf, post, *_ = _core.score_somatic_locus(lc, channel)
                if post >= 0.5:
                    dp = lc["t_ss_ref"] + lc["t_ss_alt"]
                    alt_c = "ACGT"[best_a]
                    calls.append((chrom, pos0 + 1, rb_c, alt_c, "PASS", lc["t_ss_alt"] / max(dp, 1),
                                  dp, lc["t_ss_ref"], lc["t_ss_alt"], ndp, nalt, lbf, post,
                                  lc["t_alt_f1r2"], lc["t_alt_f2r1"], lc["t_alt_fwd"], lc["t_alt_rev"], 0, sid, False))
    finally:
        tf.close()
        if nf:
            nf.close()
        ref.close()
    return {
        "channel": channel, "calls": calls,
        "het_seg": np.array(het_seg, dtype=np.int32),
        "het_t_dp": np.array(het_tdp, dtype=np.int32),
        "het_t_alt": np.array(het_talt, dtype=np.int32),
        "het_n_dp": np.array(het_ndp, dtype=np.int32),
        "het_n_alt": np.array(het_nalt, dtype=np.int32),
        "depth_bins": depth_bins, "total_bp": total_bp, "converged": True, "n_iter": 1,
    }



def _load_phased_vcf(path: str) -> dict[tuple[str, int], tuple[int, int]]:
    """Load phased heterozygous SNP records (chrom, pos0) -> (phase_block_id, alt_hap 0|1)."""
    import gzip as _gz
    out: dict[tuple[str, int], tuple[int, int]] = {}
    opener = _gz.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            fmt = p[8].split(":")
            smp = p[9].split(":")
            if "GT" not in fmt or "PS" not in fmt:
                continue
            gt_i, ps_i = fmt.index("GT"), fmt.index("PS")
            if gt_i >= len(smp) or ps_i >= len(smp):
                continue
            gt, ps_s = smp[gt_i], smp[ps_i]
            if "|" not in gt or ps_s in (".", ""):
                continue
            alleles = gt.split("|")
            if len(alleles) != 2 or alleles[0] == alleles[1]:
                continue
            if alleles[0] not in ("0", "1") or alleles[1] not in ("0", "1"):
                continue
            try:
                ps_id = int(ps_s)
            except ValueError:
                continue
            if ps_id <= 0:
                continue
            alt_hap = 0 if alleles[0] == "1" else 1
            out[(p[0], int(p[1]) - 1)] = (ps_id, alt_hap)
    return out


def call_somatic(
    tumor_bam: str,
    ref_fasta: str,
    out_dir: str,
    *,
    normal_bam: str | None = None,
    region: str | None = None,
    regions_bed: str | None = None,
    phased_vcf: str | None = None,
    germline_vcf: str | None = None,
    pon_vcf: str | None = None,
    threads: int = 4,
    device: str = "cpu",
    verbose: bool = False,
) -> dict[str, Any]:
    """Run unified joint somatic SNV/indel and CNV/ploidy calling."""
    del device  # CPU C++20/OpenMP execution path
    if not bool(getattr(_core, "HAVE_HTSLIB", False)):
        raise RuntimeError(
            "SOLVUS was compiled without htslib (SOLVUS_HAVE_HTSLIB=0); full somatic calling requires "
            "the htslib C++20 engine. Install libhts-dev / htslib and reinstall solvus from source."
        )
    out_p = Path(out_dir)
    # 1. Refuse existing symlink targets BEFORE opening inputs or creating outputs
    check_safe_out_dir(out_p, ("somatic.vcf.gz", "somatic.vcf.gz.tbi", "somatic.vcf", "segments.tsv", "summary.json"))

    # 2. Validate BAM/FASTA inputs cleanly before touching out_dir
    contigs = validate_bam_and_fasta(tumor_bam, ref_fasta, normal_bam)
    contig_lens = dict(contigs)

    # 3. Resolve target intervals & segment assignment
    raw_ivs: list[tuple[str, int, int]]
    if regions_bed is not None:
        raw_ivs = _parse_bed(regions_bed, contig_lens)
    elif region is not None:
        raw_ivs = _parse_region(region, contig_lens)
    else:
        raw_ivs = [(c, 0, l) for c, l in contigs]

    seg_meta: list[tuple[str, int, int]] = []
    tagged_ivs: list[tuple[str, int, int, int]] = []
    is_full_contig_bed = (
        regions_bed is not None
        and len(raw_ivs) > 0
        and all(s0 == 0 and e0 >= contig_lens.get(ch, 0) for ch, s0, e0 in raw_ivs)
    )
    use_user_segs = (regions_bed is not None) and (not is_full_contig_bed)
    if use_user_segs:
        for ch, s0, e0 in raw_ivs:
            sid = len(seg_meta)
            seg_meta.append((ch, s0, e0))
            tagged_ivs.append((ch, s0, e0, sid))
    else:
        # Subdivide multi-Mb contiguous regions into 1 Mb segments for CNV inference
        seg_bp = 1_000_000
        for ch, s0, e0 in raw_ivs:
            if e0 - s0 > 2 * seg_bp:
                for p in range(s0, e0, seg_bp):
                    pe = min(e0, p + seg_bp)
                    sid = len(seg_meta)
                    seg_meta.append((ch, p, pe))
                    tagged_ivs.append((ch, p, pe, sid))
            else:
                sid = len(seg_meta)
                seg_meta.append((ch, s0, e0))
                tagged_ivs.append((ch, s0, e0, sid))

    use_htslib = bool(getattr(_core, "HAVE_HTSLIB", False))
    to_cpp_priors = (normal_bam is None) and use_htslib
    if to_cpp_priors:
        if germline_vcf is not None and not os.path.isfile(germline_vcf):
            raise InputMissingError(f"Missing VCF: {germline_vcf}")
        if pon_vcf is not None and not os.path.isfile(pon_vcf):
            raise InputMissingError(f"Missing VCF: {pon_vcf}")
        germ_set = None
        pon_set = None
    else:
        germ_set = _load_vcf_variant_set(germline_vcf) if germline_vcf is not None else None
        pon_set = _load_vcf_variant_set(pon_vcf) if pon_vcf is not None else None
    phased_map: dict[tuple[str, int], tuple[int, int]] | None = None
    if phased_vcf is not None:
        if not os.path.isfile(phased_vcf):
            raise InputMissingError(f"Missing phased_vcf: {phased_vcf}")
        phased_map = _load_phased_vcf(phased_vcf)

    # 4. Run C++20 htslib scanner (or pysam fallback)
    fallback_warnings: list[str] = []
    snv_model: dict[str, Any] | None = None
    if normal_bam is None:
        import warnings as _warn
        res_used = []
        if germline_vcf is not None:
            res_used.append("--germline-vcf")
        if pon_vcf is not None:
            res_used.append("--pon-vcf")
        res_note = f"with {', '.join(res_used)}" if res_used else "without --germline-vcf or --pon-vcf"
        to_msg = (
            f"Running SOLVUS in tumor-only mode without a matched normal BAM ({res_note}); "
            "a matched normal BAM is strongly recommended for accurate germline and shared-artifact separation."
        )
        _warn.warn(to_msg, UserWarning, stacklevel=2)
        print(f"[solvus] warning: {to_msg}", file=sys.stderr)
        fallback_warnings.append(to_msg)
    if use_htslib:
        try:
            if normal_bam is None:
                scan = _core.scan_somatic_htslib(
                    tumor_bam, "", ref_fasta, tagged_ivs, max(1, int(threads)),
                    germline_vcf or "", pon_vcf or "",
                )
            else:
                snv_model = _core.call_pair(tumor_bam, normal_bam, ref_fasta, tagged_ivs, max(1, int(threads)))
                if snv_model["barcoded"]:  # barcoded molecules keep the scanner's own consensus model
                    snv_model = None
                scan = _core.scan_somatic_htslib(
                    tumor_bam, normal_bam, ref_fasta, tagged_ivs, max(1, int(threads)),
                    known_somatic=[] if snv_model is None else snv_model["somatic_by_fraction"],
                    known_tumor_in_normal=0.0 if snv_model is None else snv_model["tumor_in_normal"],
                )
        except RuntimeError as exc:
            from ._io import CorruptInputError as _CIE
            raise _CIE(str(exc)) from exc
    else:
        raise RuntimeError(
            "SOLVUS was compiled without htslib (SOLVUS_HAVE_HTSLIB=0); full somatic calling requires "
            "the htslib C++20 engine. Install libhts-dev / htslib and reinstall solvus from source."
        )

    ch_info = scan["channel"]
    raw_calls = scan["calls"]
    if snv_model is not None:
        # Small variants come from the models learned from this pair, deletions too long for a read to span from the scanner.
        contig_order = {c: i for i, (c, _) in enumerate(contigs)}
        lost, chance = snv_model["normal_lost_a_copy"], float(snv_model["somatic_where_lost"])

        raw_calls = _merge_paired_calls(raw_calls, snv_model["calls"], lost, chance, contig_order)
    records: list[dict[str, Any]] = []
    for tup in raw_calls:
        (chrom, pos1, ref_a, alt_a, flt, vaf, dp, t_ref, t_alt, ndp, nad,
         lbf, post, f1r2, f2r1, fwd, rev, dup_k, sid, is_indel) = tup
        key = (chrom, int(pos1), ref_a, alt_a)
        if flt == "PASS" and germ_set is not None and key in germ_set:
            flt = "GERMLINE"
        if flt == "PASS" and pon_set is not None and key in pon_set:
            flt = "ARTIFACT_SHARED"
        records.append({
            "chrom": chrom, "pos1": int(pos1), "ref": ref_a, "alt": alt_a,
            "filter": flt, "vaf": float(vaf), "dp": int(dp), "t_ref": int(t_ref), "t_alt": int(t_alt),
            "ndp": int(ndp), "nad": int(nad), "log_bf": float(lbf), "post": float(post),
            "ccf": 0.0, "mult": 1, "f1r2": int(f1r2), "f2r1": int(f2r1),
            "fwd": int(fwd), "rev": int(rev), "duplex": int(dup_k),
            "seg_id": int(sid), "is_indel": bool(is_indel),
        })

    # Call tuples have been converted into records. Avoid keeping a second
    # chromosome-scale copy through the microhaplotype and ploidy fits.
    del raw_calls
    scan.pop("calls")
    if snv_model is not None:
        snv_model.pop("calls")

    # 5. Couple GC-corrected LRR + germline het SNPs + PASS somatic SNVs into infer_cnv_ploidy
    n_segs = len(seg_meta)
    het_seg = np.asarray(scan["het_seg"], dtype=np.int32)
    het_pos = np.asarray(scan.get("het_pos", np.zeros(het_seg.size, dtype=np.int64)), dtype=np.int64)
    het_tdp = np.asarray(scan["het_t_dp"], dtype=np.int32)
    het_talt = np.asarray(scan["het_t_alt"], dtype=np.int32)
    het_ndp = np.asarray(scan["het_n_dp"], dtype=np.int32)
    # Filter outlier-depth paralogous sites relative to median normal depth
    if het_ndp.size >= 50:
        med_ndp = float(np.median(het_ndp))
        ok_h = (het_ndp >= max(15.0, 0.4 * med_ndp)) & (het_ndp <= 2.2 * med_ndp)
        het_seg = het_seg[ok_h]
        het_pos = het_pos[ok_h]
        het_tdp = het_tdp[ok_h]
        het_talt = het_talt[ok_h]
        het_ndp = het_ndp[ok_h]

    # When regions_bed is not supplied, replace fixed 1 Mb tiling with adaptive joint LRR+BAF PELT segmentation
    depth_bins = list(scan["depth_bins"])
    use_adaptive_seg = (
        (not use_user_segs)
        and normal_bam is not None
        and len(depth_bins) >= 4
        and int(scan["total_bp"]) >= 1_000_000
    )
    if use_adaptive_seg:
        contig_rank = {c: i for i, (c, _) in enumerate(contigs)}
        depth_bins.sort(key=lambda b: (contig_rank.get(b[1], len(contig_rank)), int(b[2]), int(b[3])))
        nb = len(depth_bins)
        b_ch = [str(b[1]) for b in depth_bins]
        b_st = np.array([b[2] for b in depth_bins], dtype=np.int64)
        b_en = np.array([b[3] for b in depth_bins], dtype=np.int64)
        b_nr = np.array([b[5] for b in depth_bins], dtype=np.float64)
        b_ac = np.array([b[7] for b in depth_bins], dtype=np.float64)
        b_sp = np.maximum(b_en - b_st, 1.0)
        b_ok_a = (b_ac / b_sp) >= 0.85
        b_rate = b_nr / np.maximum(b_ac, 1.0)
        mapp_bin = b_ok_a.copy()
        if int(b_ok_a.sum()) >= 3:
            med_br = float(np.median(b_rate[b_ok_a]))
            if med_br > 0.0:
                mapp_bin &= (b_rate >= 0.50 * med_br) & (b_rate <= 1.80 * med_br)
        bin_lrr = _compute_bin_lrr(depth_bins, mapp_bin if int(mapp_bin.sum()) >= 3 else None)
        bin_ivs = [(b_ch[i], int(b_st[i]), int(b_en[i])) for i in range(nb)]
        het_ch_list = [seg_meta[int(s)][0] for s in het_seg.tolist()]
        snp_bin = _map_positions_to_intervals(het_ch_list, het_pos, bin_ivs)
        sb_for_seg = snp_bin
        if int((snp_bin >= 0).sum()) >= 50:
            bcnt = np.bincount(snp_bin[snp_bin >= 0], minlength=nb).astype(np.float64)
            bdens = bcnt / (np.maximum(b_ac, 1.0) / 1e6)
            pos_bd = bdens[mapp_bin & (bcnt >= 5.0)]
            if pos_bd.size >= 5:
                med_bd = float(np.median(pos_bd))
                good_b_baf = mapp_bin & (bdens <= 2.0 * med_bd)
                sb_for_seg = np.where((snp_bin >= 0) & good_b_baf[np.maximum(snp_bin, 0)], snp_bin, -1)
        adapt_segs = segment_bins_joint(
            b_ch, b_st, bin_lrr, sb_for_seg, het_tdp, het_talt,
            end=b_en, valid_mask=mapp_bin, min_seg=2, pen_mult=4.0,
        )
        # Merge adaptive mappable segments with contiguous unmappable/gap runs so the full region stays covered
        used_bin = np.zeros(nb, dtype=bool)
        seg_entries: list[tuple[int, int, str, int, int, np.ndarray, bool]] = []
        for ch_s, s0_s, e0_s, bidx in adapt_segs:
            used_bin[bidx] = True
            seg_entries.append((contig_rank.get(ch_s, len(contig_rank)), s0_s, ch_s, s0_s, e0_s, bidx, True))
        bi_u = 0
        while bi_u < nb:
            if used_bin[bi_u]:
                bi_u += 1
                continue
            bj_u = bi_u + 1
            while bj_u < nb and (not used_bin[bj_u]) and b_ch[bj_u] == b_ch[bi_u] and int(b_st[bj_u]) == int(b_en[bj_u - 1]):
                bj_u += 1
            bidx_u = np.arange(bi_u, bj_u, dtype=np.int64)
            ch_u = b_ch[bi_u]
            s0_u, e0_u = int(b_st[bi_u]), int(b_en[bj_u - 1])
            seg_entries.append((contig_rank.get(ch_u, len(contig_rank)), s0_u, ch_u, s0_u, e0_u, bidx_u, False))
            bi_u = bj_u
        seg_entries.sort(key=lambda x: (x[0], x[1]))
        if seg_entries:
            seg_meta = [(e[2], e[3], e[4]) for e in seg_entries]
            n_segs = len(seg_meta)
            bin_to_seg = np.full(nb, -1, dtype=np.int32)
            seg_n_bins = np.zeros(n_segs, dtype=np.int32)
            seg_lrr = np.zeros(n_segs, dtype=np.float64)
            seg_w = np.zeros(n_segs, dtype=np.float64)
            seg_valid_run = np.zeros(n_segs, dtype=bool)
            for new_sid, ent in enumerate(seg_entries):
                bidx = ent[5]
                bin_to_seg[bidx] = new_sid
                seg_n_bins[new_sid] = int(bidx.size)
                seg_valid_run[new_sid] = ent[6]
                lv = bin_lrr[bidx]
                lv = lv[np.isfinite(lv)]
                if lv.size > 0:
                    seg_lrr[new_sid] = _cauchy_segment_location(lv)
                seg_w[new_sid] = float(ent[4] - ent[3])
            depth_bins = [
                (int(bin_to_seg[i]), b[1], b[2], b[3], b[4], b[5], b[6], b[7])
                for i, b in enumerate(depth_bins)
            ]
            new_hseg = np.where(snp_bin >= 0, bin_to_seg[np.maximum(snp_bin, 0)], -1)
            ok_hs = new_hseg >= 0
            het_seg = new_hseg[ok_hs].astype(np.int32, copy=False)
            het_pos = het_pos[ok_hs]
            het_tdp = het_tdp[ok_hs]
            het_talt = het_talt[ok_hs]
            het_ndp = het_ndp[ok_hs]
            if records:
                rec_ch = [r["chrom"] for r in records]
                rec_pos0 = np.array([max(0, r["pos1"] - 1) for r in records], dtype=np.int64)
                rec_new_sid = _map_positions_to_intervals(rec_ch, rec_pos0, seg_meta)
                for ri, r in enumerate(records):
                    ns = int(rec_new_sid[ri])
                    r["seg_id"] = ns if ns >= 0 else 0
            # Exclude isolated 1-bin shards sandwiched between assembly gaps from driving purity/ploidy
            mappable_seg = seg_valid_run.copy()
            if int((seg_valid_run & (seg_n_bins >= 2)).sum()) >= 2:
                mappable_seg &= (seg_n_bins >= 2)
        else:
            use_adaptive_seg = False

    # Self-calibrated normal-mappability mask (excludes reference N-gaps, low-mappability arrays, and paralogous segdups)
    seg_acgt = np.zeros(n_segs, dtype=np.float64)
    seg_span = np.array([max(1.0, float(e0 - s0)) for _, s0, e0 in seg_meta], dtype=np.float64)
    seg_nreads = np.zeros(n_segs, dtype=np.float64)
    for sid_b, _ch, _s0, _e0, _tr, nr_b, _gc, ac_b in depth_bins:
        if 0 <= int(sid_b) < n_segs:
            seg_acgt[int(sid_b)] += float(ac_b)
            seg_nreads[int(sid_b)] += float(nr_b)
    if not use_adaptive_seg:
        acgt_frac = seg_acgt / seg_span
        mappable_seg = acgt_frac >= 0.95
        if normal_bam is not None and int(mappable_seg.sum()) >= 3:
            n_rate = seg_nreads / np.maximum(seg_acgt, 1.0)
            med_nr = float(np.median(n_rate[mappable_seg]))
            if med_nr > 0.0:
                mappable_seg &= (n_rate >= 0.50 * med_nr) & (n_rate <= 1.80 * med_nr)
    good_baf = mappable_seg.copy()
    if het_seg.size >= 100 and n_segs >= 5:
        seg_scnt = np.bincount(het_seg, minlength=n_segs).astype(np.float64)
        dens = seg_scnt / (np.maximum(seg_acgt, 1.0) / 1e6)
        long_mapp = mappable_seg & (seg_scnt >= 30) & (seg_span >= 500_000.0)
        pos_dens = dens[long_mapp] if int(long_mapp.sum()) >= 3 else dens[(seg_scnt >= 30) & mappable_seg]
        if pos_dens.size >= 3:
            med_d = float(np.median(pos_dens))
            good_baf = mappable_seg & (seg_scnt >= 30) & (dens >= 0.35 * med_d) & (dens <= 1.80 * med_d)
        else:
            good_baf = mappable_seg & (seg_scnt >= 30)
        keep_h = good_baf[het_seg]
        het_seg = het_seg[keep_h]
        het_pos = het_pos[keep_h]
        het_tdp = het_tdp[keep_h]
        het_talt = het_talt[keep_h]
    if not use_adaptive_seg:
        b_sids_raw = np.array([b[0] for b in depth_bins], dtype=np.int32) if depth_bins else np.zeros(0, dtype=np.int32)
        mapp_bin_arg = mappable_seg[np.clip(b_sids_raw, 0, max(n_segs - 1, 0))] if (depth_bins and int(mappable_seg.sum()) >= 3) else None
        seg_lrr, seg_w, bin_lrr = _gc_correct_lrr(depth_bins, n_segs, mapp_bin_arg)
    b_sids_cur = np.array([b[0] for b in depth_bins], dtype=np.int32) if depth_bins else np.zeros(0, dtype=np.int32)
    seg_lrr_se = _segment_lrr_se(bin_lrr, b_sids_cur, n_segs, mappable_seg) if depth_bins else np.zeros(n_segs, dtype=np.float64)
    # Re-normalize mean depth ratio to 1.0 over diploid-normal-verified segments (good_baf)
    # so zero-het normal-hemizygous segments do not shift the LRR baseline.
    if int(good_baf.sum()) >= 3:
        w_gb = np.where(good_baf, np.maximum(seg_w, 0.0), 0.0)
        w_gb_sum = float(np.sum(w_gb))
        if w_gb_sum > 0.0:
            mean_r_gb = float(np.sum(w_gb * np.power(2.0, np.clip(seg_lrr, -3.0, 3.0))) / w_gb_sum)
            if mean_r_gb > 1.0e-4:
                seg_lrr = seg_lrr - math.log2(mean_r_gb)
    if int(mappable_seg.sum()) >= 3 or use_adaptive_seg:
        # Zero out LRR weight on unmappable/gap segments so only uniquely mappable sequence drives purity/ploidy
        seg_lrr = np.where(mappable_seg, seg_lrr, 0.0)
        seg_w = np.where(mappable_seg, seg_w, 0.0)

    pass_snv_indices = [i for i, r in enumerate(records) if r["filter"] == "PASS" and not r["is_indel"]]
    n_snvs_pass = len(pass_snv_indices)
    n_indels_pass = sum(1 for r in records if r["filter"] == "PASS" and r["is_indel"])

    purity = 0.0
    dna_frac = 0.0
    ploidy = 2.0
    is_wgd = False
    wgd_post = 0.0
    n_clones = 1
    clone_ccfs = [0.0]
    clone_weights = [1.0]
    n_maj = np.ones(n_segs, dtype=np.int32)
    n_min = np.ones(n_segs, dtype=np.int32)
    tot_cn = np.full(n_segs, 2, dtype=np.int32)
    seg_ccf = np.zeros(n_segs, dtype=np.float64)
    warnings: list[str] = list(fallback_warnings)
    # The paired models count a base without a quality as Q30, in either library, for SNVs and indels alike. The scanner's own
    # model, for barcoded pairs and a tumor alone, takes it for no evidence in the tumor but still sees it in the normal.
    for _side_lbl in ("tumor", "normal"):
        if not ch_info.get(f"{_side_lbl}_no_qual", False):
            continue
        if snv_model is not None:
            _nq_effect = "SNVs and indels are called with every such base counted as Q30, so sequencing errors are told less well."
        elif _side_lbl == "tumor":
            _nq_effect = "bases are scored at BQ 0 and somatic calls will be suppressed."
        else:
            _nq_effect = "their alleles still count against somatic calls, whatever their quality was."
        no_qual_msg = f"All sampled {_side_lbl} reads lack base qualities (QUAL='*'); {_nq_effect}"
        warnings.append(no_qual_msg)
        print(f"[solvus] warning: {no_qual_msg}", file=sys.stderr)
    for _side_lbl, _flag_k, _rate_k in (("tumor", "tumor_unmarked_dups", "tumor_est_dup_rate"), ("normal", "normal_unmarked_dups", "normal_est_dup_rate")):
        if ch_info.get(_flag_k, False):
            _dr = float(ch_info.get(_rate_k, 0.0))
            _dm = f"No 0x400 duplicate-flagged reads were observed in {_side_lbl}, yet {_dr*100:.1f}% of sampled proper-pair R1 reads share identical (pos, mpos, isize, strand). Run samtools markdup on shotgun WGS/WES BAMs (ignore for targeted amplicon panels)."
            warnings.append(_dm)
            print(f"[solvus] warning: {_dm}", file=sys.stderr)
    cnv_converged = True
    cnv_cap_hit = False

    has_enough_segs = int(mappable_seg.sum()) >= 3 or (not use_adaptive_seg and n_segs >= 3)
    run_cnv = (normal_bam is not None) and has_enough_segs and (int(het_seg.size) >= 50) and (int(scan["total_bp"]) >= 1_000_000)
    low_het_snps = (normal_bam is not None) and has_enough_segs and (int(scan["total_bp"]) >= 1_000_000) and (int(het_seg.size) < 50)
    if (not run_cnv) and (normal_bam is not None) and (not has_enough_segs):
        warnings.append("CNV/ploidy skipped: fewer than 3 mappable segments.")
    elif low_het_snps:
        _lh_msg = f"CNV/ploidy skipped: only {int(het_seg.size)} informative heterozygous germline SNPs (minimum 50 required; expected on inbred strains or ultra-low-depth/narrow targets)."
        warnings.append(_lh_msg)
        print(f"[solvus] warning: {_lh_msg}", file=sys.stderr)
    _pass_snv_recs = [r for r in records if r["filter"] == "PASS" and not r["is_indel"]]
    _n_pass_snv = len(_pass_snv_recs)
    _n_pass_chrs = len({r["chrom"] for r in _pass_snv_recs})
    _n_hom_snv = sum(1 for r in _pass_snv_recs if r["vaf"] >= 0.85)
    possible_swap = (
        (normal_bam is not None)
        and (_n_pass_chrs >= 2)
        and (_n_pass_snv >= 100)
        and ((_n_hom_snv / max(_n_pass_snv, 1)) >= 0.40)
    )
    if possible_swap:
        _sw_msg = f"Possible sample swap, unrelated matched normal, or pure 100% tumor with extensive genome-wide LOH: {_n_hom_snv}/{_n_pass_snv} ({100.0*_n_hom_snv/_n_pass_snv:.1f}%) PASS somatic SNVs across {_n_pass_chrs} chromosomes have VAF >= 0.85."
        warnings.append(_sw_msg)
        print(f"[solvus] warning: {_sw_msg}", file=sys.stderr)
    if run_cnv:
        if len({ch for ch, _, _ in seg_meta}) < 2:
            warnings.append("CNV/ploidy inferred on a single chromosome; multi-chromosome input is recommended for a genome-wide ploidy baseline.")
        # Restrict SNV multiplicity evidence to high-confidence (post >= 0.85), VAF-unbiased,
        # diploid-normal-verified segments (good_baf) with zero normal alt support and nominal depth;
        # require t_alt >= 3 when sufficient so the partially censored t_alt == 2 boundary does not bias truncation.
        med_tdp = float(np.median(het_tdp)) if het_tdp.size >= 20 else 0.0
        gb_snv_idx = [i for i in pass_snv_indices if 0 <= records[i]["seg_id"] < n_segs and good_baf[records[i]["seg_id"]]]
        clean_snv_all = [
            i for i in gb_snv_idx
            if records[i]["post"] >= 0.85
            and records[i]["nad"] == 0
            and (med_tdp <= 0.0 or max(10.0, 0.4 * med_tdp) <= records[i]["dp"] <= 2.5 * med_tdp)
        ]
        clean_snv_k3 = [i for i in clean_snv_all if records[i]["t_alt"] >= 3]
        if len(clean_snv_k3) >= 20:
            fit_snv_indices = clean_snv_k3
        elif len(clean_snv_all) >= 20:
            fit_snv_indices = clean_snv_all
        else:
            fit_snv_indices = gb_snv_idx
        snv_seg_a = np.array([records[i]["seg_id"] for i in fit_snv_indices], dtype=np.int32)
        snv_dp_a = np.array([records[i]["dp"] for i in fit_snv_indices], dtype=np.int32)
        snv_alt_a = np.array([records[i]["t_alt"] for i in fit_snv_indices], dtype=np.int32)
        snp_ps_a = None
        snp_ph_a = None
        if phased_map:
            ps_arr = np.zeros(het_seg.size, dtype=np.int64)
            ph_arr = np.zeros(het_seg.size, dtype=np.int8)
            matched_ph = 0
            for i_h in range(het_seg.size):
                ch_h = seg_meta[int(het_seg[i_h])][0]
                hit = phased_map.get((ch_h, int(het_pos[i_h])))
                if hit is not None:
                    ps_arr[i_h] = hit[0]
                    ph_arr[i_h] = hit[1]
                    matched_ph += 1
            if matched_ph >= 10:
                snp_ps_a = ps_arr
                snp_ph_a = ph_arr
        baf_seg, baf_tdp, baf_talt = het_seg, het_tdp, het_talt
        if (
            phased_map is None
            and normal_bam is not None
            and getattr(_core, "HAVE_HTSLIB", False)
            and hasattr(_core, "collapse_microhaplotypes_htslib")
            and het_seg.size >= 2
        ):
            seg_chroms = [ch for ch, _, _ in seg_meta]
            baf_seg, baf_tdp, baf_talt = _core.collapse_microhaplotypes_htslib(
                tumor_bam, normal_bam, ref_fasta, seg_chroms,
                het_seg, het_pos, het_tdp, het_talt, max(1, int(threads)),
            )
        fit_seg_w = np.where(good_baf, seg_w, 0.0) if int(good_baf.sum()) >= 3 else seg_w
        cnv = _infer_cnv_ploidy_impl(
            seg_lrr, fit_seg_w, baf_seg, baf_tdp, baf_talt,
            snp_ps=snp_ps_a, snp_phase=snp_ph_a,
            snv_seg=snv_seg_a, snv_dp_t=snv_dp_a, snv_alt_t=snv_alt_a,
            seg_lrr_se=seg_lrr_se,
            threads=max(1, int(threads)),
        )
        purity = float(cnv["purity"])
        dna_frac = float(cnv["dna_fraction"])
        ploidy = float(cnv["ploidy"])
        is_wgd = bool(cnv["is_wgd"])
        wgd_post = float(cnv["wgd_posterior"])
        n_clones = int(cnv["n_clones"])
        clone_ccfs = [float(x) for x in cnv["clone_ccfs"]]
        clone_weights = [float(x) for x in cnv["clone_weights"]]
        n_maj = np.asarray(cnv["n_major"], dtype=np.int32)
        n_min = np.asarray(cnv["n_minor"], dtype=np.int32)
        tot_cn = np.asarray(cnv["total_cn"], dtype=np.int32)
        seg_ccf = np.asarray(cnv["seg_ccf"], dtype=np.float64)
        cnv_converged = bool(cnv.get("diagnostics", {}).get("converged", True))
        cnv_cap_hit = bool(cnv.get("diagnostics", {}).get("cap_hit", False))
        fitted_set: set[int] = set()
        for idx_k, rec_i in enumerate(fit_snv_indices):
            if idx_k < len(cnv["snv_ccf"]):
                ccf_v = float(cnv["snv_ccf"][idx_k])
                records[rec_i]["ccf"] = ccf_v
                records[rec_i]["mult"] = int(cnv["snv_mult"][idx_k])
                if ccf_v > 0.0:
                    fitted_set.add(rec_i)
        if purity > 0.0:
            # Estimate CCF for PASS indels and any PASS SNV excluded from the ploidy-fit subset
            for ri, r in enumerate(records):
                if r["filter"] == "PASS" and (r["is_indel"] or ri not in fitted_set):
                    sid = r["seg_id"]
                    denom = purity * float(tot_cn[sid]) + 2.0 * (1.0 - purity)
                    ccf_raw = r["vaf"] * denom / max(purity, 1e-4)
                    mult = max(1, min(int(n_maj[sid]), int(round(ccf_raw)))) if not r["is_indel"] else 1
                    r["mult"] = mult
                    r["ccf"] = min(1.0, max(0.0, ccf_raw / float(mult)))

    # 6. Write outputs atomically
    out_p.mkdir(parents=True, exist_ok=True)
    vcf_text = build_vcf_v43(contigs, records)
    write_vcf_gz_atomic(out_p, vcf_text)

    # segments.tsv
    seg_lines = ["chrom\tstart\tend\tlog2_ratio\tbaf\tn_snps\tn_major\tn_minor\ttotal_cn\tccf\tis_loh"]
    for sid, (ch, s0, e0) in enumerate(seg_meta):
        mk = het_seg == sid
        ns = int(mk.sum())
        if ns > 0:
            v = het_talt[mk].astype(np.float64) / np.maximum(het_tdp[mk].astype(np.float64), 1.0)
            baf_s = float(np.median(np.maximum(v, 1.0 - v)))
        else:
            baf_s = 0.5
        is_loh = bool(n_min[sid] == 0 and n_maj[sid] >= 1)
        seg_lines.append(
            f"{ch}\t{s0}\t{e0}\t{seg_lrr[sid]:.5f}\t{baf_s:.5f}\t{ns}\t"
            f"{int(n_maj[sid])}\t{int(n_min[sid])}\t{int(tot_cn[sid])}\t{seg_ccf[sid]:.4f}\t{str(is_loh).lower()}"
        )
    atomic_write_bytes(out_p / "segments.tsv", ("\n".join(seg_lines) + "\n").encode("utf-8"))

    # summary.json (strict RFC 8259)
    channel_summary = {
        "mean_eps_f1r2": round(float(np.mean(ch_info.get("eps_f1r2", [5e-4]))), 6),
        "mean_eps_f2r1": round(float(np.mean(ch_info.get("eps_f2r1", [5e-4]))), 6),
        "mean_kappa_sub": round(float(np.mean(ch_info.get("kappa_sub", [800.0]))), 2),
        "eps_ss": round(float(ch_info.get("eps_ss", 0.002)), 6),
        "eps_dup": float(f"{float(ch_info.get('eps_dup', 1e-6)):.3e}"),
        "bg_f1r2": round(float(ch_info.get("bg_f1r2", 0.5)), 4),
        "bg_fwd": round(float(ch_info.get("bg_fwd", 0.5)), 4),
        "pi_som": float(f"{float(ch_info.get('pi_som', 1.5e-6)):.3e}"),
        "pi_som_indel": float(f"{float(ch_info.get('pi_som_indel', 1.5e-6)):.3e}"),
        "pi_art_orient": float(f"{float(ch_info.get('pi_art_orient', 1e-7)):.3e}"),
        "pi_art_strand": float(f"{float(ch_info.get('pi_art_strand', 1e-7)):.3e}"),
        "pi_art_end": float(f"{float(ch_info.get('pi_art_end', 1e-7)):.3e}"),
        "pi_art_shared": float(f"{float(ch_info.get('pi_art_shared', 5e-7)):.3e}"),
        "pi_art_shared_indel": float(f"{float(ch_info.get('pi_art_shared_indel', 5e-7)):.3e}"),
        "rep_snv_kappa": [round(float(x), 2) for x in ch_info.get("rep_snv_kappa", [800.0, 800.0, 60.0, 15.0])],
        "kappa_ins": [round(float(x), 2) for x in ch_info.get("kappa_ins", [600.0, 140.0, 18.0, 5.0])],
        "kappa_del": [round(float(x), 2) for x in ch_info.get("kappa_del", [550.0, 120.0, 16.0, 4.5])],
        "eps_ins": [round(float(x), 8) for x in ch_info.get("eps_ins", [1e-4, 6e-4, 6e-3, 3.5e-2])],
        "eps_del": [round(float(x), 8) for x in ch_info.get("eps_del", [1.2e-4, 8e-4, 8e-3, 4.5e-2])],
        "eps_ins_long": [round(float(x), 8) for x in ch_info.get("eps_ins_long", [1e-4, 6e-4, 6e-3, 3.5e-2])],
        "eps_del_long": [round(float(x), 8) for x in ch_info.get("eps_del_long", [1.2e-4, 8e-4, 8e-3, 4.5e-2])],
        "isize_median": round(float(ch_info.get("isize_median", 0.0)), 2),
        "isize_sigma": round(float(ch_info.get("isize_sigma", 0.0)), 2),
        "vaf_alpha": round(float(ch_info.get("vaf_alpha", 0.7)), 4),
        "vaf_beta": round(float(ch_info.get("vaf_beta", 1.4)), 4),
        "end_err_mult": [round(float(x), 3) for x in ch_info.get("end_err_mult", [1.0, 1.0, 1.0])],
        "bq_err_mult": [round(float(x), 3) for x in ch_info.get("bq_err_mult", [1.0, 1.0, 1.0])],
        "eps_q20": float(f"{float(ch_info.get('eps_q20', 0.004)):.3e}"),
        "callable_bp": int(scan.get("callable_bp", 0)),
    }
    from . import __version__
    summary: dict[str, Any] = {
        "version": __version__,
        "purity": round(purity, 5),
        "dna_fraction": round(dna_frac, 5),
        "ploidy": round(ploidy, 5),
        "is_wgd": bool(is_wgd),
        "wgd_posterior": round(wgd_post, 5),
        "tin_fraction": round(float(ch_info.get("tin_fraction", 0.0)), 6),
        "n_clones": int(n_clones),
        "clone_ccfs": [round(float(x), 4) for x in clone_ccfs],
        "clone_weights": [round(float(x), 4) for x in clone_weights],
        "duplex_detected": bool(ch_info.get("duplex_detected", False)),
        "phased_input": bool(phased_vcf is not None),
        "tumor_only": bool(normal_bam is None),
        "n_snvs_pass": int(n_snvs_pass),
        "n_indels_pass": int(n_indels_pass),
        "channel_summary": channel_summary,
        "snv_model": None if snv_model is None else {
            "callable_bp": int(snv_model["callable_bp"]),
            "somatic_events": round(float(snv_model["somatic_events"]), 2),
            "somatic_population_probability": round(float(snv_model["somatic_population_probability"]), 6),
            "log_evidence_somatic_population": round(float(snv_model["log_evidence_somatic_population"]), 3),
            "private_events_normal": round(float(snv_model["private_events_normal"]), 2),
            "tumor_in_normal": round(float(snv_model["tumor_in_normal"]), 6),
            "tumor_in_normal_log_odds": round(float(snv_model["tumor_in_normal_log_odds"]), 2),
            "artifact_sites": dict(zip(("both", "tumor_only", "normal_only"), (round(float(x), 1) for x in snv_model["artifact_sites"]))),
            "error_sites": round(float(snv_model["error_sites"]), 1),
            "error_sites_expected": round(float(snv_model["error_sites_expected"]), 1),
            "same_end_pairs": [int(x) for x in snv_model["same_end_pairs"]],
            "same_end_copies": [round(float(x), 4) for x in snv_model["same_end_copies"]],
            "shifted_end_pairs": [int(x) for x in snv_model["shifted_end_pairs"]],
            "shifted_end_copies": [round(float(x), 4) for x in snv_model["shifted_end_copies"]],
            "strand_unevenness": [round(float(x), 4) for x in snv_model["strand_unevenness"]],
            "normal_lost_a_copy": [[str(c), int(a), int(b)] for c, a, b in snv_model["normal_lost_a_copy"]],
            "iterations": int(snv_model["iterations"]),
        },
        "indel_model": None if snv_model is None else {
            "stretches": int(snv_model["indel_stretches"]),
            "alleles": dict(zip(("somatic", "normal_only", "both", "tumor_errors"), (round(float(x), 2) for x in snv_model["indel_events"]))),
            "rounds": int(snv_model["indel_rounds"]),
        },
        "diagnostics": {
            "converged": bool(scan.get("converged", True) and cnv_converged),
            "n_iter": int(scan.get("n_iter", 1)),
            "max_iter": 121,
            "cap_hit": bool((not scan.get("converged", True)) or cnv_cap_hit),
            "kappa_sub_at_cap": False,
            "kappa_sub_at_floor": False,
            "kappa_sub_at_binomial_limit": bool(float(max(ch_info.get("kappa_sub") or [0.0])) >= 1.0e12),
            "pi_som_at_cap": bool(float(ch_info.get("pi_som", 0.0)) >= 2.0e-3 * (1.0 - 1.0e-9)),
            "pi_som_at_floor": bool(float(ch_info.get("pi_som", 1.0)) <= 1.0e-12 * (1.0 + 1.0e-9)),
            "pi_som_indel_at_cap": bool(float(ch_info.get("pi_som_indel", 0.0)) >= 2.0e-3 * (1.0 - 1.0e-9)),
            "bound_hit": bool(
                (float(max(ch_info.get("kappa_sub") or [0.0])) >= 1.0e12)
                or (float(ch_info.get("pi_som", 0.0)) >= 2.0e-3 * (1.0 - 1.0e-9))
                or (float(ch_info.get("pi_som_indel", 0.0)) >= 2.0e-3 * (1.0 - 1.0e-9))
            ),
            "nan_count": 0,
            "inf_count": 0,
            "low_informative_het_snps": bool(low_het_snps),
            "possible_sample_swap_or_contamination": bool(possible_swap),
            "warnings": warnings,
        },
    }
    clean_summary, n_nan, n_inf = sanitize_json(summary)
    clean_summary["diagnostics"]["nan_count"] = n_nan
    clean_summary["diagnostics"]["inf_count"] = n_inf
    atomic_write_json(out_p / "summary.json", clean_summary)

    if verbose:
        print(f"[solvus] pass_snv={n_snvs_pass} pass_indel={n_indels_pass} purity={purity:.3f} ploidy={ploidy:.2f} tin={clean_summary['tin_fraction']:.4f}")
    return clean_summary
