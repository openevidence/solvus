"""Regression tests for SOLVUS v0.5.1 canonicalization and bug fixes."""
from __future__ import annotations

import math
import numpy as np
import pytest

import solvus
from solvus import ploidy as pl
from solvus import sccnv as sc


def test_version_is_051() -> None:
    assert solvus.__version__ == "0.14.0"


def test_class_log_weights_normalized_everywhere() -> None:
    for psi in (1.4, 1.999999, 2.0, 2.0001, 2.5, 2.7999, 2.8, 3.5, 4.7, 6.0):
        lw0, lw2p, lw2m = pl._class_log_weights(psi)
        total = math.exp(lw0) + math.exp(lw2p) + math.exp(lw2m)
        assert abs(total - 1.0) < 1e-12, f"psi={psi} sum={total}"


def test_lrr_t_df_locked_to_4() -> None:
    assert pl._LRR_T_DF == 4.0


def test_sccnv_scale_free_no_tau0_constant() -> None:
    assert not hasattr(sc, "_TAU0_PRIOR_SD")
    # Pure Poisson depth-preserving null must return zero CNA calls
    rng = np.random.default_rng(2026)
    g_per_chr = 40
    n_chr = 22
    G = g_per_chr * n_chr
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per_chr)
    gpos = np.tile(np.arange(1, g_per_chr + 1) * 10000, n_chr)
    share = rng.dirichlet(np.ones(G) * 2.0)
    tot_q = rng.integers(800, 2400, size=120)
    tot_r = rng.integers(800, 2400, size=120)
    Xq = rng.poisson(tot_q[:, None] * share[None, :]).astype(np.float64)
    Xr = rng.poisson(tot_r[:, None] * share[None, :]).astype(np.float64)
    res = sc.call_sc_cnv(Xq, Xr, gchr, gpos)
    n_calls = sum(1 for v in res["chrom_scores"].values() if v["call"] != "diploid")
    assert n_calls == 0
    assert int(np.sum(res["cell_aneuploid"])) == 0


def test_k_pi_grid_removed_from_scanner() -> None:
    from pathlib import Path
    src = Path(__file__).resolve().parents[1] / "src/solvus_core/bam_scanner.hpp"
    if src.exists():
        txt = src.read_text(encoding="utf-8")
        assert "kPiGrid" not in txt
        assert "std::min(a.nm_b, b.nm_b)" in txt
        assert "UINT32_MAX" in txt


def test_sccnv_heavily_aneuploid_dilution_baseline_stable() -> None:
    """Discriminating fixture (10 diploid + 6x1.5 + 6x1.65): 0.40*C stays clean while C//2 flips all 10 diploid chroms."""
    rng = np.random.default_rng(31415)
    g_per_chr, n_chr = 40, 22
    G = g_per_chr * n_chr
    gchr = np.repeat([f"chr{i}" for i in range(1, n_chr + 1)], g_per_chr)
    gpos = np.tile(np.arange(1, g_per_chr + 1) * 10000, n_chr)
    base = np.full(G, 10.0)
    Xr = rng.poisson(base, (120, G)).astype(np.float64)
    lam_t = np.full(G, 10.0)
    lam_t[: 6 * g_per_chr] = 15.0
    lam_t[6 * g_per_chr : 12 * g_per_chr] = 16.5
    Xt_full = rng.poisson(lam_t, (200, G)).astype(np.float64)
    Xn_q = rng.poisson(base, (100, G)).astype(np.float64)
    ref_calls = None
    for n_t in (200, 170, 100):
        res = sc.call_sc_cnv(np.vstack([Xt_full[:n_t], Xn_q]), Xr, gchr, gpos)
        calls = {k: v["call"] for k, v in res["chrom_scores"].items() if v["call"] != "diploid"}
        diploid_false = [f"chr{i}" for i in range(13, 23) if f"chr{i}" in calls]
        assert not diploid_false, f"n_t={n_t} flipped diploid baseline: {diploid_false}"
        assert sum(1 for i in range(1, 13) if calls.get(f"chr{i}") == "gain") == 12, calls
        if ref_calls is None:
            ref_calls = calls
        else:
            assert calls == ref_calls, f"n_t={n_t} drift: {calls} vs {ref_calls}"


def test_full_contig_bed_and_swap_warning_behavioral(tmp_path) -> None:
    """Exercise real call_somatic() on 4 x 300 kb synthetic BAM: whole-contig BED vs sub-contig BED + low_het warning."""
    pysam = pytest.importorskip("pysam")
    import solvus
    if not getattr(solvus._core, "HAVE_HTSLIB", False):
        pytest.skip("htslib unavailable")
    fa = tmp_path / "ref.fa"
    seqs = [("chr1", "ACGTACGTAC" * 30000), ("chr2", "TGCATGCATG" * 30000),
            ("chr3", "CATGCATGCA" * 30000), ("chr4", "GCTAGCTAGC" * 30000)]
    fa.write_text("".join(f">{nm}\n{sq}\n" for nm, sq in seqs))
    pysam.faidx(str(fa))
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": nm, "LN": len(sq)} for nm, sq in seqs]}
    for fn in ("t.bam", "n.bam"):
        bp_ = str(tmp_path / fn)
        with pysam.AlignmentFile(bp_, "wb", header=hdr) as bam:
            for tid, (_, sq) in enumerate(seqs):
                for pos in range(0, len(sq) - 100, 1000):
                    for rep in range(10):
                        a = pysam.AlignedSegment(bam.header)
                        a.query_name = f"r_{tid}_{pos}_{rep}"
                        a.query_sequence = sq[pos:pos+100]
                        a.flag = 0
                        a.reference_id = tid
                        a.reference_start = pos
                        a.mapping_quality = 60
                        a.cigar = ((0, 100),)
                        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                        bam.write(a)
        pysam.index(bp_)
    # Whole-contig BED routes through is_full_contig_bed -> adaptive path (1.2 Mb >= 1 Mb, >=3 mappable contigs, 0 het SNPs -> low_het fires!)
    full_bed = tmp_path / "full.bed"
    full_bed.write_text("".join(f"{nm}\t0\t{len(sq)}\n" for nm, sq in seqs))
    sm_full = solvus.call_somatic(str(tmp_path / "t.bam"), str(fa), str(tmp_path / "out_full"),
                                  normal_bam=str(tmp_path / "n.bam"), regions_bed=str(full_bed), threads=1)
    assert sm_full["diagnostics"]["low_informative_het_snps"] is True
    assert any("heterozygous germline SNPs" in w for w in sm_full["diagnostics"]["warnings"])
    assert sm_full["diagnostics"]["possible_sample_swap_or_contamination"] is False
    # Sub-contig BED stays on explicit sub-contig segments (2 intervals per contig = 8 segments)
    sub_bed = tmp_path / "sub.bed"
    sub_bed.write_text("".join(f"{nm}\t0\t150000\n{nm}\t150000\t300000\n" for nm, _ in seqs))
    sm_sub = solvus.call_somatic(str(tmp_path / "t.bam"), str(fa), str(tmp_path / "out_sub"),
                                 normal_bam=str(tmp_path / "n.bam"), regions_bed=str(sub_bed), threads=1)
    assert sm_sub["diagnostics"]["low_informative_het_snps"] is True
    assert sm_sub["n_snvs_pass"] == 0
    # Verify full_bed produced 4 adaptive contig segments while sub_bed produced 8 explicit segments
    n_seg_full = len((tmp_path / "out_full/segments.tsv").read_text().splitlines()) - 1
    n_seg_sub = len((tmp_path / "out_sub/segments.tsv").read_text().splitlines()) - 1
    assert n_seg_full == 4 and n_seg_sub == 8, (n_seg_full, n_seg_sub)


def test_class_log_weights_matches_log_prior_2x_boundary() -> None:
    """_class_log_weights and _StatePriorTable.log_prior_2x must agree on pure-2x activation at psi=2.80."""
    pairs = [(a, b) for c in range(9) for b in range(c // 2 + 1) for a in (c - b,)]
    priors = pl._StatePriorTable(np.array([p[0] for p in pairs], dtype=np.float64), np.array([p[1] for p in pairs], dtype=np.float64))
    for psi in (2.0, 2.7999, 2.8, 2.8 + 5e-7, 3.5):
        lw0, lw2p, lw2m = pl._class_log_weights(psi)
        lp2p = priors.log_prior_2x(psi)
        has_pure_2x = bool(np.any(lp2p > -1.0e20))
        if has_pure_2x:
            assert lw2p > -1.0e20 and abs(math.exp(lw0) + math.exp(lw2p) + math.exp(lw2m) - 1.0) < 1e-12
        else:
            assert lw2p < -1.0e20
