"""Karyotypes with half or twice the copies, inherited variants among the calls, unevenly read bins, and work shared among threads."""
from __future__ import annotations

import numpy as np
import pytest

import solvus
from solvus.ploidy import _infer_cnv_ploidy_impl


def test_homozygous_variants_the_normal_missed_do_not_make_a_tumor():
    """HLA genes of one person read by two technologies: 23 calls, heterozygous and homozygous ones among them, were taken for a hexaploid tumor."""
    lrr = np.array([0.0, -2.741823564388212, 0.004875203157644692, 0.040265486521082465, 0.29770789269917386, 0.05171265865072123, 0.03309401164091692, 0.0])
    weight = np.array([0.0, 2e5, 2.3e6, 6e5, 3e5, 3e5, 1.4e6, 0.0])
    calls = [(3, 68, 30), (3, 68, 31), (3, 38, 37), (3, 55, 27), (3, 55, 27), (3, 54, 27), (3, 61, 58), (3, 53, 23), (6, 65, 65), (6, 67, 67),
             (6, 93, 39), (6, 173, 57), (6, 158, 46), (6, 115, 114), (6, 86, 28), (6, 69, 55), (6, 49, 49), (6, 64, 29), (6, 85, 40), (6, 73, 32),
             (6, 62, 20), (6, 55, 22), (6, 58, 30)]
    seg, dp, alt = np.array(calls, dtype=np.int32).T
    snps = [(3, 79, 40), (3, 13927, 7055), (3, 73965, 36877), (6, 41, 33), (6, 77, 20), (6, 74, 25), (6, 33, 18), (6, 39, 22), (6, 56, 38), (6, 39, 29),
            (6, 38, 29), (6, 34, 26), (6, 62, 9), (6, 88, 10), (6, 86, 38), (6, 88, 39), (6, 89, 38), (6, 240, 33), (6, 1331, 625), (6, 97, 48),
            (6, 26726, 13362), (6, 596, 187), (6, 225, 101), (6, 5448, 2955), (6, 91752, 46947), (6, 181, 82), (6, 8389, 4161)]
    snp, snp_dp, snp_alt = np.array(snps, dtype=np.int32).T
    se = np.array([0.10476995276134386, 0.074083544062140488, 0.029931495592468858, 0.04277215410679832, 0.090321524378330922, 0.057278248656264505, 0.021362054380940274, 0.10476995276134386])
    res = _infer_cnv_ploidy_impl(lrr, weight, snp, snp_dp, snp_alt, snv_seg=seg, snv_dp_t=dp, snv_alt_t=alt, seg_lrr_se=se)
    assert res["purity"] == 0.0 and res["ploidy"] == 2.0 and res["is_wgd"] is False


def _genome(seed, states, rho, depth=45, snps=250, snvs=0, lrr_sd=0.015, clone=()):
    """Segments of (major, minor) copies; clone: (segment, share of the cells, change of the major copies)."""
    rng = np.random.default_rng(seed)
    a, b = np.array(states, dtype=float).T
    for s, share, change in clone:
        a[s] += share * change
    ct = a + b
    total = rho * ct + 2 * (1 - rho)
    lrr = np.log2(total / np.mean(total)) + rng.normal(0, lrr_sd, a.size)
    seg = np.repeat(np.arange(a.size, dtype=np.int32), snps)
    p = ((rho * a + 1 - rho) / total)[seg]
    p = np.where(rng.random(seg.size) < 0.5, p, 1 - p)
    dp = rng.poisson(depth, seg.size).astype(np.int32)
    out = [lrr, np.full(a.size, 1e7), seg, dp, rng.binomial(dp, p).astype(np.int32)]
    more = {}
    if snvs:
        at = rng.integers(0, a.size, snvs).astype(np.int32)
        copies = np.where(rng.random(snvs) < 0.4, np.maximum(1, np.round(a[at])), 1.0)
        vdp = rng.poisson(depth, snvs).astype(np.int32)
        valt = rng.binomial(vdp, np.minimum(1.0, rho * copies / total[at])).astype(np.int32)
        keep = valt >= 3
        more = {"snv_seg": at[keep], "snv_dp_t": vdp[keep], "snv_alt_t": valt[keep]}
    return out, more, float(np.mean(ct))


_TRIPLOID = [(2, 1)] * 22 + [(2, 2)] * 12 + [(2, 0)] * 10 + [(3, 1)] * 6 + [(3, 2)] * 4 + [(4, 2)] * 2


@pytest.mark.parametrize("rho", [0.7, 0.97])
def test_a_triploid_genome_with_a_subclone_is_not_taken_for_a_hexaploid_one(rho):
    """20 of 56 segments have one copy more or less in half of the cells: with twice the copies, all would be whole numbers."""
    at = np.random.default_rng(5).permutation(len(_TRIPLOID))[:20]
    args, _, ploidy = _genome(4, _TRIPLOID, rho, snps=400, clone=[(int(s), 0.5, 1 if i % 2 else -1) for i, s in enumerate(at)])
    res = solvus.infer_cnv_ploidy(*args, threads=4)
    assert abs(res["ploidy"] - ploidy) < 0.05 and abs(res["purity"] - rho) < 0.03 and res["is_wgd"]


@pytest.mark.parametrize("rho", [0.6, 0.97])
def test_segments_changed_in_some_of_the_cells_have_their_fraction(rho):
    """Changes in 45% of the cells are told from those in all of them."""
    clone = [(s, 0.45, 1) for s in range(0, 8)] + [(s, 0.45, -1) for s in range(22, 27)]
    args, more, ploidy = _genome(4, _TRIPLOID, rho, snvs=1500, clone=clone)
    res = solvus.infer_cnv_ploidy(*args, **more, threads=4)
    assert abs(res["ploidy"] - ploidy) < 0.12 and abs(res["purity"] - rho) < 0.03 and res["is_wgd"]
    assert np.all((res["seg_ccf"][:8] > 0.3) & (res["seg_ccf"][:8] < 0.7)) and np.mean(res["seg_ccf"][27:] == 1.0) > 0.8


def test_threads_do_not_change_a_karyotype():
    args, more, _ = _genome(9, _TRIPLOID, 0.7, snvs=800, clone=[(3, 0.3, 1)])
    one, many = (solvus.infer_cnv_ploidy(*args, **more, threads=t) for t in (1, 7))
    for key, value in one.items():
        if key != "diagnostics":
            np.testing.assert_array_equal(value, many[key], err_msg=key)


def test_bins_with_reads_on_a_small_part_are_told_from_bins_that_are_read_through():
    """Whole exome: targets at 150x in few bins, a stray read here and there in most."""
    from solvus.somatic import _read_through, _usual_bins

    def one(length, depth):
        return (0, "chr1", 0, 100_000, 0, 0, 0, 100_000, length * depth, length * depth * depth)

    captured = [one(3000, 150)] * 40 + [one(2200, 130)] * 20
    stray = [one(150, 2)] * 400 + [one(300, 140)] * 5 + [one(3000, 900)] * 2
    depth, length = _read_through(captured + stray, False)
    assert depth[0] == 150 and length[0] == 3000
    usual = _usual_bins(depth, length, np.ones(len(depth), dtype=bool))
    assert usual[:60].all() and not usual[60:].any()


@pytest.mark.skipif(not solvus._core.HAVE_HTSLIB, reason="htslib not compiled in")
def test_a_pile_up_gives_the_same_files_at_any_number_of_threads(tmp_path):
    """3,000 reads deep over two kilobases with many candidate alleles, beside an even genome with planted variants."""
    import pysam

    rng = np.random.default_rng(18)
    n, size = 60_000, 150
    dna = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), n)
    (tmp_path / "r.fa").write_text(">chr1\n" + dna.tobytes().decode() + "\n")
    pysam.faidx(str(tmp_path / "r.fa"))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": n}], "RG": [{"ID": "a", "SM": "s"}]}
    other = np.frombuffer(b"CGTA", dtype=np.uint8)[np.searchsorted(np.frombuffer(b"ACGT", dtype=np.uint8), dna)]
    planted = np.arange(5_000, 58_000, 2_500)
    shared = 30_000 + rng.choice(2_000, 250, replace=False)
    for name, tumor in (("t", True), ("n", False)):
        starts = np.concatenate([rng.integers(0, n - size, n * 40 // size), 29_950 + rng.integers(0, 2_000, 3_000 * 2_000 // size)])
        starts.sort()
        with pysam.AlignmentFile(str(tmp_path / f"{name}.bam"), "wb", header=header) as out:
            for i, s in enumerate(starts.tolist()):
                seq = dna[s:s + size].copy()
                wrong = rng.random(size) < 0.002
                seq[wrong] = other[s:s + size][wrong]
                here = shared[(shared >= s) & (shared < s + size)]
                here = here[rng.random(here.size) < 0.06]
                seq[here - s] = other[here]
                if tumor and rng.random() < 0.4:
                    here = planted[(planted >= s) & (planted < s + size)]
                    seq[here - s] = other[here]
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.flag, r.reference_id, r.reference_start, r.mapping_quality = f"{name}{i}", 16 * (i % 2), 0, s, 60
                r.query_sequence, r.cigartuples = seq.tobytes().decode(), [(0, size)]
                r.query_qualities = pysam.qualitystring_to_array("I" * size)
                r.set_tag("RG", "a")
                out.write(r)
        pysam.index(str(tmp_path / f"{name}.bam"))
    files = {}
    for threads in (1, 3, 16):
        to = tmp_path / f"out{threads}"
        summary = solvus.call_somatic(str(tmp_path / "t.bam"), str(tmp_path / "r.fa"), str(to), normal_bam=str(tmp_path / "n.bam"), threads=threads)
        files[threads] = [(to / x).read_bytes() for x in ("somatic.vcf.gz", "segments.tsv")]
        assert summary["n_snvs_pass"] >= 15
    assert files[1] == files[3] == files[16]
