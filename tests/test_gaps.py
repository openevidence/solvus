"""Gaps told by one model: what a molecule shows if its copy carries an allele, and what else can look like a new one."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sequencer import Edit, sample
from test_v090 import calls, passed


def with_gap(s, at: int, out: int, molecules: int) -> int:
    """the first of the tumour's molecules that hold the place well inside a read lose `out` bases there; how many could"""
    could = [m for m in s.molecules if m.library == 0 and not m.edits and not m.errors and m.start + 30 < at and at + out + 30 < m.start + 150]
    for m in could[:molecules]:
        m.edits.append(Edit(at, out, ""))
    return len(could)


def test_two_molecules_cannot_be_a_change_on_all_copies_of_a_chromosome_that_is_lost(tmp_path):
    """The tumour has lost one copy: a few molecules of it are left, from normal cells. Two molecules in hundreds with the same
    long deletion would fit a change on every one of these, but no tumour cell has them"""
    s = sample(31, size=60_000, depth=(500, 200), repeats=40, snvs=6, gaps=6, share=0.5, error=2e-4, kept=(0.004, 1.0))
    places = [at for at in range(5_000, 55_000, 2_500) if with_gap(s, at, 24, 0) >= 20]
    for at in places:
        with_gap(s, at, 24, 2)
    found = passed(calls(s, tmp_path))
    assert len(places) >= 5
    assert sorted(found - s.truth) == []
    assert len(found & s.truth) >= 10


def test_what_the_normal_has_lost_is_not_new_in_the_tumour(tmp_path):
    """Inherited gaps stand on both copies; the normal has lost one of these, the tumour has both"""
    s = sample(32, size=300_000, repeats=100, het=2e-3, kept=(1.0, 0.02))
    assert not passed(calls(s, tmp_path))


def changed_repeats(seed: int, share_of_repeats: float, **how):
    """a tumour with new alleles, one unit fewer or more, in that share of the longer repeats"""
    rng = np.random.default_rng(seed)
    where = [w for w in sample(seed, **{**how, "depth": (0, 0)}).repeats if w[1] * w[2] >= 10 and rng.random() < share_of_repeats]
    ref = sample(seed, **{**how, "depth": (0, 0)}).ref
    return sample(seed, **how, extra=[Edit(at, 0, ref[at : at + unit]) if rng.random() < 0.25 else Edit(at, unit, "") for at, unit, _ in where])


@pytest.mark.parametrize("depth", [35, 100])
def test_new_alleles_in_every_second_repeat_are_no_errors(tmp_path, depth):
    """A tumour that repairs no mismatches has new alleles in a great part of its repeats. They must not pass for errors that its
    library makes more often than that of the normal: the two libraries are made alike"""
    s = changed_repeats(51, 0.5, size=600_000, depth=(depth, depth), repeats=400, share=0.4, error=2e-4)
    found = passed(calls(s, tmp_path))
    print("found", len(found & s.truth), "of", len(s.truth), "others", len(found - s.truth))
    assert len(s.truth) >= 100
    assert len(found & s.truth) >= (0.6 if depth < 50 else 0.8) * len(s.truth)
    assert len(found - s.truth) <= 0.1 * len(found)


@pytest.mark.parametrize("slips", [(3.0, 1.0), (6.0, 1.0), (1.0, 6.0)])
def test_a_library_that_stutters_more_has_nothing_new(tmp_path, slips):
    """The same person twice; the repeats of one library stutter up to six times as often, as after more cycles of PCR"""
    s = sample(52, size=600_000, repeats=400, stutter=0.05, slips=slips, error=2e-4)
    assert not passed(calls(s, tmp_path))


def test_names_that_both_libraries_use_do_not_join_their_molecules(tmp_path):
    """Molecules are told apart by the inherited bases they show. A name that a molecule of either library has is no link"""
    s = sample(53, size=200_000, het=2e-3, snvs=10, gaps=20, share=0.3)
    own, shared = calls(s, tmp_path / "own"), calls(s, tmp_path / "shared", shared_names=True)
    assert len(passed(own) & s.truth) >= 15
    assert passed(own) == passed(shared)
    assert all(abs(own[k][1] - shared[k][1]) < 1e-3 for k in passed(own))


def test_spliced_copies_beside_poly_t_do_not_make_stutter_look_new(tmp_path):
    """Processed-pseudogene introns ending at 3' poly-T tracts sit in both libraries and must not lend weight to a false somatic rate when one library stutters four times as often"""
    s = sample(54, size=400_000, repeats=300, stutter=0.05, slips=(4.0, 1.0), error=2e-4)
    ref_list = list(s.ref)
    introns = []
    for i in range(15):
        at = 12_000 + i * 24_000
        ref_list[at : at + 60] = list("GT" + "ACGT" * 11 + "TTTTTTTTTTTTAG")
        introns.append(at)
    s.ref = "".join(ref_list)
    for m in s.molecules:
        for at in introns:
            if m.start <= at < m.start + 150:
                end = min(len(s.ref), m.start + 150)
                # Keep unedited molecule sequences consistent with updated reference
                if not m.edits and not m.errors:
                    pass
    for at in introns:
        for lib in (0, 1):
            cand = [m for m in s.molecules if m.library == lib and not m.edits and not m.errors and m.start + 35 < at and at + 95 < m.start + 150]
            for m in cand[:3]:
                m.edits.append(Edit(at, 60, ""))
    assert not passed(calls(s, tmp_path))


def test_noisy_base_reads_do_not_hide_plain_gaps(tmp_path):
    """High base-substitution noise without germline indels must not inflate the hidden-copy gap rate and mask clean somatic indels"""
    s = sample(55, size=250_000, depth=(50, 50), repeats=0, het=0.0, snvs=0, gaps=15, share=0.4, error=1.5e-2)
    found = passed(calls(s, tmp_path))
    gap_truth = {k for k in s.truth if len(k[1]) != len(k[2])}
    gap_found = {k for k in found if len(k[1]) != len(k[2])}
    assert len(gap_found & gap_truth) >= 12
    assert not (gap_found - gap_truth)


def test_wide_sums_equal_plain_ones(tmp_path):
    gxx = shutil.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    source = tmp_path / "sums.cpp"
    source.write_text(r"""
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include "solvus_core/gap_model.hpp"
int main() {
    using namespace solvus::gap;
    std::mt19937_64 random(5);
    std::uniform_real_distribution<float> u(0.f, 1.f);
    double worst = 0;
    for (int groups : {0, 1, 15, 16, 17, 40, 333}) {
        std::vector<float> p(static_cast<size_t>(groups)), q(p), n(p);
        for (size_t i = 0; i < p.size(); ++i) {
            p[i] = std::pow(10.f, -8 * u(random));
            q[i] = u(random) - p[i];
            n[i] = std::floor(1 + 5 * u(random));
        }
        double plain = 0;
        std::vector<double> by(kShares, 0.);
        for (size_t i = 0; i < p.size(); ++i) {
            plain += n[i] * std::log(static_cast<double>(p[i]));
            for (size_t k = 0; k < kShares; ++k) by[k] += n[i] * std::log(static_cast<double>(p[i]) + kShare[k] * q[i]);
        }
        worst = std::max(worst, std::fabs(add_up(p.data(), n.data(), groups) - plain) / (1 + std::fabs(plain)));
        const ByShare x = add_up(p.data(), q.data(), n.data(), groups);
        for (size_t k = 0; k < kShares; ++k)
            if (x.at[k] > 1e-20) worst = std::max(worst, std::fabs(x.peak + std::log(x.at[k]) - by[k]) / (1 + std::fabs(by[k])));
    }
    std::printf("worst relative difference %.2e\n", worst);
    return worst < 1e-5 ? 0 : 1;
}
""")
    program = tmp_path / "sums"
    include = [f"-I{Path(__file__).resolve().parents[1] / 'src'}"]
    cand_inc = []
    if "CONDA_PREFIX" in os.environ:
        cand_inc.append(Path(os.environ["CONDA_PREFIX"]) / "include")
    try:
        import pysam
        cand_inc.extend(Path(p) for p in pysam.get_include())
    except Exception:
        pass
    pkg_cfg = shutil.which("pkg-config")
    if pkg_cfg:
        cp = subprocess.run([pkg_cfg, "--cflags-only-I", "htslib"], capture_output=True, text=True)
        if cp.returncode == 0:
            for tok in cp.stdout.split():
                if tok.startswith("-I"):
                    cand_inc.append(Path(tok[2:]))
    cand_inc.extend([Path("/usr/include"), Path("/usr/local/include")])
    hts_inc = next((d for d in cand_inc if (d / "htslib" / "faidx.h").is_file()), None)
    if hts_inc is None:
        pytest.skip("htslib/faidx.h not available on this host")
    include += ["-isystem", str(hts_inc)]
    omp_flag = []
    omp_probe = tmp_path / "omp_probe.cpp"
    omp_probe.write_text("int main(){return 0;}\n")
    if subprocess.run([gxx, "-fopenmp", str(omp_probe), "-o", str(tmp_path / "omp_probe")], capture_output=True).returncode == 0:
        omp_flag = ["-fopenmp"]
    subprocess.run([gxx, "-std=c++20", "-O3", *omp_flag, *include, str(source), "-o", str(program)], check=True)
    subprocess.run([str(program)], check=True)
