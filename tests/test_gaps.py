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


def test_split_read_sa_deletions_insertions_and_tandem_duplications_above_900bp(tmp_path):
    """Long reads split with SA:Z: tags across >900 bp deletions, insertions, and tandem duplications are called with zero normal false positives."""
    import gzip
    import numpy as np
    import pysam
    import solvus

    rng = np.random.default_rng(1501)
    size = 80_000
    ref = "".join(rng.choice(list("ACGT"), size=size))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    pysam.faidx(str(fa))

    del_pos, del_len = 15_000, 1_400
    ins_pos, ins_seq = 38_000, "".join(rng.choice(list("ACGT"), size=1_350))
    dup_pos, dup_len = 60_000, 1_500

    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": size}]})

    def seg(qname, start0, seq, cigar, rev, sa=None):
        a = pysam.AlignedSegment(hdr)
        a.query_name = qname
        a.reference_id = 0
        a.reference_start = start0
        a.query_sequence = seq
        a.query_qualities = pysam.qualitystring_to_array("?" * len(seq))
        a.mapping_quality = 60
        a.cigar = cigar
        a.flag = 16 if rev else 0
        if sa is not None:
            a.set_tag("SA", sa, value_type="Z")
        return a

    tum, norm = [], []
    # Background intact 4,000 bp reads across all three loci (36x normal, 24x ref in tumour + 14x alt split reads in tumour)
    for idx, st in enumerate(range(4_000, size - 5_000, 120)):
        rev = idx % 2 == 1
        s4k = ref[st : st + 4_000]
        norm.append(seg(f"N_{idx}", st, s4k, [(0, 4_000)], rev))
        if idx % 3 != 0:
            tum.append(seg(f"TR_{idx}", st, s4k, [(0, 4_000)], rev))

    # 1. 1,400 bp deletion via SA:Z: split alignment: [del_pos - 1800, del_pos) + [del_pos + del_len, del_pos + del_len + 1800)
    for k in range(14):
        rev = k % 2 == 1
        l0 = del_pos - 1_800 + (k * 17) % 200
        l_len = del_pos - l0
        r0 = del_pos + del_len
        r_len = 1_800
        full = ref[l0:del_pos] + ref[r0 : r0 + r_len]
        sa = f"chr1,{r0 + 1},{'-' if rev else '+'},{l_len}S{r_len}M,60,0;"
        tum.append(seg(f"TDEL_{k}", l0, full, [(0, l_len), (4, r_len)], rev, sa=sa))

    # 2. 1,350 bp insertion via SA:Z: split alignment: [ins_pos - 1600, ins_pos) + ins_seq + [ins_pos, ins_pos + 1600)
    for k in range(14):
        rev = k % 2 == 1
        l0 = ins_pos - 1_600 + (k * 19) % 200
        l_len = ins_pos - l0
        r_len = 1_600
        full = ref[l0:ins_pos] + ins_seq + ref[ins_pos : ins_pos + r_len]
        sa = f"chr1,{ins_pos + 1},{'-' if rev else '+'},{l_len + len(ins_seq)}S{r_len}M,60,0;"
        tum.append(seg(f"TINS_{k}", l0, full, [(0, l_len), (4, len(ins_seq) + r_len)], rev, sa=sa))

    # 3. 1,500 bp tandem duplication via SA:Z: split alignment: [dup_pos - 1200, dup_pos + dup_len) + [dup_pos, dup_pos + dup_len + 1200)
    for k in range(14):
        rev = k % 2 == 1
        l0 = dup_pos - 1_200 + (k * 23) % 200
        l_end = dup_pos + dup_len
        l_len = l_end - l0
        r0 = dup_pos
        r_len = dup_len + 1_200
        full = ref[l0:l_end] + ref[r0 : r0 + r_len]
        sa = f"chr1,{r0 + 1},{'-' if rev else '+'},{l_len}S{r_len}M,60,0;"
        tum.append(seg(f"TDUP_{k}", l0, full, [(0, l_len), (4, r_len)], rev, sa=sa))

    for path, recs in ((tmp_path / "T.bam", tum), (tmp_path / "N.bam", norm)):
        recs.sort(key=lambda r: r.reference_start)
        with pysam.AlignmentFile(path, "wb", header=hdr) as f:
            for r in recs:
                f.write(r)
        pysam.index(str(path))

    out_tn = tmp_path / "out_tn"
    solvus.call_somatic(str(tmp_path / "T.bam"), str(fa), str(out_tn), normal_bam=str(tmp_path / "N.bam"), threads=4)
    passed = []
    with gzip.open(out_tn / "somatic.vcf.gz", "rt") as vf:
        for line in vf:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[6] == "PASS":
                passed.append((int(f[1]), len(f[4]) - len(f[3])))
    assert any(abs(p - del_pos) <= 30 and abs(d + del_len) <= 5 for p, d in passed), passed
    assert any(abs(p - ins_pos) <= 30 and abs(d - len(ins_seq)) <= 5 for p, d in passed), passed
    assert any(abs(p - dup_pos) <= dup_len + 30 and abs(d - dup_len) <= 5 for p, d in passed), passed
    assert len(passed) == 3, passed

    # Swapped normal-vs-normal / reverse check: normal vs tumour must emit 0 somatic calls
    out_nt = tmp_path / "out_nt"
    solvus.call_somatic(str(tmp_path / "N.bam"), str(fa), str(out_nt), normal_bam=str(tmp_path / "T.bam"), threads=4)
    nt_pass = [l for l in gzip.open(out_nt / "somatic.vcf.gz", "rt") if not l.startswith("#") and l.split("\t")[6] == "PASS"]
    assert nt_pass == []
