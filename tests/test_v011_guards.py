"""Behavioral mutant-proof regression guards for SOLVUS v0.11.0."""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sequencer import sample
from solvus.sccnv import _fit_bayesian_ard
from test_v090 import calls, passed


def test_v011_venter_n23_small_c_and_split_aneuploid():
    """Venter n^(2/3) mode handles C=1,2 without crashing (v0.10.0 crashed) and centers 63.6% split aneuploidy."""
    rng = np.random.default_rng(7)
    # 1. C = 1 and C = 2 must not raise ValueError (v0.10.0 crashed with empty argmin!)
    for c_small in (1, 2):
        lbf_s, ph1_s, *_ = _fit_bayesian_ard(rng.normal(0.0, 0.05, size=c_small), np.full(c_small, 0.01), 0.15)
        assert np.isfinite(lbf_s) and np.isfinite(ph1_s) and ph1_s < 0.5

    # 2. Pure diploid null (C=22) -> low posterior
    lbf_n, ph1_n, *_ = _fit_bayesian_ard(rng.normal(0.0, 0.05, size=22), np.full(22, 0.01), 0.15)
    assert float(ph1_n) < 0.10

    # 3. 8 diploid + 7 single-copy gains (+0.585) + 7 single-copy losses (-1.0): 63.6% split aneuploidy!
    ok_center = 0
    for seed in range(25):
        r = np.random.default_rng(100 + seed)
        mus = np.concatenate([r.normal(0.0, 0.03, 8), r.normal(+0.585, 0.04, 7), r.normal(-1.0, 0.04, 7)])
        vs = np.full(22, 0.001)
        lbf, ph1, pchr_h, mc_bma, *_ = _fit_bayesian_ard(mus, vs, 0.05)
        assert float(ph1) > 0.999
        if float(pchr_h[:8].mean()) < 0.25 and float(pchr_h[8:].mean()) > 0.95 and abs(float(mc_bma[:8].mean())) < 0.08:
            ok_center += 1
    assert ok_center == 25, f"Only {ok_center}/25 split-aneuploid seeds centered the diploid arms cleanly"


def test_v011_tin_small_indel_recall(tmp_path):
    """RC4 Blocker 1 guard: gap_model.hpp must not prune (ref, ref) on un-leaked q.of_normal when law_.leak > 0.
    Fails on d1ddc56b (15% TiN: 8/15, 30% TiN: 2/15); passes on RC4 (>=14/15 and >=9/15 with 0 FPs)."""
    for tin, min_ind in ((0.15, 13), (0.30, 8)):
        sub = tmp_path / f"tin_{int(round(tin * 100))}"
        sub.mkdir()
        s = sample(101, size=200_000, depth=(60, 60), repeats=60, snvs=40, gaps=15, share=0.5, in_normal=tin)
        found = passed(calls(s, sub))
        truth_ind = {k for k in s.truth if len(k[1]) != len(k[2])}
        found_ind = {k for k in found if len(k[1]) != len(k[2])}
        tp_ind = len(found_ind & truth_ind)
        fp_ind = len(found_ind - truth_ind)
        assert fp_ind == 0, f"TiN={tin}: unexpected indel FP={fp_ind}"
        assert tp_ind >= min_ind, f"TiN={tin}: small-indel recall collapsed ({tp_ind}/{len(truth_ind)} < {min_ind})"


def test_v011_diagonal_avx512_vs_scalar_and_empty_model_t297_ubsan(tmp_path):
    """Force explicit scalar find_path() vs AVX-512F transfer() parity AND Model::learn({}) finite guard under T-297 UBSan."""
    gxx = shutil.which("g++")
    if gxx is None:
        pytest.skip("g++ not available")
    repo_root = Path(__file__).resolve().parents[1]
    cand_inc = []
    if "CONDA_PREFIX" in os.environ:
        cand_inc.append(Path(os.environ["CONDA_PREFIX"]) / "include")
    try:
        import pysam
        cand_inc.extend(Path(p) for p in pysam.get_include())
    except Exception:
        pass
    cand_inc.extend([Path("/usr/include"), Path("/usr/local/include")])
    hts_inc = next((d for d in cand_inc if (d / "htslib" / "faidx.h").is_file()), None)

    cpp_src = r"""
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>
#include <vector>
#define private public
#include "solvus_core/gap_text.hpp"
#ifdef CHECK_EMPTY_MODEL
#include "solvus_core/gap_model.hpp"
#endif
#undef private

static bool diff_eq(const solvus::gap::Difference& a, const solvus::gap::Difference& b) {
    if (a.n != b.n) return false;
    for (int i = 0; i < a.n; ++i) {
        const auto& x = a.change[static_cast<size_t>(i)];
        const auto& y = b.change[static_cast<size_t>(i)];
        if (x.at != y.at || x.size != y.size || x.repeat != y.repeat) return false;
    }
    return true;
}

int main() {
    using namespace solvus::gap;
    std::mt19937 rng(20261227);
    const char bases[4] = {'A', 'C', 'G', 'T'};
    Comparer cmp_pub, cmp_scalar;
    int mismatches = 0, tested = 0;
    for (int t = 0; t < 200; ++t) {
        std::string a;
        int n = 10 + static_cast<int>(rng() % 110);
        a.reserve(static_cast<size_t>(n));
        while (static_cast<int>(a.size()) < n) {
            if (rng() % 3 == 0) {
                int unit = 1 + static_cast<int>(rng() % 5);
                std::string u;
                for (int j = 0; j < unit; ++j) u.push_back(bases[rng() % 4]);
                int copies = 3 + static_cast<int>(rng() % 7);
                for (int c = 0; c < copies && static_cast<int>(a.size()) < n; ++c) a += u;
            } else {
                a.push_back(bases[rng() % 4]);
            }
        }
        std::string b = a;
        for (int e = 0; e < 3; ++e) {
            int op = static_cast<int>(rng() % 3);
            if (op == 0 && !b.empty()) b[rng() % b.size()] = bases[rng() % 4];
            else if (op == 1 && b.size() > 8) b.erase(rng() % (b.size() - 4), 1 + (rng() % 4));
            else if (b.size() < 160) b.insert(rng() % (b.size() + 1), 1 + (rng() % 4), bases[rng() % 4]);
        }
        Text ta(a);
        Difference dp = cmp_pub(ta, b);
        // Force scalar find_path() explicitly on identical trimmed middle (p, m, n)!
        const int la = ta.size(), lb = static_cast<int>(b.size());
        int p = 0, q = 0;
        while (p < la && p < lb && ta.s[static_cast<size_t>(p)] == b[static_cast<size_t>(p)]) ++p;
        while (q < la - p && q < lb - p && ta.s[static_cast<size_t>(la - 1 - q)] == b[static_cast<size_t>(lb - 1 - q)]) ++q;
        const int m = la - p - q, nn = lb - p - q;
        cmp_scalar.other_ = nullptr;
        cmp_scalar.seen_.clear();
        Difference ds{};
        if (m && nn) {
            if (m == 1 && nn == 1) {
                cmp_scalar.seen_.push_back({-1, static_cast<int16_t>(p), 0, static_cast<int16_t>(p)});
            } else {
                cmp_scalar.find_path(ta, b, p, m, nn);
            }
            ds = cmp_scalar.summary();
        } else if (m || nn) {
            ds = dp;
        }
        if (!diff_eq(dp, ds)) ++mismatches;
        ++tested;
    }
    if (mismatches != 0) {
        std::printf("MISMATCHES=%d/%d\n", mismatches, tested);
        return 2;
    }
#ifdef CHECK_EMPTY_MODEL
    std::vector<Window> empty_w;
    Hints h{};
    h.rate = 1e-4;
    Model empty_m({}, Labels{}, h, 1);
    empty_m.learn(empty_w);
    if (!std::isfinite(empty_m.law.prior_rate) || !std::isfinite(empty_m.law.rate) || !std::isfinite(empty_m.law.leak)) {
        std::printf("EMPTY_MODEL_NONFINITE\n");
        return 3;
    }
    for (double x : empty_m.law.share) {
        if (!std::isfinite(x)) {
            std::printf("EMPTY_MODEL_SHARE_NONFINITE\n");
            return 4;
        }
    }
#endif
    std::printf("PASS_PARITY=%d\n", tested);
    return 0;
}
"""
    cpp = tmp_path / "diag_t297.cpp"
    cpp.write_text(cpp_src)
    inc = [f"-I{repo_root / 'src'}"]
    defs = []
    if hts_inc is not None:
        inc += ["-isystem", str(hts_inc)]
        defs = ["-DCHECK_EMPTY_MODEL"]
    bin_o3 = tmp_path / "diag_o3"
    bin_ub = tmp_path / "diag_ub"
    subprocess.run([gxx, "-std=c++20", "-O3", "-Wall", "-Wextra", "-Werror", *defs, *inc, str(cpp), "-o", str(bin_o3)], check=True)
    subprocess.run(
        [gxx, "-std=c++20", "-O2", "-ftrivial-auto-var-init=pattern", "-fsanitize=undefined", "-fno-sanitize-recover=all", "-Wall", "-Wextra", "-Werror", *defs, *inc, str(cpp), "-o", str(bin_ub)],
        check=True,
    )
    out_o3 = subprocess.check_output([str(bin_o3)], text=True).strip()
    out_ub = subprocess.check_output([str(bin_ub)], text=True).strip()
    assert out_o3 == "PASS_PARITY=200" and out_ub == "PASS_PARITY=200"


def test_v011_manifest_includes_c3_tsv():
    """Blocker 2 guard: MANIFEST.in must ship docs/c3_v011_literal_classification.tsv in PyPI sdist."""
    repo_root = Path(__file__).resolve().parents[1]
    mf = (repo_root / "MANIFEST.in").read_text()
    assert "docs/c3_v011_literal_classification.tsv" in mf
