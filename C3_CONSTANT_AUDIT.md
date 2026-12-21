# SOLVUS v0.5.0 — Constant-Cliff Sensitivity Audit (C3)

**Package:** `solvus` `0.5.0` (Apache-2.0) · **Source SHA-256:** `bf827ca3b60037cd02c3f7fc7839e28a2355d2730321cddc6e762cf988c2730b`
**Scope:** Empirical `0.5x / 1x / 2x` perturbation audit of key scalar modeling constants in `src/solvus_core/` and `python/solvus/`, paired with automated `gate_constant_inventory.py` scanning (`0 FAIL`, `43` advisory `WARN` documented in Section 3).

---

## 1. Classification Key

- **`DERIVED`:** Follows directly from an exact statistical identity, encoding limit, or another model tier boundary (no tuning).
- **`EMPIRICAL`:** Selected empirically via ablation or sweep; reported with its exact sweep and sensitivity (not claimed derived).
- **`HARMLESS_FLAT`:** Perturbing `0.5x` and `2x` yields negligible or zero change across dev accuracy, ploidy, traps, and nulls.
- **`NUMERICAL`:** Stability guard preventing `log(0)`, division by zero, or overflow.
- **`PHYSICAL` / `INFRA/TILE`:** Sequencing-library physical range, SAM encoding bound, or I/O tiling capacity.

---

## 2A. SNV, Mapping Quality & BMA Prior Constants (`src/solvus_core/bam_scanner.hpp`, `models.hpp`)

Swept on development datasets (`spp50_20` SNV F1, `ffpe24_null` SNV FP, `traps` FP):

| File | Constant | Value (`0.5x / 1x / 2x`) | Class | Empirical Sweep / Justification |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kVafPriorInfo` | `1.0 / 2.0 / 4.0` | `DERIVED` | Unit-information KL prior (`dim = 2` for Beta `alpha, beta`). `spp50_20`: `0.6870 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `traps`: `0/30`. |
| `src/solvus_core/bam_scanner.hpp` | `kDiscordantMapqCap` | `7 / 14 / 28` | `DERIVED` | `kMinMidMapq - 1 = 14` (keeps discordant non-proper pairs strictly inside `bin_mq` low-MAPQ tier `0..14`). `spp50_20`: `0.6902 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `traps`: `0/30`. |
| `src/solvus_core/bam_scanner.hpp` | `kSuboptMapqSlope` | `1 / 2 / 4` (also `3`) | `EMPIRICAL` | Conservative suboptimal-alignment MAPQ slope per `(AS - XS)` point. Note: Karlin-Altschul `10 * log10(e) * lambda = 6.01` for `(+1, -4)` (`lambda = 1.3833`); `2` is the empirical optimum (`1/2/3/4 -> spp50_20 0.6837 / 0.6902 / 0.6802 / 0.6819`, `ffpe24_null 1 / 1 / 2 / 3`, `traps 0/30`). |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbChunkDf` | `2.0 / 4.0 / 8.0` | `HARMLESS_FLAT` | Student-t df for chunk-level RT-BB profile-deviance IRLS (matches `ploidy_hmm.cpp`). `spp50_20`: `0.6917 / 0.6902 / 0.6902`; `ffpe24_null`: `1 / 1 / 1`; `20-30 Mb` `kappa_sub`: `24445 / 22119 / 18345`. |
| `src/solvus_core/bam_scanner.hpp` | `kMinNormalSnvBq` | `10` | `DERIVED` | Phred Q10 (`P_err <= 0.1`), matching the existing `q_eff < 10` tier boundary in `accumulate_cov` / `models.hpp`. |
| `src/solvus_core/bam_scanner.hpp` | `a0_pi` (SNV rate prior) | `0.5` | `DERIVED` | Jeffreys prior shape for Poisson somatic mutation rate `pi_som ~ Gamma(0.5, n0_pi)`. |
| `src/solvus_core/bam_scanner.hpp` | `n0_pi` | `1e6 / 2e6 / 4e6` | `HARMLESS_FLAT` | Conjugate Gamma/Beta shrinkage pseudo-denominator (2 Mb) for EB mixture priors. |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbPriorKappa`, `kRtbbPriorSigma` | `2500.0`, `1.5` | `RECLASSIFIED` (see Section 6: both move calls in v0.5.0) | Log-normal hyperprior on `kappa_sub` (used at 6 sites after removing clamps in v0.5.0; both are now open cliffs in Section 6). |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaSub`, `kMaxKappaSub` | `200.0`, `25000.0` | `RESOLVED` in `v0.5.0` (removed/replaced; see Section 6) | Bounds on fitted `kappa_sub` (reclassified in v0.4.1 binding sweep — see Section 5; 3 of the 6 10 Mb chr20 windows plus 10–25 Mb and full chr20 hit `25000.0`, flagged via `kappa_sub_at_cap`). |
| `src/solvus_core/bam_scanner.hpp` | `kMaxCalChunks`, `kMinCalChunkSites` | `16`, `1000` | `INFRA/TILE` | Equal-basepair calibration bucket count spanning the full target region, and minimum interior normal sites per chunk. |
| `src/solvus_core/bam_scanner.hpp` | `kMaxSamMapq`, `kMaxPhredScore` | `254`, `60` | `PHYSICAL` | SAMv1 maximum valid MAPQ (`255` = missing) and Phred quality cap for collapsed reads. |
| `src/solvus_core/bam_scanner.hpp` | SNV `eps_f1r2/f2r1` floor, `eps_q20` clamp | `2.5e-05`, `0.0002`, `0.05` | `NUMERICAL` | Lower/upper bounds on interior SNV substitution and Q20-29 error rates. |
| `src/solvus_core/bam_scanner.hpp` | `kappa_n` ratio | `0.6` (`[200, 15000]`) | `HARMLESS_FLAT` | Conservative normal-channel dispersion scaling relative to `kappa_sub` (flat across `0.3 / 0.6 / 1.2` in v0.2.0 sweep). |
| `src/solvus_core/models.hpp` | `cov_end_shared` | `(0.25, 0.45, 3.3)` | `DERIVED` | `4.0 x` uniform read-position share of `0..3 / 4..11 / >= 12` bins for 150 bp reads. |
| `src/solvus_core/models.hpp` | `cov_end_art` | `(6.5, 3.5, 0.25)` | `HARMLESS_FLAT` | Read-end artifact Dirichlet-multinomial profile (flat across `0.5x / 2x` in v0.2.0 sweep). |

*Note on v0.2.0 -> v0.3.0 removals (SNV):* `eb_w0 = 6.0` (previously `CLIFF/HEURISTIC`) was eliminated completely by the 37-model BMA VAF prior. `q_det_floor` and `p_det_bar_floor` were eliminated **for SNVs only**; both (`0.2` / `0.35`, `ACCEPTED` `NUMERICAL`) remain active in the `pi_som_indel` update (`src/solvus_core/bam_scanner.hpp:4310, 4391`, Section 2C). `discordant_mq_cap = 12` was replaced by `kDiscordantMapqCap = 14`.

---

## 2B. CNV, Ploidy, WGD & Clonal CCF Constants (`python/solvus/ploidy.py`)

Baseline `v0.3.0` live `0.5x / 1x / 2x` sweep across 5 cached real development panels (superseded for changed constants in Section 2D below) (`panel_100`, `panel_50`, `panel_20`, `panel_null`, `mix_75_n1`) plus the polymorphic 15 Mb null (`seg_poly_null_15m`):

| Constant | Value (`0.5x / 1x / 2x`) | Class | Live Sweep (`panel_100 pl/K`, `panel_20 pl`, `mix_75 pl`, `panel_null fDNA`, `poly_null rho`) |
| --- | --- | --- | --- |
| `_OUTLIER_SIGMA_FLOOR` | `0.175 / 0.35 / 0.70` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_OUTLIER_FRAC` | `0.01 / 0.02 / 0.04` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_HOMDEL_PRIOR_W` | `0.01 / 0.02 / 0.04` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_NULL_BIC_PARAMS` | `2.5 / 5.0 / 10.0` | `DERIVED` / `HARMLESS_FLAT` | 5 global `H1` parameters `(rho, psi, sigma_seg, sigma_p, conc/class)`. Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_SIGMA_LRR_FLOOR` | `0.002 / 0.004 / 0.008` | `NUMERICAL` / `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_OUTLIER_T_DF` | `1.5 / 3.0 / 6.0` | `HARMLESS_FLAT` | Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_LOG_W0X` (`w0x` prob) | `0.50 / 0.75 / 0.90` | `HARMLESS_FLAT` (note `0.50` drops borderline `spp50_panel_10` `10.08 -> 9.67`) | Mild undoubled-vs-WGD prior (swept in `(0, 1)` since `2 * 0.75 > 1`). Identical across all 3: `2.925/2`, `2.500`, `2.704`, `0.000`, `0.000` |
| `_CONC_MAX` | `5000.0` | `NUMERICAL` | Upper bound for bounded Brent Beta-Binomial concentration search (`0` = Binomial). |
| `_SIGMA_P_GRID` | `(0, .004, .008, .014, .022, .035, .055)` | `INFRA/TILE` | Quadrature grid for segment-level reflected-Gaussian BAF random effect. |
| VDM directional-derivative stop | `0.015` | `NUMERICAL` | Stopping threshold for Vertex Direction Method subclone addition (`ploidy.py:717`). |
| `_estimate_baf_conc_pair` sample budget | `64` segs, `max(500, 65536 // n_good)` | `INFRA/TILE` | Caps runtime on mega-fragmented WGS; no subsampling below 64 segments / 65,536 SNPs. |
| Clonal EM `max_iter` | `2000` (ranking `200`) | `INFRA/TILE` | Iteration cap for missing-data left-truncated clonal CCF EM (`|ll - prev_ll| < 1e-4`). |
| PELT `min_seg`, `pen_mult`, `gap_bp` | `2`, `4.0 * log(N)`, `1e6` | `HARMLESS_FLAT` | 2-channel mBIC piecewise-constant segmentation (unchanged from v0.2.0). |
| `somatic.py` SNV filter fallback | `20` SNVs (`post >= 0.85`, `nad == 0`, `t_alt >= 3`) | `INFRA/TILE` | Three-tier VAF-unbiased SNV selection fallback inside `good_baf` segments (`somatic.py:739-745`). |

*Removed in v0.3.0:* `wgd_prior = 3.0`, `psi_l1_prior = 0.8`, `psi_quad_prior = 2.5`, and `ebic_comb_mult = 2.0` were deleted in `ploidy.py` (replaced by the analytical `{0x, 2x}` Poisson prior and GLRT BIC test). The discontinuous `snv_conc` switch (`conc < 150 -> 0.0`) was removed (`snv_conc = conc`). `psi_consist_sigma = 0.12` survives only in legacy `eval_ploidy_grid` (`src/solvus_core/ploidy_hmm.cpp:292`), which `ploidy.py` no longer calls.

---

## 2C. Indel, Repeat-Bin & Structural-Deletion Constants (`bam_scanner.hpp`, `haplotype_realign.hpp`, `models.hpp`)

| File | Constant / Bound | Value | Class | Notes / Ablation |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kIndelEpsFloor` | `2.0e-6` (`2e-06`) | `EMPIRICAL` (`ACCEPTED`) | Q30 indel error lower bound. Ablation (`5e-6 / 2e-6 / 1e-6`): `giab_20` indel F1 `0.3491 / 0.3714 / 0.3772`; `fd_chr20_null_full` indel FP `0 / 0 / 1`. |
| `src/solvus_core/bam_scanner.hpp` | `kIndelEpsNormalFloor` | `5.0e-5` (`5e-05`) | `HARMLESS_FLAT` | Conservative matched-normal indel error floor for germline/shared likelihood stability. |
| `src/solvus_core/bam_scanner.hpp` | `rep_snv_kappa[3]` | `15.0` | `EMPIRICAL` (`ACCEPTED`) | Retained fixed (fitting raised it to `~130` and added `+2` SNV FPs on `ffpe24_gz`, `+1` on `fd_chr20_full`). |
| `src/solvus_core/bam_scanner.hpp` | `pi_g_indel` | `0.08 * pi_germ_het` | `PHYSICAL` | Approximate human germline indel-to-SNV ratio (`~8%`) inside 3-component RT-BB MAP (`bam_scanner.hpp:1835`). |
| `src/solvus_core/bam_scanner.hpp` | 3-comp RT-BB shared prior | `BB(0.8, 3.0)` (`pi_sh` grid) | `EMPIRICAL` | Prevents shared germline/mapping indel hotspots from collapsing `kappa_ins`/`kappa_del` (`bam_scanner.hpp:219, 232`). |
| `src/solvus_core/bam_scanner.hpp` | `isize_median` clamp | `80`, `1500` | `PHYSICAL` | Short-read paired-end fragment-size median range (bp); `kIsizeBins = 500` x 4 bp. |
| `src/solvus_core/bam_scanner.hpp` | `isize_sigma` clamp | `15`, `400` | `PHYSICAL` | Short-read paired-end fragment-size MAD-SD range (bp). |
| `src/solvus_core/bam_scanner.hpp` | `isize_pad` clamp | `400`, `1500` | `INFRA/TILE` | Query padding (bp) around candidate breakpoints for discordant-pair extraction. |
| `src/solvus_core/bam_scanner.hpp` | `rb0_ind_frac` clamp | `0.5`, `1.0` | `PHYSICAL` | Fraction of callable autosomal sites in `rep_bin == 0`. |
| `src/solvus_core/bam_scanner.hpp` | `q_det` / `p_det_ind` clamp (indels) | `0.2`, `0.35`, `1.0` | `ACCEPTED` (`NUMERICAL`) | Ascertainment probability clamps retained for `pi_som_indel` EB update (`bam_scanner.hpp:4310, 4391`). |
| `src/solvus_core/bam_scanner.hpp` | `SA` SV thresholds | `>= 2` mols, `+-25 bp`, `max(600, 10*sigma)`, `mq >= 20/5` | `EMPIRICAL` (`ACCEPTED`, unswept) | Minimum split-read molecules (`:3567`), normal `SA` match tolerance (`:3666`), discordant FR upper span (`:3694`), tumor/normal MAPQ (`:3697`). |
| `src/solvus_core/bam_scanner.hpp` | `realign_bam` speed prefilter | `n_dp >= 15`, VAF `>= 0.20`, `t_alt >= 3`, `post < 1e-4` | `EMPIRICAL` (`ACCEPTED`, unswept) | Skips provably low-posterior dead sites while keeping low-normal-VAF germline/shared sites ahead of TiN EM (`:3796`). |
| `src/solvus_core/haplotype_realign.hpp` | `kMaxIndelLen`, `kMaxSvDelLen`, `kMinSvQueryUnique` | `250`, `2000`, `10` | `INFRA/TILE` | CIGAR/clip indel cap (bp), `SA` structural deletion cap (bp), and minimum unique query bases per split side. |
| `src/solvus_core/models.hpp` | `e_lo` (shared-OD null) | `1.0e-6` (`1e-06`) | `NUMERICAL` | Lower bound on effective per-read indel error rate inside the unified shared-overdispersion null. |

---


## 2D. New & Updated v0.4.0 Constants (Live Sweeps on Combined Nested Null)

| Constant | Location | Value | Class | Derivation / `0.5x / 1x / 2x` Sweep |
| --- | --- | --- | --- | --- |
| `kPmLo`, `kPmHi` | `src/solvus_core/ploidy_hmm.cpp:199,222` | `0.5`, `1.0 - 1.0e-12` | `DERIVED` (`EXEMPT`) | Folded major-allele fraction domain `[0.5, 1)` inside the exact `std::lgamma` LUT (`std::clamp`). |
| `kSwLo`, `kSwHi` | `src/solvus_core/ploidy_hmm.cpp:232` | `1.0e-12`, `0.5` | `DERIVED` (`EXEMPT`) | Phased-HMM switch-error probability domain `(0, 0.5]` (`0.5` = unphased independence; `std::clamp`). |
| `kLutMaxDepth`, `kLutMaxEntries` | `src/solvus_core/ploidy_hmm.cpp` | `4096`, `2_000_000` | `INFRA/TILE` (`EXEMPT`) | Exact `std::lgamma` LUT memory cap with direct `std::lgamma` fallback above (`2.7e-13` max rel err across depths up to `4,096`). |
| `_SIGMA_DELTA_LRR` | `python/solvus/ploidy.py` | `0.12` | `HARMLESS_FLAT` (`EMPIRICAL`) | Gaussian prior SD on symmetric global LRR offset `delta_lrr` (~8.7% depth shift, shared by `H0` and `H1`). Swept `0.06 / 0.12 / 0.24`: `0/10, 0/10, 0/10` FP on `sp=0.035` BAF-jitter null; identical `panel_100/50/20/mix_75` ploidy (`2.962/2.667/2.574/2.759` pre-microhap) and `0.0040/0.0040/0.0039` MAE. |
| `_DELTA_LRR_BOUND`, `_DELTA_COARSE_OFFSETS` | `python/solvus/ploidy.py` | `0.5`, `(-0.16..+0.16)` | `INFRA/TILE` (`EXEMPT`) | Bounded offset search window (`> 4 * _SIGMA_DELTA_LRR`) and 5-point coarse grid around sample depth center. |
| `_CONC_MIN` | `python/solvus/ploidy.py` | `15.0` (was `35.0`) | `HARMLESS_FLAT` (`EMPIRICAL`) | Lowered so pure/high-imbalance tumors reach interior MLE instead of clamping. Swept `7.5 / 15.0 / 30.0`: `0/10, 0/10, 0/10` FP on `sp=0.035` null; identical `panel_100/50/20/mix_75`. |
| `_SIGMA_P_CONC_GRID` | `python/solvus/ploidy.py` | `_SIGMA_P_GRID + (0.09, 0.16, 0.30)` | `HARMLESS_FLAT` (`EMPIRICAL`) | Extended segment-SD grid for hierarchical `(conc, sigma_p)` MLE (prevents sub-threshold imbalance from inflating overdispersion). Tail scale `0.5x / 1x / 2x`: identical `dll = +11.14 / +11.14 / +11.14` on DEV `50x 10%` mix. |
| `_BAF_P_GRID` | `python/solvus/ploidy.py` | `linspace(0.5, 0.998, 100)` | `INFRA/TILE` (`EXEMPT`, resolution-sensitive at borderline `10%`) | Quadrature grid for BAF log-likelihood table. At half resolution (`50` pts), borderline `spp50_panel_10` drops `10.08 -> 5.71` (`0` real nulls move); queued for adaptive quadrature in `v0.5.0`. |
| `_BAF_CONC_P_GRID` | `python/solvus/ploidy.py` | `linspace(0.5, 0.998, 40)` | `INFRA/TILE` (`EXEMPT`) | Quadrature grid for hierarchical `(conc, sigma_p)` MLE (`n=40` and `n=80` converge: `dll +11.14` vs `+10.81`). |
| `_SIGMA_P_GRID` (re-swept on nested null) | `python/solvus/ploidy.py` | `(0.0..0.055)` | `RESOLVED` in `v0.5.0` (replaced by golden-ratio dynamic `_sigma_p_grid_for_sample`; see Section 6) | Rebuilt `_BAF_KERNELS` across `0.5x / 1x / 2x`: `sp=0.035` null `0/20, 0/20, 0/20`; extreme `sp=0.10` null `15/20, 0/20, 0/20` (top `0.055` bounds absorbable segment-level BAF jitter; honestly reclassified from `INFRA/TILE`). |
| `_NULL_BIC_PARAMS` (re-swept on nested null) | `python/solvus/ploidy.py` | `5.0` | `HARMLESS_FLAT` | Conservative full-model BIC DOF penalty (`rho, psi, sigma_seg, sigma_p, conc`; note the strict nested difference `H1 \ H0` is 2 parameters `(rho, psi)`). Swept `2.5 / 5.0 / 10.0`: `0/20, 0/20, 0/20` on `sp=0.035` null (note prior audit observed `5/80` at `2.5` across wider jitter families). |
| `kMinMapq`, `kMinBq`, `kMinBlockDp`, `kMinLinks` | `src/solvus_core/bam_scanner.hpp` (`detail_microhap`) | `30`, `20`, `8`, `2` | `DERIVED` / `EXEMPT` | Reuses existing `n_clean_cnt` / het-SNP quality & depth floors; `kMinLinks = 2` requires `>= 2` concordant normal fragments with zero discordance to reject single-read/chimeric links. |
| `kMaxSpanBp`, `kSplitGapBp`, `kHardSpanBp` | `src/solvus_core/bam_scanner.hpp` (`detail_microhap`) | `2e6`, `1e4`, `8e6` | `INFRA/TILE` (`EXEMPT`) | Bounded-RAM window splitting for `collapse_microhaplotypes_htslib` (100% deterministic `1t == 4t`). |
| `kTileBp`, `kTileCarryPad`, `kMaxTileCacheBytes`, `kMaxRealignBucketReads`, `kInitRing`, `kInitP1Ring`, `kLgammaIntTableSize` | `src/solvus_core/{bam_scanner,math_utils}.hpp` | `8192`, `256`, `8 MiB`, `2048`, `16384`, `16384`, `16384` | `INFRA/TILE` (`EXEMPT`) | Tiled-streaming / cache / LUT sizing constants. Simultaneously scaled `0.5x / 2x`: **100% byte-identical** VCF, `segments.tsv`, and `summary.json` across `fd_chr20_10m`, `ctdna`, `large_indel`, and `sv_indel_300_1500`. |

**Removed in v0.4.0:** `b0 - 0.5` hard-BIC per-segment concentration gate and `conc_null` asymmetry (replaced by the outlier-robust hierarchical joint `(conc, sigma_p)` `H0` MLE at shared `conc`); `cand_modes[:8]` arbitrary candidate-mode cap before SNV ranking.
**Historical v0.4.0 note:** At `v0.4.0`/`v0.4.1`, `4` rows were open (`_SIGMA_P_GRID`, tumor-only `2500`, `kMinKappaSub`, `kMaxKappaSub`). Three (`_SIGMA_P_GRID`, `kMinKappaSub`, `kMaxKappaSub`) are **RESOLVED** in `v0.5.0`; `tumor-only 2500` moved from a hard-coded fallback to the log-normal hyperprior `kRtbbPriorKappa=2500` (`kRtbbPriorSigma=1.5`), which still moves tumor-only calls `131->142` and stays open; see Section 6 for the current `v0.5.0` open-cliff list (**`19`** known open in `v0.5.1` (`16` call-level + `3` cell-level; all `409` literal rows classified in `docs/c3_v051_literal_classification.tsv`)).

## 3. Advisory `gate_constant_inventory.py` Warnings (`0 FAIL`)

Running `gate_constant_inventory.py` returns **`fail: 0`** across no-base and `--base-ref 5631bcc1`, with `42` advisory `WARN` findings (`C3_ACCEPTED_CLIFF: 19, C3_EMPIRICAL_CONSTANT: 6, C3_MAGIC_CLAMP: 15, C3_UNDOCUMENTED_NAMED_CONSTANT: 2`; `0` `FAIL` across all base refs):
- `src/solvus_core/bindings.cpp` (1): `:134` `max(..., 0.001)` (switch-error/rate floor).
- `src/solvus_core/haplotype_realign.hpp` (3): `:22` `clamp(q, 2, 50)` (Phred table bounds); `:284` `max(..., -0.693)` (`-ln 2` log-likelihood bound).
- `src/solvus_core/models.hpp` (3): `:505` `clamp(rep_bin, 0, 3)` (4-bin array index); `:869` `clamp(..., 0.999999)` (posterior ceiling); `:881` `clamp(..., -1000000)` (finite log-BF floor).
- `src/solvus_core/ploidy_hmm.cpp` (13): `:65, 67, 125, 192, 261` `0.5` (folded major-allele frequency lower bound); `:192` `12` (max total CN clamp); `:197, 198, 199, 228, 248, 259` `0.001` (denominator/purity floor); `:261` `0.9999` (folded BAF ceiling).

## 4. Complete Clamp & Domain-Bound Registry (C3 Gate Inventory)

| File | Symbol / Context | Bounds | Class | Justification |
| --- | --- | --- | --- | --- |
| `src/solvus_core/bam_scanner.hpp` | `kMaxSamMapq` (MAPQ domain) | `0`, `254` | `PHYSICAL` | SAMv1 specification valid MAPQ range (`255` = missing) |
| `src/solvus_core/bam_scanner.hpp` | `kMaxPhredScore` (BQ clamp) | `0`, `60` | `PHYSICAL` | Standard Phred-scaled quality range (Q0..Q60) |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaSub`, `kMaxKappaSub` | `200`, `25000` | `RESOLVED` in `v0.5.0` (removed/replaced; see Section 6) | Lower/upper clamps on fitted `kappa_sub` (open in `KEPT_CLIFFS.md`, queued for `v0.5.0`; see Section 5) |
| `src/solvus_core/bam_scanner.hpp` | `kMinKappaN`, `kMaxKappaN` | `200`, `15000` | `NUMERICAL` | Normal-channel Beta-Binomial bounds (`0.6 * kMaxKappaSub`) |
| `src/solvus_core/bam_scanner.hpp` | `base_r`, `base_q3` floors | `3e-05`, `0.00003` | `NUMERICAL` | Prevents division by near-zero empirical base rate in read-end/BQ multiplier ratios |
| `src/solvus_core/bam_scanner.hpp` | `bq_err_mult` ratio bounds | `0.3`, `25` | `NUMERICAL` | Domain bounds for monotone Q-tier error multipliers (30..34, 35..39, >=40) |
| `src/solvus_core/bam_scanner.hpp` | `end_err_mult` ratio bounds | `1.0`, `20` | `NUMERICAL` | Domain bounds for monotone read-end error multipliers |
| `src/solvus_core/bam_scanner.hpp` | `eps_q20` per-alt rate bounds | `0.0002`, `0.05` | `NUMERICAL` | Q20..Q29 per-alt error-rate bounds (around Phred Q20 `0.01 / 3`) |
| `src/solvus_core/bam_scanner.hpp` | `eps_f1r2`, `eps_f2r1`, `eps_n` | `2.5e-05`, `0.0001`, `0.08` | `NUMERICAL` | Substitution error-rate domain bounds |
| `src/solvus_core/bam_scanner.hpp` | `boost1`, `boost2` orientation prior | `0.0001`, `7` | `NUMERICAL` | Bounded log-prior odds boost (`<= exp(7)`) for orientation-biased damage |
| `src/solvus_core/bam_scanner.hpp` | `rep_snv_mult`, `eps_ins`, `eps_del` | `0.0002`, `80`, `0.0001`, `0.25`, `0.3` | `NUMERICAL` | Repeat-stratified multiplier and indel error-rate domain bounds |
| `src/solvus_core/bam_scanner.hpp` | `eps_ss`, `eps_dup`, `ref_p` | `0.0001`, `0.0002`, `0.05`, `0.001`, `0.005`, `0.995` | `NUMERICAL` | Duplex/SS error-rate and EM feature-probability guards |
| `src/solvus_core/bam_scanner.hpp` | `pi_som` EB bounds | `1e-12`, `0.002` | `NUMERICAL` | Legacy `3e-07` floor removed in v0.4.1 (replaced by unfloored Jeffreys posterior mean with `1e-12` `log(0)` guard; `0.002` upper cap) |
| `src/solvus_core/bam_scanner.hpp` | `pi_art_*` EB bounds | `1e-07`, `5e-07`, `0.0002` | `NUMERICAL` | Artifact-channel prior bounds (`0.1` to `200` /Mb) |
| `src/solvus_core/bam_scanner.hpp` | `conc_v`, `kVafConcGrid` summary | `1.0`, `40`, `50` | `INFRA/TILE` | Moment-matched summary Beta concentration display bound (`kVafConcGrid.back() = 40`) |
| `src/solvus_core/bam_scanner.hpp` | `vaf_prior` legacy bounds | `0.01`, `0.015`, `0.4`, `0.7`, `0.8`, `0.85`, `12` | `INFRA/TILE` | Replaced in v0.3.0 by exact BMA over `kVafMuGrid x kVafConcGrid` |
| `src/solvus_core/bam_scanner.hpp` | `tin_fraction` EM bound | `0.0`, `0.25` | `CANONICAL` | Tumor-in-normal contamination range (`[0, 25%]`) |
| `src/solvus_core/bam_scanner.hpp` | `fit_2d` RT-BB grid bounds | `2e-06`, `0.01`, `150`, `40000` | `NUMERICAL` | Search box enclosing `[kMinKappaSub, kMaxKappaSub]` and `[2e-6, 1e-2]` |
| `src/solvus_core/bam_scanner.hpp` | `n_rtbb` depth bin range | `25`, `1000` | `INFRA/TILE` | Interior normal depth range for RT-BB histogram (`kRtbbBins = 24`) |
| `src/solvus_core/bam_scanner.hpp` | `kRtbbBins` clamp & `kMinCalChunkSites` | `23`, `1000` | `INFRA/TILE` | Array index safety (`kRtbbBins - 1`) and chunk eligibility |
| `src/solvus_core/haplotype_realign.hpp` | `realign_band_half` DP band | `10`, `64`, `12`, `260` | `INFRA/TILE` | Pre-existing v0.2.0 banded NW half-width bounds (`kMaxIndelLen + 10 = 260`) |
| `src/solvus_core/models.hpp` | `e_f1`, `e_f2`, `e_base`, `eff_e` | `2e-05`, `1.5e-05`, `0.0001`, `0.25`, `0.5` | `NUMERICAL` | Pre-existing v0.2.0 effective SNV error-rate domain bounds |
| `src/solvus_core/models.hpp` | `eq2_base`, `e_other`, `tin`, `kap_n` | `0.0002`, `0.05`, `0.0008`, `0.25`, `15`, `40`, `250`, `400` | `NUMERICAL` | Pre-existing v0.2.0 likelihood rate and concentration bounds |
| `src/solvus_core/models.hpp` | `bm`, `em`, `log_bf`, `exp` guards | `0.001`, `0.1`, `1000000`, `-700`, `700` | `NUMERICAL` | Pre-existing IEEE-754 exp/log/division overflow-underflow guards |


*Summary (historical v0.4.1):* Three prior `v0.4.1` cliffs (`_SIGMA_P_GRID`, `kMinKappaSub`, `kMaxKappaSub`) are **RESOLVED** in `v0.5.0`, while `tumor-only 2500` moved from a hard-coded fallback to the open hyperprior `kRtbbPriorKappa=2500` (`kRtbbPriorSigma=1.5`). See Section 6 for the current `v0.5.0` open count (**`19`** known open in `v0.5.1` (`16` call-level + `3` cell-level) — see Section 6) and exact gate output.

---

## 5. v0.4.1 4-Bound Binding-Regime Sweep & New Calibration Constants

`kMinKappaSub` and `kMaxKappaSub` were swept on both the 5-dataset core set (`fd_chr20_10m`, `ffpe24_gz`, `spp50_20`, `D_unmk_AvsB`, `b69_union_ffpe_vs_fresh`) and on **binding-regime inputs** where fitted `kappa_sub` sits on the clamp:

| Constant | File | Values Swept | Classification | Observed Effect |
| --- | --- | --- | --- | --- |
| `kMinKappaSub` | `src/solvus_core/bam_scanner.hpp` | `100 / 200 / 400` | `RESOLVED` in `v0.5.0` (removed/replaced; see Section 6) | 0 calls move on the 5 non-binding sets. On `COLO829BL chr22` 10x markdup null (binding): fitted `kappa_sub` is `150 / 200 / 400` (`150` is `fit_2d` box floor), false SNVs jump `2 / 5 / 14` (`7x`; indels `1 / 1 / 2`, `pi_som 1.03e-6 / 1.20e-6 / 3.13e-6`). Unfloored MAP queued for `v0.5.0`. |
| `kMaxKappaSub` | `src/solvus_core/bam_scanner.hpp` | `12500 / 25000 / 50000` | `RESOLVED` in `v0.5.0` (removed; see Section 6) | On `b4_nc_chr15` (binding): fitted `kappa_sub` is `12500 / 25000 / 28212.2`, SNV F1 `0.93582 (226/4) / 0.93582 (226/4) / 0.94021 (228/4)` (`+2` TP, `0` FP). On `fd_chr20` 40x null: `12500 / 25000 / 27515.6`, `0/0` FPs. On `fd10m`/`spp50_20`, `12500` drops `-1` and `-3` TP. Binomial-limit replacement queued for `v0.5.0`. |
| `pi_som` / `pi_som_indel` lower floor | `src/solvus_core/bam_scanner.hpp` | `0 / 1.5e-7 / 3.0e-7 / 6.0e-7` | **REMOVED** (`1.0e-12` `log(0)` guard only) | 0 change on all 3 dev tumor sets; on `b69_union_ffpe_vs_fresh`, FPs rise `0/0/0 -> 1/1/0 -> 3/3/0 -> 6/4/0`. Replaced by unfloored Jeffreys posterior mean. |
| `pi_som` / `pi_som_indel` upper cap | `src/solvus_core/bam_scanner.hpp` | `1e-3 / 2e-3 / 4e-3` | `HARMLESS_FLAT` | 0 calls moved across all 5 sets; flagged via `pi_som_at_cap` / `pi_som_indel_at_cap`. |
| `call_tdp_hist` bin cap (`511`) | `src/solvus_core/bam_scanner.hpp` | `511` vs. `65535` | `INFRA/NUMERICAL` | Histogram size 512 (`min(tdp_c, 511)`). Swept to `65535`: calls identical on 2000x ctDNA, traps, and `fd_chr20_10m` (`pi_som 2.268e-5 -> 2.266e-5`). |
| Fused-calibration switch (`kMaxCalChunks * 2 = 32`) | `src/solvus_core/bam_scanner.hpp` | `32` vs. forced non-fused | `INFRA/RUNTIME` | Pure runtime switch: byte-identical BAM output when forced onto non-fused `calibrate_chunk` on `fd_chr20_10m`, traps, and ctDNA; CRAM guarded via `itr->is_cram`. |

- **Gate scan (historical v0.4.1):** see Section 6 for `v0.5.1` (`0 FAIL`, `C3_ACCEPTED_CLIFF: 19`).
- **Historical v0.4.1 open rows:** 3 (`_SIGMA_P_GRID`, `kMinKappaSub`, `kMaxKappaSub`) are **RESOLVED** and `tumor-only 2500` moved to open hyperprior `kRtbbPriorKappa=2500`; see Section 6 for the 19 known open `v0.5.1` rows (down from 20 in `v0.5.0`).


---

## 6. v0.5.1 Complete Constant Audit & Open Cliffs (`19` known open; `409/409` TSV rows classified)

**Summary count (`v0.5.1`):** **`19` known open cliffs (`16` call-level, `3` cell-level)**, down from `20` in `v0.5.0` (`4` resolved in `v0.5.1`, `k_core = 0.40 * C` kept **OPEN** after dilution testing, `+3` newly identified in the active-regime unnamed-literal sweep). All `147` float-literal lines and `244` integer-literal lines (preserved byte-for-byte verbatim with the `line` column), plus `5` trivial `somatic.py` int lines, `2` `ploidy.py` tuple-unpack derived weights, and `11` new `v0.5.1`/floor rows are classified in **`docs/c3_v051_literal_classification.tsv`** (`409` data rows, `0` missing; breakdown: `{'REUSED_V040': 32, 'INFRA/TILE': 327, 'DERIVED': 14, 'RESOLVED_IN_V051': 3, 'HARMLESS_FLAT': 11, 'CLIFF/HEURISTIC': 9, 'UNREACHED_EXTREME_EDGE': 11, 'INFRA/DIAGNOSTIC': 2}`). Every `HARMLESS_FLAT` row cites a verified moving intermediate (VCF SHA or `chr10_bd`); unreached extreme-edge literals are labeled **`UNREACHED_EXTREME_EDGE`** (never `HARMLESS_FLAT`), and warning-only diagnostics are labeled **`INFRA/DIAGNOSTIC`** (zero effect on variant calls).

**Resolved in `v0.5.1` (`4` of `20` prior open cliffs closed; `k_core = 0.40 * C` stays OPEN):**
- `#1 str_t_max` / `end_t_max` (`4.0`, `bam_scanner.hpp`): uncapped to Binomial-limit sentinel `1e6` (`stmax_1e5 == stmax_1e7 == 1e6` bit-identical across 4 probes; `fd_10m 140/2->140/1`, `b4nc 237/5->237/3`, `ffpe24_gz 212/15->212/13`, `wholebam_ffpe_vs_fresh 3/0/0->0/0/0`).
- `#4 _TAU0_PRIOR_SD` (`0.022`, `sccnv.py`): replaced with Gelman's scale-free unit-SE Half-Normal prior `tau0 ~ N_+(0, median(sqrt(vs))^2)` (`0/38` nulls, `DCIS1 0.9982`, `TNBC1 0.9969`, `ATC1 0.9818`).
- `#8 pi_grid` & exponent `4.0` (`sccnv.py`): replaced with uniform `Beta(1, 1)` over `linspace(1/C, 1 - 1/C, C - 1)` (handles `> 55%` aneuploid genomes such as `DCIS1 15/22` and `TNBC1 14/22`).
- `#9 kPiGrid` (`bam_scanner.hpp`, paired `fit_rtbb_tumor_2d_bma`): replaced with exact continuous 1D golden-section profile-MLE over `log(pi_s) in [log(1e-10), log(1e-2)]` + `pi_s = 0` (`kPiCoarse = 33` + `16`-step golden-section; `lpi_wide [1e-11,1e-1]`, `lpi_narrow [1e-9,1e-3]`, and `kPiCoarse=65` all verified REACHED via moving VCF SHA on `b2_10_c21` with `0` PASS call changes; `b2_10_c21` recovers `0.4796 -> 0.5420`).

### 6a. Current `v0.5.1` Open Cliffs (`19` total: `16` call-level + `3` cell-level)

| # | Constant | File | Perturbation | Classification | Active-Regime Effect |
| ---: | --- | --- | --- | --- | --- |
| 1 | `kTubeConc` | `src/solvus_core/models.hpp` | `4.0 / 8.0 / 16.0` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: `tube_16` moves `fd10m 150->151` (`v0.5.0` AmpliSeq `255->256`). |
| 2 | `_WGD_HYPERDIPLOID_SPAN` | `python/solvus/ploidy.py` | `0.10 / 0.20 / 0.40` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: borderline `mix10_n1` crosses `2.30` (`+2.38/+2.25/+1.61`). |
| 3 | `kCovArtOdds` | `src/solvus_core/models.hpp:839` | `12 / 24 / 48` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: `12` FFPE cross-chem null `0->1`; `48` `5% 300x` `61->62` TP. |
| 4 | `k_core` fraction (`0.40 * C`) | `python/solvus/sccnv.py:261` | `0.25 / 0.40 / 0.50 / 0.60` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: `C // 2` flips `TNBC1` 13/22 chrs & `DCIS1` on -24 cells; `0.40 * C` restores `0/22` dilution flips on `DCIS1`/`TNBC1`/`ATC1` across `100/-24/85/50%`. |
| 5 | `_LRR_BOX_ALPHAS` | `python/solvus/ploidy.py:44` | `0.5x / 1x / 2x` `(0,2.5,5,10,25)` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: halved/doubled flips 1–2 low-purity samples. |
| 6 | `kSegJumpProb` | `src/solvus_core/bam_scanner.hpp` | `0.025 / 0.05 / 0.10` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only): AmpliSeq `109->176/93`; `24h FFPE` tumor `1->16/2`. |
| 7 | `l_w_het/hom/out` | `src/solvus_core/bam_scanner.hpp` | `0.65/0.30/0.05` (het halved/raised) | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only): `24h FFPE` tumor `1->34` (het halved) / `0`. |
| 8 | `base_lp` | `src/solvus_core/bam_scanner.hpp` | `-1 / -2 / -4` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only): AmpliSeq `109->118` at `-4`. |
| 9 | `kRtbbPriorSigma` | `src/solvus_core/bam_scanner.hpp` | `0.75 / 1.5 / 3.0` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level: `0.75` moves `10% chr21` `88/8->101/16`, tumor-only `131->170`; `3.0` moves `24h FFPE IL` `24->22`, tumor-only `131->142`. |
| 10 | `kRtbbPriorKappa` | `src/solvus_core/bam_scanner.hpp` | `1250 / 2500 / 5000` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (replaces fallback `2500`): `1250` & `5000` move tumor-only `131->142` (`kappa 2,662->3,734`). |
| 11 | `kGhetConc` | `src/solvus_core/models.hpp` | `35 / 70 / 140` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only): `140` moves `24h FFPE` tumor `1->134`, fresh normal `3->12`; `35` moves AmpliSeq `109->96`. |
| 12 | `kSymBafGrid` | `src/solvus_core/models.hpp` | even `0.05` steps | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only): even `0.05` grid moves AmpliSeq `109->143`. |
| 13 | TiN-pool artefact margin | `src/solvus_core/bam_scanner.hpp` | `2.0 / 4.0` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (paired): `4.0` moves paired AmpliSeq `269->270`. |
| 14 | `cap2 = 16 * MAD^2` | `python/solvus/sccnv.py` | `4 / 16 / 64` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Cell-level (0 chr changes): `ATC1` `0.9823->0.9818`, `DCIS1` `0.9982->0.9977`. |
| 15 | `min_v = 0.25 * MAD^2` | `python/solvus/sccnv.py` | `0.0625 / 0.25 / 1.0` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Cell-level (0 chr changes): `1.0` moves planted TPR `0.950->0.942`, FPR `0.040->0.026`. |
| 16 | stabiliser `(x+0.1)/1.1` | `python/solvus/sccnv.py` | `0.02 / 0.1 / 0.5` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Cell-level (0 chr changes): `DCIS1` `0.9982->0.9977`, FPR `0.046`. |
| 17 | `log_pg_t = -25.0` | `src/solvus_core/bam_scanner.hpp` | `-12.5 / -25.0 / -50.0` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (newly swept `c3_sweep_all`): `-12.5` moves `b2_10_c21` `146/2->150/2`; `-50.0` SHA-only (`0` call changes). |
| 18 | `to_max_nom_dp` (`25.0 / 2.5x / 30.0`) | `src/solvus_core/bam_scanner.hpp` | `0.5x / 1x / 2x` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (tumor-only, newly swept): `amp_to 115/7->96/5 (0.5x) / 123/7 (2x)`, `fd30_to 126/18->115/10 / 131/18`, `ff24_to 1/0->0/0`. |
| 19 | `sccnv` `|mu| >= 0.08` | `python/solvus/sccnv.py` | `0.04 / 0.08 / 0.16` | `CLIFF/HEURISTIC` (`ACCEPTED` for v0.5.1; open in `KEPT_CLIFFS.md`, queued `v0.6.0`) | Call-level (newly swept): `DCIS1 17/15/13`, `TNBC1 19/14/13`, `ATC1 8/8/7` (`0/11` nulls at all three; `max null post = 0.0044`). |

**`v0.5.1` active-regime `HARMLESS_FLAT` (verified moving intermediate, `0` call changes), `DERIVED`, `UNREACHED_EXTREME_EDGE`, & `INFRA/DIAGNOSTIC`:**
- **`HARMLESS_FLAT` (all in `c3_sweep_all.json` / `c3_sweep_extra.json`, moving VCF SHA or `chr10_bd`):** `str_pseudo (dx+10)/(dn+20)` (`amp_p` SHA moved), `w_site dm/(dm+5.0)` (`5` probes SHA moved), `rho_def 0.2` (`5` probes SHA moved), `sh_abs_pseudo 0.02` (`4` probes SHA moved), `tin_talt 0.08*t_dp` (`amp_p` SHA moved), `tin_nalt 0.15*n_dp` (`amp_p` SHA moved), `dgate_50` (`chr10_bd 0.08586->0.0` at `100`), `lpi_lo/lpi_hi/kPiCoarse=33` (`[1e-11,1e-1]`, `[1e-9,1e-3]`, `65` — `b2_10_c21` SHA moved).
- **`UNREACHED_EXTREME_EDGE` (NOT `HARMLESS_FLAT`; exact input set tested):** `p_gh=0.50 / p_gm=0.25` (0/8 probes; triggers only on `--germline-vcf` lacking `AF`), `pl_cap=6.0` (0/1 probe on triploid `p20`; triggers only at `psi>4.7`), `str_fl=0.05` (0/8 probes), `shabs_hi=2.0e-4` (0/8 probes; reused `v0.4.0` ceiling), `sccnv` `int(mk.sum())>=5` (`pbmc3k_semisyn_cna` has 100 sites/chr), `sccnv bd>=0.04` (cnLOH `pa<0.50` on tested fixture), `sccnv` `mr>0.02`, `quantile 0.92`, `thr>1.5`, `0.9/0.05` (0/3 GSE148673 & 0/1 sparse 5% fixture moved `lfc_sum`).
- **`DERIVED` (`v0.5.1`):** `_LOG_HALF = -math.log(2.0)` (`ploidy.py`, exact equal 2-class prior in `_class_log_weights`), `inv_phi = 0.6180339887498949` (`bam_scanner.hpp`, exact inverse golden ratio), `Beta(1, 1)` uniform `pi_cna`, `tau0 ~ N_+(0, median(sqrt(vs))^2)`, `assert _LRR_T_DF == 4.0`.
- **`INFRA/DIAGNOSTIC` (warning-only, zero effect on variant/CNV/ploidy calls):** `possible_sample_swap_or_contamination` (`_n_pass_chrs >= 2`, `_n_pass_snv >= 100`, `hom_frac >= 0.40` at `VAF >= 0.85`; hand-set between HCC1395 WGS `30.7%` and `SRR5318215` `45.4%`) and `low_informative_het_snps` (`het_seg.size < 50`, reusing existing `run_cnv` guard).

### 6b. Swept & Flat (`HARMLESS_FLAT`), Derived, and Numerical Quadrature Grids (`INFRA/TILE`)

| Constant / Grid | File | Swept values | Class | Observed behavior |
| --- | --- | --- | --- | --- |
| `kKappaSearchLo`, `kKappaSearchHi` | `bam_scanner.hpp` | `5/10/20`, `1e7/1e8/1e9` | `HARMLESS_FLAT` | Bit-identical on `fd10m`, `b4nc`, `ffpe_null`, `amp`. |
| `str_t_min`, `end_t_min` | `bam_scanner.hpp` | `0.05..0.50` | `HARMLESS_FLAT` | Never hit on AmpliSeq (`str_t=0.774, end_t=0.647`). |
| `pe0 = {0.0625, 0.1125, 0.825}` | `bam_scanner.hpp:3602` | `base`, `unif`, `sharp` | `HARMLESS_FLAT` | `fd_10m` VCF SHA changes under `sharp` (`00affa4dbbea->3d3aa69daf43`, proving reached), 0 PASS calls move (`159/159`, `amp 269/269`, `b2_10 98/98`, `tiny_2kb 0/0`). |
| `UpperObs` 10-nat gate | `bam_scanner.hpp:8217` | `5 / 10 / 20` / deleted | `HARMLESS_FLAT` | 0 calls move across 12 probes incl. 10x/4x; deleting it is VCF byte-identical. |
| TiN-pool evidence margin `> 18.0` | `bam_scanner.hpp` | `9 / 18 / 36` | `HARMLESS_FLAT` | 0 calls move across 7 paired inputs incl. traps with TiN. |
| `cn_modes[:3]`, `p_half >= 1.25` | `ploidy.py` | `1/3/6`, `1.0/1.25/1.5` | `HARMLESS_FLAT` | 0 calls move across 15 panels (`|delta_dll| <= 0.01`). |
| `local t/n` depth shrinkage `20` | `bam_scanner.hpp:8093` | `2 / 20 / 200` | `HARMLESS_FLAT` | 0 calls move across paired tests. |
| `_SIGMA_P_HI_MULT` | `ploidy.py` | `1.0 / 2.0 / 4.0` | `HARMLESS_FLAT` | `0/240` synthetic nulls (`max_dll = -6.92`). |
| `_PSI_GRID_MIN/MAX` (`1.40/4.70`), `_LOG_W*` | `ploidy.py` | default | `DERIVED` | Equal 3-class priors `-log(3)`, `log(2/3)`; flat on all nulls and `>=20%` panels (per-ploidy normalization queued `v0.5.1`). |
| `sccnv` `prior_lo`, `q_frac`, sample prior, upper `pi_grid` | `sccnv.py` | `0.15/0.85`, `0.1/0.9` | `HARMLESS_FLAT` | Flat across cohort & null checks. |
| `_NULL_LOG_BF_THRESH` (`log(10)`) | `ploidy.py` | `log(3)/log(10)/log(100)` | `DERIVED` | Kass-Raftery strong-evidence Bayes factor; `0/960` synthetic nulls even at `log(3)` (`max=-1.74`). |
| `kVafQGrid` `{0.25,0.50,0.75,1.00}` | `models.hpp` | canonical | `DERIVED` | 4-point uniform quadrature over `q ~ Uniform(0,1)` (plus `m=0, q=0`). |
| `kKapSteps = 12` (grid) | `bam_scanner.hpp:3545` | `6 / 12 / 24` | `INFRA/TILE` | Numerical discretization: `6` shifts `10% chr21` `98->96`; `24` byte-identical on all 7 paired inputs (converged upward). |
| `psi` / `rho` grid `(23, 32)` | `ploidy.py` | `(45, 69)` | `INFRA/TILE` | Numerical quadrature grid: 0 nulls move; 1–3 of 6 borderline 5–10% replicates flip (finer grid queued `v0.5.1`). |
| `sig_g` grid (`10` pts) | `ploidy.py:922` | `5 / 10 / 20` | `INFRA/TILE` | Numerical quadrature grid: 0 nulls move; 1 `8%` rep flips, `10% 30x s102` ploidy `1.52->2.65`. |
| `_SIGMA_SEG_GRID` (`36` + `0.0`) | `ploidy.py:42` | `18 / 36 / 72` | `INFRA/TILE` | Numerical quadrature grid: 0 nulls move; `5% 50x` ploidy `3.02->2.30` at `72`, `20%` panel `2.556->2.722`. |

### 6c. Single-Cell Call-Rule Decision Thresholds (Unswept)

In `v0.5.0`, `python/solvus/sccnv.py:586-594` changed the chromosome-level call rule from `pe >= 0.95` / `pa >= 0.95` (v0.4.1) to the plain maximum-posterior rule **`pe >= 0.50`** / **`pa >= 0.50`** under the rebuilt quadrature posteriors (`0/30` null false calls). The three effect-size floors remain unswept decision thresholds queued for `v0.5.1`:

| Threshold | File | v0.4.1 -> v0.5.0 | Class | Notes |
| --- | --- | --- | --- | --- |
| `pe`, `pa` posterior cutoff | `python/solvus/sccnv.py:586-588` | `0.95 -> 0.50` | `DERIVED` (unswept) | Plain MAP (`>= 0.50`) rule for rebuilt posteriors; `0` false calls on all 45+ nulls. |
| `abs(mu)` expression floor | `python/solvus/sccnv.py:586` | `0.08` (unchanged) | `UNSWEPT` (deferred `v0.5.1`) | Minimum `|log2_fc|` for expression-driven gain/loss call. |
| `bd` allele floor | `python/solvus/sccnv.py:588` | `0.04` (unchanged) | `UNSWEPT` (deferred `v0.5.1`) | Minimum folded-BAF deviation for allele-driven CN-LOH call. |
| `abs(mu)` secondary floor | `python/solvus/sccnv.py:589-592` | `0.12` (unchanged) | `UNSWEPT` (shadowed; deferred `v0.5.1`) | Nested under `elif pa >= 0.50` checking `pe >= 0.50 and abs(mu) >= 0.12`, which is shadowed by line 586 (`pe >= 0.50 and abs(mu) >= 0.08`); queued for cleanup in `v0.5.1`. |

### 6d. Complete Programmatic Named-Constant List & Incomplete Unnamed-Literal Archive

- **Infrastructure row added (`kEmitPostMin`):** `inline constexpr double kEmitPostMin = 0.05` (`src/solvus_core/bam_scanner.hpp:4536`, `INFRA/TILE`) — matches the existing `py_scan_somatic_htslib` emission cutoff (`post >= 0.05`) for inline Tier-0 pruning.
- **All `43` unique C++ `constexpr` names added in `src/` (`47` total lines across `fa1eca92..HEAD`):** `B`, `C`, `K3`, `codes`, `kBetaShapeLo`, `kCovArtOdds`, `kDefBatchMax`, `kDiagUnmarkedDupRate`, `kEmitPostMin`, `kGhetConc`, `kIntMax`, `kKapSteps`, `kKappaBinomial`, `kKappaSearchHi`, `kKappaSearchLo`, `kLogTiny`, `kMuStart`, `kNoIdx`, `kNumBaseModels`, `kNumConc`, `kNumF`, `kNumMu`, `kNumQ`, `kNumSymBaf`, `kNumU16`, `kNumVafModels`, `kPiArtLo`, `kPiArtShLo`, `kPiGrid`, `kPiSomHi`, `kPowHalf`, `kRtbbTumorBins`, `kRtbbTumorCells`, `kSegJumpProb`, `kSymBafGrid`, `kTailSwitch`, `kTinyP`, `kTubeConc`, `kVafConcGrid`, `kVafMuGrid`, `kVafPriorInfo`, `kVafQGrid`, `pe0`.
- **All `23` unique Python module-level `_UPPER` names added in `python/` (`23` total lines across `fa1eca92..HEAD`):** `_BAF_CONC_P_LOG_W`, `_BAF_P_LOG_W`, `_BAF_P_SPAN`, `_BAF_P_STEP`, `_EPS`, `_HALF_LRR_DF1`, `_LOG2_SINGLE_GAIN`, `_LOG_W0X`, `_LOG_W2X`, `_LOG_W2X_POST`, `_LOG_W2X_PURE`, `_LRR_BOX_ALPHAS`, `_LRR_BOX_LOG_W`, `_LRR_SIG_SEG_GRID`, `_NULL_LOG_BF_THRESH`, `_PSI_GRID_MAX`, `_PSI_GRID_MIN`, `_SIGMA_P_CONC_GRID`, `_SIGMA_P_HI_MULT`, `_SIGMA_P_LOG_STEP`, `_SIGMA_SEG_GRID`, `_TAU0_PRIOR_SD`, `_WGD_HYPERDIPLOID_SPAN`.
- **Complete `v0.5.1` unnamed-literal classification (`409` data rows, `0` missing):** Full line-by-line classification of all `147` float-literal lines and `244` integer-literal lines (preserved verbatim with `line` column) plus `18` extra/v0.5.1 rows is shipped in [`docs/c3_v051_literal_classification.tsv`](docs/c3_v051_literal_classification.tsv) (legacy raw v0.5.0 dumps remain archived below):
  - [`docs/c3_v050_float_literals.tsv`](docs/c3_v050_float_literals.tsv): **`147`** data rows (+1 header) — added lines in the 5 model files carrying non-trivial floating-point literals not verbatim in `v0.4.1` and not matching an already-listed named constant.
  - [`docs/c3_v050_int_literals.tsv`](docs/c3_v050_int_literals.tsv): **`244`** data rows (+1 header) — added non-comment lines in the 5 model files carrying integer literals `>= 3` not verbatim in `v0.4.1`.
  - Notable distinct new model literals inside those dumps (to be swept in `v0.5.1`): strand prior pseudo-count `(dx + 10.0) / (dn + 20.0)` with floor `0.05`, site weight `dm / (dm + 5.0)`, and default correlation `0.2` (`bam_scanner.hpp:3589-3617`); `pe0` shrinkage `20.0` and floor `0.01` (`:3607`); TiN site gate `t_alt >= 0.08 * t_dp` (`:4680`); tumor-only depth ceiling `25` / `2.5x` / `30` (`:4626, :7809`); `log_pg_t = -25` (`:4084`); `H_shared_abs` pseudo-count `0.02` with clamp `[1e-8, 2e-4]` (`:8580`); `p_gh = 0.50` / `p_gm = 0.25` (`:8154`); `sccnv.py` gene filter `0.02` (`:372`), init quantile `0.92` & `thr > 1.5` (`:169`), depth gate `50` (`:434`); `ploidy.py` refinement ceiling `6.0` (`:1773`), folded-BAF warp `0.498` / `1.5` (`:30`), BAF quadrature sizes `200`/`100`, `inv_pdet` clip `12.0` (`:1193`); reused `12.0`/`0.5` directional priors and `t_alt + 0.5` NegBin offset; plus `somatic.py` fallback defaults `800.0`, `5e-4`, and `0.002`.

- **Gate scan (`v0.5.1`):** `0 FAIL`, `42 WARN` (`C3_ACCEPTED_CLIFF: 19, C3_EMPIRICAL_CONSTANT: 6, C3_MAGIC_CLAMP: 15, C3_UNDOCUMENTED_NAMED_CONSTANT: 2`) — exact count matching `gate_constant_inventory.py` on no-base and `--base-ref 5631bcc1` (`kPiCoarse = 33` now has an inline justification comment).
