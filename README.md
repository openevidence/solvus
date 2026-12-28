# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs, indels of 1–900 bp (plus unsplit intra-read structural deletions up to 2,000 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One C++20/Python engine exposes no tuning knobs or mode switches across WGS, exomes, panels, FFPE, dilute mixtures, duplex ctDNA, tumor-only, and single-cell counts. It adapts internally for UMI/duplex tags, calibration chunking (<=2 Mb, >=3 chunks), and GC correction (>=25 bins); see [METHOD.md](METHOD.md) and [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks (v0.4.0 baseline)](figures/fig1_somatic_benchmarks.png)

*Figure 1 plots v0.4.0 baseline values; see the updated v0.14.0, v0.13.0, v0.12.0, v0.11.0, v0.10.0, v0.9.0, v0.8.1, and v0.8.0 tables below.*

## What's new in 0.14.0

Version 0.14.0 introduces a place- and library-level somatic gap-spread law (`gap_spread.hpp`, `gap_model.hpp`, `gap_laws.hpp`), reversible sub-GiB pending-window and single-coordinate site-projection streaming (`gap_reads.hpp`, `bam_scanner.hpp`, `noise_reads.hpp`), reproducible multi-thread tie resolution via new strict tie-breaking orders (`seq` per-site order in `gap_model.hpp::how_uneven::seen` and arrival-independent `Pending` pre-sort in `gap_reads.hpp`), and a 49-point profile MAP grid search over mixing weight `a` with boundary-repelling `+0.5 * log(a * (1 - a))` prior (`Beta(1/2, 1/2)` on the log-odds scale) for indel allele-fraction shares (`Model::whose_shares` in `gap_model.hpp`). Every single paired benchmark (`25 / 25`) reduces peak host memory (up to `2.51x` leaner; `22 / 25` runs stay under `1 GiB`, up from `7 / 25` in `0.13.0`, including `19 / 20` core 16-thread benchmarks), all `41 / 41` test files (`306 / 306` tests, `0` skips) pass from the unpacked source distribution (`11 / 16 -> 16 / 16` checks passed across the 4 new/extended suites: `5` checks that failed on `0.13.0` now pass, while `9` of the `14` plus both new guard tests already passed on `0.13.0`), and PASS calls are verified identical across `16`, `16`, and `7` threads on `HG008 PacBio HiFi full chr20`, across `1` vs `4` threads in long-read simulation, and across lossless BGZF recompression (`level=1` vs `level=9`).

![SOLVUS v0.14.0 benchmarks](figures/fig8_v014_benchmarks.png)

All paired `0.13.0 -> 0.14.0` timings and peak memory below are warm-cache symmetric `AB / BA` means on identical 16-thread CPU hardware (`c3d-highcpu-16`, `24 GiB` RAM). Note that `HG008 ONT full chr19` scores every truth allele (`122` SNVs / `183` indels), whereas the other `HG008` rows score tumor-only alleles.

| Benchmark (same-machine 16-thread AB/BA paired) | 0.13.0 SNV F1 | 0.14.0 SNV F1 | 0.13.0 Indel F1 | 0.14.0 Indel F1 | Paired wall (16t) | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| HG008 ONT full chr20 | 0.8909 | 0.8909 | 0.1830 | 0.2041 | 177.8 -> 233.9 s (0.76x) | 1818 -> 1062 MiB |
| HG008 ONT full chr19 (all truth alleles) | 0.8384 | 0.8297 | 0.0591 | 0.0469 | 103.5 -> 111.3 s (0.93x) | 1328 -> 727 MiB |
| HG008 ONT 15 Mb | 0.9268 | 0.9268 | 0.3721 | 0.3556 | 20.8 -> 31.0 s (0.67x) | 1022 -> 857 MiB |
| HG008 PacBio HiFi 15 Mb | 0.9647 | 0.9647 | 0.9231 | 0.9259 | 18.4 -> 23.4 s (0.79x) | 860 -> 597 MiB |
| HG008 PacBio HiFi full chr20 | 0.9837 | 0.9837 | 0.8465 | 0.8560 | 160.1 -> 168.7 s (0.95x) | 1756 -> 933 MiB |
| HG008 PacBio HiFi full chr19 | 0.9817 | 0.9817 | 0.8263 | 0.8288 | 48.0 -> 59.1 s (0.81x) | 1214 -> 674 MiB |
| HG008 Illumina full chr20 | 0.9835 | 0.9835 | 0.8880 | 0.8807 | 137.8 -> 141.9 s (0.97x) | 2347 -> 937 MiB |
| HCC1395 PacBio HiFi chr20 | 0.8468 | 0.8472 | 0.3842 | 0.3677 | 125.2 -> 134.6 s (0.93x) | 1187 -> 705 MiB |
| COLO829 PacBio HiFi chr20 | 0.8985 | 0.8976 | 0.1101 | 0.1129 | 207.1 -> 237.6 s (0.87x) | 1987 -> 1210 MiB |
| COLO829 ONT sup chr20 | 0.9078 | 0.9078 | 0.1639 | 0.1714 | 314.6 -> 374.1 s (0.84x) | 2710 -> 1466 MiB |
| SEQC2 WGS chr16 (Illumina) | 0.8581 | 0.8581 | 0.6197 | 0.5833 | 108.7 -> 106.7 s (1.02x) | 1588 -> 864 MiB |
| SEQC2 WES (Illumina) | 0.9040 | 0.9040 | 0.7767 | 0.8542 | 52.5 -> 57.5 s (0.91x) | 662 -> 594 MiB |
| SEQC2 FFPE 24h (Illumina) | 0.7295 | 0.7295 | 0.5895 | 0.5934 | 76.9 -> 83.7 s (0.92x) | 930 -> 722 MiB |
| SEQC2 AmpliSeq (Illumina) | 0.9788 | 0.9788 | 0.8649 | 0.9375 | 23.2 -> 26.5 s (0.88x) | 679 -> 636 MiB |
| COLO829 chr20 (Illumina) | 0.9096 | 0.9096 | 0.2333 | 0.2500 | 110.6 -> 121.6 s (0.91x) | 1458 -> 844 MiB |
| COLO829 chr22 (Illumina) | 0.8205 | 0.8205 | 0.3000 | 0.2105 | 73.5 -> 82.0 s (0.90x) | 1220 -> 671 MiB |
| COLO829 chr20 (25% tumor-file retention; 54.4% tumor reads, reused normal) | 0.9045 | 0.9045 | 0.3448 | 0.3077 | 84.8 -> 81.2 s (1.04x) | 990 -> 693 MiB |
| GIAB ctDNA 1% VAF | 0.5024 | 0.5024 | 0.4129 | 0.4053 | 30.3 -> 32.2 s (0.94x) | 1745 -> 820 MiB |
| GIAB ctDNA 2% VAF | 0.8251 | 0.8251 | 0.6568 | 0.6689 | 28.0 -> 29.1 s (0.96x) | 1750 -> 814 MiB |
| GIAB ctDNA 5% VAF | 0.9831 | 0.9831 | 0.8365 | 0.8412 | 35.9 -> 39.1 s (0.92x) | 1757 -> 821 MiB |
| GIAB ctDNA 10% VAF | 0.9947 | 0.9947 | 0.8574 | 0.8624 | 32.1 -> 35.4 s (0.91x) | 1761 -> 825 MiB |
| **Open 11-dataset Illumina mean** | **0.8555** | **0.8555** | **0.5902** | **0.5922** | **656.5 -> 694.9 s (0.94x)** | — |

- **Multi-chromosome CNV (`COLO829`, 22 autosomes):** Purity (`0.99491`) and ploidy (`3.24454`, `is_wgd = True`) match `0.13.0` exactly, while peak host memory drops `1.94x` (`1,177 -> 606 MiB`; wall `44.3 -> 52.7 s`).
- **Null calibration, determinism & BGZF invariance:** All `21 / 21` normal-vs-normal controls — `12` open normal-vs-normal runs, `69 Mb` FFPE-vs-fresh target file in both orders (`2`), unbedded `SEQC2 WES` normal-vs-normal in both orders (`2`), clinical cross-prep WGS-normal vs FFPE-normal on `chr16` (`69 Mb` target intersection) in both orders (`2`, live `0.13.0` baseline `0` -> `0` FPs), `HG008 HiFi` duodenum vs pancreas in both orders (`2`), and `COLO829BL` ONT A vs B (`1`) — emit `0 SNV / 0 IND / 0 SV`. On `HG008 PacBio HiFi full chr20` (`GRCh38.d1.vd1.fa`), PASS calls are verified identical across `16`-thread run 1, `16`-thread run 2, and `7`-thread runs (`265` SNVs, `208` indels, `1` SV, curing `0.13.0`'s 1-call `16`-thread tie-order flip). Lossless BGZF recompression (`level=1` vs `level=9`) of the `HG008 HiFi chr19` tumor BAM against `hg38.fa` yields bit-identical PASS calls (`125` SNVs, `158` indels, `1` SV).
- **Memory & runtime profile:** Peak host memory drops in **`25 of 25`** paired runs (`0` rise, `0` level), with **`22 / 25`** runs staying under `1 GiB` (up from `7 / 25` in `0.13.0`, including `19 / 20` core 16-thread benchmarks; largest reductions: `HG008 Illumina chr20`, `2,347 -> 937 MiB` [`-1,410 MiB`, `2.51x`]; `COLO829 ONT chr20`, `2,710 -> 1,466 MiB` [`-1,245 MiB`]; `GIAB ctDNA 1–10%`, `~1,750 -> ~820 MiB` [`2.14x`]; `HG008 HiFi chr20`, `1,756 -> 933 MiB` [`-823 MiB`]; `SEQC2 chr16`, `1,588 -> 864 MiB` [`-723 MiB`]). Runtime is `0.88x` total across all 25 paired runs (`2,179 -> 2,467 s`; range `0.67x` to `1.04x`, `23 / 25` slower, `5` runs below `0.80x`, `HG008 ONT 15 Mb` `49%` slower [`20.8 -> 31.0 s`]; only `COLO829 chr20 25%` [`1.04x`] is faster in both AB/BA run orders, while `SEQC2 WGS chr16` [`1.02x` mean] disagreed across run orders: `108.0 -> 108.6 s` vs `109.5 -> 104.7 s`; `20` core runs `1,293.1 -> 1,446.8 s` [`0.89x`], `5` extra long-read runs `885.9 -> 1,020.6 s` [`0.87x`]).
- **Honest trade-offs:** Indel F1 rises on `13 / 21` sets (up to `+7.75 pp` on `SEQC2 WES` and `+7.26 pp` on `SEQC2 AmpliSeq`) and falls on `8 / 21` (largest dip `-8.95 pp` on `COLO829 chr22`, `0` lost and `+17` extra calls; without `SEQC2 WES` and `SEQC2 AmpliSeq`, the remaining `9` Illumina sets average `-1.42 pp`; false-call counts rise on `15 / 21` sets and fall on `5`, dropping on `SEQC2 WES -8`, `HG008 ONT chr20 -7`, `SEQC2 AmpliSeq -4`, `SEQC2 FFPE -3`, and `GIAB ctDNA 1% -3`). Per-dataset dips: `HG008 ONT full chr19 (all truth alleles)` SNV (`0.8384 -> 0.8297`, `-0.87 pp`), `HG008 ONT full chr19 (all truth alleles)` indel (`0.0591 -> 0.0469`, `-1.22 pp`), `HG008 ONT 15 Mb` indel (`0.3721 -> 0.3556`, `-1.65 pp`), `HG008 Illumina full chr20` indel (`0.8880 -> 0.8807`, `-0.73 pp`), `HCC1395 PacBio HiFi chr20` indel (`0.3842 -> 0.3677`, `-1.65 pp`), `COLO829 PacBio HiFi chr20` SNV (`0.8985 -> 0.8976`, `-0.09 pp`), `SEQC2 WGS chr16 (Illumina)` indel (`0.6197 -> 0.5833`, `-3.64 pp`), `COLO829 chr22 (Illumina)` indel (`0.3000 -> 0.2105`, `-8.95 pp`), `COLO829 chr20 (25% tumor-file retention; 54.4% tumor reads, reused normal)` indel (`0.3448 -> 0.3077`, `-3.71 pp`), `GIAB ctDNA 1% VAF` indel (`0.4129 -> 0.4053`, `-0.76 pp`).

## What's new in 0.13.0

Version 0.13.0 hardens statistical calibration and SAMv1/BAM compliance across the entire caller: per-site low-VAF somatic depth calibration (`NoiseField`), `8`-tile spatial error dispersion (`bam_scanner.hpp`), unified `QUAL='*'` Q30 base-quality handling across both SNV and indel engines, indel-learned allele-fraction shares (`gap_model.hpp`), uneven-noise CNV / Beta-Binomial BAF-overdispersed ploidy / per-cell overdispersed scCNV ARD (`ploidy.py`, `sccnv.py`), germline carried-base error lookup curing formalin deamination false SNVs on planted-variant BAMs (`2` false SNVs -> `0`; `1` failed / `2` passed on `0.12.0` -> `3 / 3` passed on `0.13.0`), lazy SAMv1 `'='` sequence resolution, odd-length BAM padding nibble masking, `QNAME='*'` per-record cursors, `>= 65,536` insertion-string diversity indexing, and bounded normal-gap ring-buffer traversal. Across `9` regression test suites (`7` new + `2` extended test files, `63` total checks), all `9` suites fail on `0.12.0` (`39` failures) and pass `63 / 63` on `0.13.0` (`38 / 38` test files, `293` tests pass with `0` skips).

![SOLVUS v0.13.0 benchmarks](figures/fig7_v013_benchmarks.png)

All paired `0.12.0 -> 0.13.0` timings and peak memory below are warm-cache symmetric `AB / BA` means on identical 16-thread CPU hardware (`c3d-highcpu-16`, `24 GiB` RAM). Note that `HG008 ONT full chr19` scores every truth allele (`122` SNVs / `183` indels), whereas the other `HG008` rows score tumor-only alleles.

| Benchmark (same-machine 16-thread AB/BA paired) | 0.12.0 SNV F1 | 0.13.0 SNV F1 | 0.12.0 Indel F1 | 0.13.0 Indel F1 | Paired wall (16t) | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| HG008 ONT full chr20 | 0.8950 | 0.8909 | 0.1863 | 0.1830 | 197.1 -> 177.5 s (1.11x) | 1848 -> 1814 MiB |
| HG008 ONT full chr19 (all truth alleles) | 0.8297 | 0.8384 | 0.0508 | 0.0591 | 79.7 -> 97.5 s (0.82x) | 1350 -> 1328 MiB |
| HG008 ONT 15 Mb | 0.9268 | 0.9268 | 0.3810 | 0.3721 | 19.6 -> 19.7 s (0.99x) | 1018 -> 1016 MiB |
| HG008 PacBio HiFi 15 Mb | 0.9647 | 0.9647 | 0.9020 | 0.9231 | 17.3 -> 18.5 s (0.93x) | 876 -> 861 MiB |
| HG008 PacBio HiFi full chr20 | 0.9814 | 0.9837 | 0.8430 | 0.8465 | 130.1 -> 153.2 s (0.85x) | 1768 -> 1768 MiB |
| HG008 PacBio HiFi full chr19 | 0.9817 | 0.9817 | 0.8241 | 0.8263 | 47.3 -> 46.4 s (1.02x) | 1226 -> 1211 MiB |
| HG008 Illumina full chr20 | 0.9835 | 0.9835 | 0.8880 | 0.8880 | 124.9 -> 137.9 s (0.91x) | 2378 -> 2358 MiB |
| HCC1395 PacBio HiFi chr20 | 0.8524 | 0.8468 | 0.3900 | 0.3842 | 107.4 -> 125.3 s (0.86x) | 1211 -> 1192 MiB |
| COLO829 PacBio HiFi chr20 | 0.8972 | 0.8985 | 0.1091 | 0.1101 | 207.2 -> 207.2 s (1.00x) | 2048 -> 1956 MiB |
| COLO829 ONT sup chr20 | 0.9083 | 0.9078 | 0.1639 | 0.1639 | 307.4 -> 314.8 s (0.98x) | 2720 -> 2695 MiB |
| SEQC2 WGS chr16 (Illumina) | 0.8573 | 0.8581 | 0.6027 | 0.6197 | 96.2 -> 105.4 s (0.91x) | 1505 -> 1586 MiB |
| SEQC2 WES (Illumina) | 0.9045 | 0.9040 | 0.7692 | 0.7767 | 52.3 -> 52.5 s (1.00x) | 655 -> 660 MiB |
| SEQC2 FFPE 24h (Illumina) | 0.7295 | 0.7295 | 0.6087 | 0.5895 | 76.4 -> 77.3 s (0.99x) | 928 -> 923 MiB |
| SEQC2 AmpliSeq (Illumina) | 0.9805 | 0.9788 | 0.8649 | 0.8649 | 22.9 -> 23.1 s (0.99x) | 676 -> 679 MiB |
| COLO829 chr20 (Illumina) | 0.9112 | 0.9096 | 0.2373 | 0.2333 | 92.0 -> 110.6 s (0.83x) | 1458 -> 1452 MiB |
| COLO829 chr22 (Illumina) | 0.8205 | 0.8205 | 0.3000 | 0.3000 | 70.0 -> 73.4 s (0.95x) | 1233 -> 1228 MiB |
| COLO829 chr20 (25% tumor-file retention; 54.4% tumor reads, reused normal) | 0.9045 | 0.9045 | 0.3333 | 0.3448 | 80.8 -> 84.8 s (0.95x) | 1000 -> 994 MiB |
| GIAB ctDNA 1% VAF | 0.5034 | 0.5024 | 0.4140 | 0.4129 | 29.1 -> 30.2 s (0.96x) | 1749 -> 1743 MiB |
| GIAB ctDNA 2% VAF | 0.8252 | 0.8251 | 0.6568 | 0.6568 | 26.8 -> 26.6 s (1.01x) | 1755 -> 1750 MiB |
| GIAB ctDNA 5% VAF | 0.9831 | 0.9831 | 0.8411 | 0.8365 | 32.0 -> 35.9 s (0.89x) | 1752 -> 1752 MiB |
| GIAB ctDNA 10% VAF | 0.9947 | 0.9947 | 0.8574 | 0.8574 | 30.3 -> 31.9 s (0.95x) | 1770 -> 1770 MiB |
| **Open 11-dataset Illumina mean** | **0.8559** | **0.8555** | **0.5896** | **0.5902** | **608.7 -> 651.8 s (0.93x)** | — |

- **Multi-chromosome CNV (`COLO829`, 22 autosomes):** Purity unchanged at `0.99491` (`ploidy 3.23269 -> 3.24454`, `is_wgd = True`), wall `39.6 -> 44.4 s`, peak RSS `1,177 -> 1,167 MiB`.
- **Null calibration & BGZF invariance:** All `19 / 19` normal-vs-normal controls — `12` open normal-vs-normal runs, `69 Mb` FFPE-vs-fresh target file in both orders (`2`), unbedded `SEQC2 WES` normal-vs-normal in both orders (`2`), `HG008 HiFi` duodenum vs pancreas in both orders (`2`), and `COLO829BL` ONT A vs B (`1`) — emit `0 SNV / 0 IND / 0 SV`. Lossless BGZF recompression (`level=1` vs `level=9`) of the `HG008 HiFi chr19` tumor BAM against `hg38.fa` yields bit-identical PASS calls (`125` SNVs and `141` indels, `266` total calls; the timed accuracy run above used `GRCh38.d1.vd1.fa` with `139` indels).
- **Memory & runtime profile:** Peak host memory drops in `18 of 25` paired runs (`6` rise, `1` level; largest savings: `COLO829 HiFi chr20`, `2,048 -> 1,956 MiB` [`-92 MiB`]; `HG008 ONT chr20`, `1,848 -> 1,814 MiB` [`-34 MiB`]). Runtime speeds up `1.11x` on `HG008 ONT chr20` (`197.1 -> 177.5 s`), while `19 of 25` runs are modestly slower (`0.82x` to `0.996x`; `0.95x` overall across both the 20 core runs [`1,214.1 -> 1,278.5 s`] and 5 extra long-read runs [`835.9 -> 880.4 s`]).
- **Honest trade-offs:** Small F1 dips on `SEQC2 FFPE 24h` indel (`0.6087 -> 0.5895`, `-1.92 pp`), `HG008 ONT 15 Mb` indel (`0.3810 -> 0.3721`, `-0.89 pp`), `HCC1395 HiFi chr20` SNV (`0.8524 -> 0.8468`, `-0.56 pp`) & indel (`0.3900 -> 0.3842`, `-0.58 pp`), `ctDNA 5%` indel (`0.8411 -> 0.8365`, `-0.46 pp`), `HG008 ONT chr20` SNV (`0.8950 -> 0.8909`, `-0.41 pp`) & indel (`0.1863 -> 0.1830`, `-0.33 pp`), `COLO829 chr20` indel (`0.2373 -> 0.2333`, `-0.40 pp`) & SNV (`0.9112 -> 0.9096`, `-0.16 pp`), `SEQC2 AmpliSeq` SNV (`0.9805 -> 0.9788`, `-0.17 pp`), `ctDNA 1%` SNV (`0.5034 -> 0.5024`, `-0.10 pp`) & indel (`0.4140 -> 0.4129`, `-0.11 pp`), `COLO829 ONT chr20` SNV (`0.9083 -> 0.9078`, `-0.05 pp`), `SEQC2 WES` SNV (`0.9045 -> 0.9040`, `-0.04 pp`), `ctDNA 2%` SNV (`0.8252 -> 0.8251`, `-0.01 pp`), and Open 11-dataset SNV mean (`0.8559 -> 0.8555`, `-0.04 pp`); `SEQC2 chr16` peak RSS rises `+81 MiB` (`1,505 -> 1,586 MiB`).

## What's new in 0.12.0

Version 0.12.0 adds phased-copy somatic SNV likelihood across ONT, PacBio HiFi, and Illumina (`gap_copies.hpp`), unifies `1–900 bp` insertions and deletions under the phased generative gap model with symmetric `901–2,000 bp` unsplit intra-read HiFi/ONT CIGAR deletion handoff (`bam_scanner.hpp`), ports the participant-only streaming substitution reader (`noise_reads.hpp`), widens `gap::Molecule::n` / `Library::shown` past `65,536` templates, constrains EM ploidy refinement to its canonical `[1.40, 4.70]` prior domain (`ploidy.py`), adds Debian 12 `htslib 1.16+` portability, and refuses to silently build or run a degraded fallback when `htslib` (`libhts-dev`) is missing.

![SOLVUS v0.12.0 Benchmarks](figures/fig6_v012_benchmarks.png)

All paired `0.11.0 -> 0.12.0` timings and peak memory below are warm-cache symmetric `AB / BA` means on identical 16-thread CPU hardware (`c3d-highcpu-16`, `cap_memory=True`). Note that `HG008 ONT chr19 full` evaluates against all HG008 truth alleles (`122` SNVs / `183` indels), whereas the other `HG008` rows evaluate against tumor-only alleles.

| Benchmark (same-machine 16-thread AB/BA paired) | 0.11.0 SNV F1 | 0.12.0 SNV F1 | 0.11.0 Indel F1 | 0.12.0 Indel F1 | 0.11.0 Wall (s) | 0.12.0 Wall (s) | 0.12.0 Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| HG008 ONT chr20 full | 0.8318 | **0.8950** | 0.1677 | **0.1863** | 222.8 | **196.5** | 1,851 |
| HG008 ONT chr19 full | 0.7866 | **0.8297** | 0.0500 | **0.0508** | 85.3 | **80.1** | 1,351 |
| HG008 ONT 15 Mb | 0.9157 | **0.9268** | 0.3636 | **0.3810** | 20.0 | **19.8** | 1,014 |
| HG008 PacBio HiFi chr20 full | 0.9813 | **0.9814** | 0.8368 | **0.8430** | 152.5 | **129.8** | 1,761 |
| HG008 PacBio HiFi chr19 full | 0.9772 | **0.9817** | 0.8372 | 0.8241 | 46.6 | 47.3 | 1,224 |
| HG008 PacBio HiFi 15 Mb | 0.9535 | **0.9647** | 0.9020 | 0.9020 | 17.8 | **17.5** | 874 |
| HCC1395 PacBio HiFi chr20 | 0.8535 | 0.8524 | 0.3498 | **0.3900** | 112.6 | **107.5** | 1,203 |
| COLO829 PacBio HiFi chr20 | 0.8973 | 0.8972 | 0.1101 | 0.1091 | 357.1 | **207.2** | 2,043 |
| COLO829 ONT chr20 | 0.9075 | **0.9083** | 0.1562 | **0.1639** | 346.2 | **306.0** | 2,741 |
| HG008 Illumina chr20 full | 0.9836 | 0.9835 | 0.8917 | 0.8880 | 120.1 | 125.1 | 2,380 |
| SEQC2 AmpliSeq | 0.9788 | **0.9805** | 0.8421 | **0.8649** | 26.4 | **22.7** | 676 |
| SEQC2 WES | 0.9023 | **0.9045** | 0.8000 | 0.7692 | 47.9 | 52.0 | 662 |
| SEQC2 WGS chr16 | 0.8533 | **0.8573** | 0.6286 | 0.6027 | 93.1 | 96.1 | 1,472 |
| Open 11-dataset short-read mean | 0.8551 | **0.8559** | 0.5908 | 0.5896 | 580.5 | 608.7 | — |
| 19 normal-vs-normal runs | 0 false SNVs | **0 false SNVs** | 0 false indels | **0 false indels** | 1 false SV | **0 false SVs** | — |

- **Long-indel & mid-size SV recovery (`50x` tumor at `75%` purity / `30x` normal simulated HiFi):** Restores `51–1,000 bp` simulated HiFi coverage (`110/113` insertions of `51–289 bp` vs `1/113` in `0.11.0` and `110/113` in `0.10.0`; `42/46` deletions of `277–986 bp` vs `0/46` in `0.11.0` and `45/46` in `0.10.0`, still 3 behind `0.10.0`) and finds `5/31` deletions of `1,050–1,479 bp` (vs `0/31` in both `0.10.0` and `0.11.0`), with `1` other false call (vs `3` in `0.10.0`).
- **Null calibration, BGZF invariance, CNV & build portability:** `0` false SNVs, `0` false indels, and `0` false SVs across all 19 normal-vs-normal runs (curing the `1 -> 0` false SV on bedded `ffpe_69mb` `fresh WES N1 vs FFPE N1` and holding `0/0` on `COLO829 ONT Normal A vs B`); full-chromosome `HG008 HiFi chr19` BGZF `level=1 vs level=9` recompression yields bit-identical PASS calls (`125` SNVs, `138` indels, `sha256 = 371ef8194aab9552`); exact `COLO829` multi-chromosome CNV (`purity 0.99491`, `ploidy 3.23269`, `is_wgd=True`); `htslib` (`libhts-dev >= 1.16`) is required when building from source.
- **Honest trade-offs:** Open 11-dataset short-read indel mean dips `-0.12 pp` (`0.5908 -> 0.5896`), with individual indel dips on `SEQC2 WES` (`-3.08 pp`, `0.8000 -> 0.7692`), `SEQC2 chr16` (`-2.58 pp`, `0.6286 -> 0.6027`), `HG008 HiFi chr19` (`-1.31 pp`, `0.8372 -> 0.8241`), `COLO829 chr20 (25% tumor-file retention; 54.4% tumor reads, reused normal)` (`-0.95 pp`, `0.3429 -> 0.3333`), `ctDNA 5% / 10%` (`-0.52 / -0.78 pp`), `FFPE 24h` (`-0.49 pp`), `HG008 Illumina` (`-0.37 pp`), and `COLO829 HiFi chr20` (`-0.10 pp`); 8 SNV sets show minor dips up to `-0.27 pp` (`COLO829 chr22`, `0.8232 -> 0.8205`). Total 20-BAM warm wall time is `1228.7 -> 1214.3 s` (`1.01x`, with all 5 extra long-read runs `1.27x` faster `1063.7 -> 834.9 s`, and 10 of 11 Illumina runs slightly slower by `0.1–13.6 s`); peak RSS rises `0.3–31.7%` in 23 of 25 runs (largest: `SEQC2 chr16`, `1,118 -> 1,472 MiB`) and falls `-19.1%` on `AmpliSeq` (`836 -> 676 MiB`).

## What's new in 0.11.0

Version 0.11.0 introduces a unified, phased, repeat-aware small-indel engine (`<=50 bp`, `gap_text.hpp` / `gap_places.hpp` / `gap_reads.hpp` / `gap_laws.hpp` / `gap_model.hpp`, with `>50 bp` structural deletions routed seamlessly to `bam_scanner.hpp`), a runtime-CPUID AVX-512F anti-diagonal edit solver with portable scalar fallback (verified identical across 81.2M paths and 5.7B arcs), pure genomic-coordinate BGZF tiling (eliminating compression-level dependence so lossless `samtools view` level-1 vs level-9 recompression produces exact bit-identical PASS call sets on full-chromosome HG008 HiFi chr19: 127 SNVs / 135 indels), an equal-share (`share = 1.0`) shared-paralog null inside `NoiseField::find_leak()` (cutting unbedded WES normal-vs-normal false SNVs from 59 to 0 on N1 vs N2 (N2 vs N1 was already 0)), glibc `mallopt(M_MMAP_THRESHOLD, 512 KiB)` arena bounding, and the zero-constant Venter $n^{2/3}$ mode in `sccnv.py`.

Across all 20 warm-cache symmetric AB/BA paired 16-thread runs (`0.10.0` -> `0.11.0`, max AB/BA order drift 4.0%), **every single run accelerates (1.02x to 2.34x)**, cutting 11-dataset open short-read wall time **1.44x** (`833.3 -> 580.3 s`), 12-BAM open total (including multi-chr CNV) **1.47x** (`908.7 -> 618.5 s`), and 20-BAM total **1.70x** (`2,085.9 -> 1,228.4 s`). Against `0.8.1`, `0.11.0` is **1.13x faster in total across the 11 Illumina sets** (`653 -> 580 s`, linked via `0.10.0` whose 11-set total agrees within 0.15%; faster on 7 of 11, tied on COLO829 chr22 [+0.26 s], slower on SEQC2 chr16, amplicon, and COLO829 25%; open 11-set indel mean `0.5908` remains below `0.8.1`'s `0.6201`). Peak memory falls by up to 40% (1.68x on ONT chr20) in 15 of 20 runs (`2,911 -> 1,733 MiB` ONT chr20, `1,835 -> 1,146 MiB` HiFi chr19, `1,687 -> 1,029 MiB` CNV, `1,866 -> 1,321 MiB` COLO829 chr20, `1,661 -> 1,115 MiB` SEQC2 chr16) and rises by up to 17% in the 5 deep ctDNA/exome runs (`1,403–1,422 -> 1,636–1,656 MiB` ctDNA).

On GIAB HG008 draft v0.4 assembly-based truth, PacBio HiFi indels leap **+27.68 pp** on full chr19 (`0.5604 -> 0.8372`, 90 TP / 10 FP at 2.34x faster wall), **+15.44 pp** on full chr20 (`0.6825 -> 0.8368`, 100 TP / 16 FP at 2.00x faster wall), and **+11.03 pp** on chr20 15 Mb (`0.7917 -> 0.9020`, 23 TP / 0 FP = 100% precision); Nanopore indels rise **+8.46 pp** on 15 Mb (`0.2791 -> 0.3636`, 2.30x faster) and **+4.82 pp** on full chr20 (`0.1196 -> 0.1677`, cutting false calls 62% from 50 to 19 at 2.12x faster wall). Across all 11 open short-read benchmarks, mean indel F1 rises from **0.5871 to 0.5908** (+0.37 pp, led by SEQC2 WES `0.7500 -> 0.8000` [+5.00 pp], SEQC2 chr16 `0.5833 -> 0.6286` [+4.52 pp], and GIAB ctDNA 2% / 5% / 10% all rising) while mean SNV F1 holds at **0.8551** (vs 0.8552). All 16 normal-vs-normal runs (12 short-read, 2 HiFi, and 2 unbedded WES) emit **0 false SNVs, 0 false indels, and 0 false large deletions**. Honest trade-offs: short-read indel F1 dips on HG008 Illumina chr20 (`0.9262 -> 0.8917`, -3.46 pp, 107/10 vs 113/8), COLO829 chr20 (`0.2903 -> 0.2373`, -5.30 pp), COLO829 25% (`0.3750 -> 0.3429`, -3.21 pp), 1% ctDNA (`0.4189 -> 0.3964`, -2.25 pp), SEQC2 FFPE (`0.6250 -> 0.6136`, -1.14 pp), and AmpliSeq (`0.8485 -> 0.8421`, -0.64 pp); SEQC2 chr16 SNV F1 shifts slightly (`0.8549 -> 0.8533`, 610 -> 608 TP); and peak memory rises by up to 17% in the 5 deep ctDNA/exome runs (`1,403–1,422 -> 1,636–1,656 MiB` ctDNA).

![SOLVUS 0.11.0 paired benchmark summary](figures/fig5_v011_benchmarks.png)

| Benchmark (same-machine 16-thread AB/BA paired) | 0.10.0 SNV F1 | 0.11.0 SNV F1 | 0.10.0 Indel F1 | 0.11.0 Indel F1 | 0.10.0 Wall (s) | 0.11.0 Wall (s) | 0.11.0 Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Open 11-dataset short-read mean | 0.8552 | 0.8551 | 0.5871 | 0.5908 | 833.3 | 580.3 | 1,656 |
| SEQC2 WES FD1 | 0.9023 | 0.9023 | 0.7500 | 0.8000 | 51.2 | 48.0 | 658 |
| SEQC2 WGS chr16 | 0.8549 | 0.8533 | 0.5833 | 0.6286 | 107.9 | 93.1 | 1,115 |
| GIAB ctDNA 1% / 2% / 5% / 10% | 0.5025 / 0.8247 / 0.9833 / 0.9954 | 0.5025 / 0.8247 / 0.9833 / 0.9954 | 0.4189 / 0.6258 / 0.8208 / 0.8574 | 0.3964 / 0.6538 / 0.8463 / 0.8652 | 31.5–41.5 | 26.2–31.9 | 1,656 |
| COLO829 25% purity chr20 | 0.9051 | 0.9051 | 0.3750 | 0.3429 | 136.5 | 67.4 | 918 |
| SEQC2 AmpliSeq panel | 0.9788 | 0.9788 | 0.8485 | 0.8421 | 27.7 | 26.3 | 835 |
| SEQC2 FFPE 24h exome | 0.7255 | 0.7262 | 0.6250 | 0.6136 | 73.9 | 72.4 | 873 |
| HG008 Illumina chr20 (v0.4 draft) | 0.9836 | 0.9836 | 0.9262 | 0.8917 | 166.9 | 119.8 | 2,007 |
| HG008 PacBio HiFi chr19 | 0.9772 | 0.9772 | 0.5604 | 0.8372 | 108.8 | 46.4 | 1,146 |
| HG008 PacBio HiFi chr20 full | 0.9813 | 0.9813 | 0.6825 | 0.8368 | 305.2 | 152.5 | 1,584 |
| HG008 PacBio HiFi chr20 15 Mb | 0.9535 | 0.9535 | 0.7917 | 0.9020 | 27.1 | 17.6 | 778 |
| HG008 ONT chr20 full | 0.8318 | 0.8318 | 0.1196 | 0.1677 | 474.3 | 223.4 | 1,733 |
| HG008 ONT 15 Mb | 0.9157 | 0.9157 | 0.2791 | 0.3636 | 45.9 | 20.0 | 1,012 |
| 16 normal-vs-normal runs (8 pairs in both orders) | 59 false SNVs | 0 false SNVs | 0 false indels | 0 false indels | — | — | — |

## What's new in 0.10.0

Version 0.10.0 delivers a 1.25x warm-cache symmetric AB/BA speedup across all 12 open BAMs (1,136.5 -> 909.9 s on 16 threads, accelerating every single one of all 18 paired short-read, long-read, CNV, and null runs by 1.03x to 1.47x with exact original 0.9.0 EM tolerances in both `NoiseField::run()` and indel `Model::fit()`, zero early-stopping compromises, and max AB/BA order drift 3.5%), exact reverse-complement SNV symmetry for any contig length (2 Mb `sym_diff` 1 -> 0, 46/46), exact normal-copy-loss conditional shares in `indel_model.hpp`, and zero-UB explicit accumulator loops in `NoiseField::Tally`.

All speedups use portable runtime-CPUID AVX2+FMA dispatch (degree-11 `quick_log4_avx2` matching scalar `noise::quick_log` within 1 ULP, `mix_wide`, `mix_further_wide`, `quick_log_vec`, `quick_exp_shift_vec` verified `-Wall -Wextra -Werror` clean under both `g++` and `clang++` with and without `-fopenmp` and `-mavx2`), parallel per-group `NoiseField::fit_shapes()`, `O(probes.size())` duplicate-probe allocation, and paired `bam_scanner` fast-mode (`>250 bp` only plus single-chunk-per-bucket calibration). Across all 11 open short-read benchmarks, mean SNV F1 holds at 0.8552 (vs 0.8554 in 0.9.0) and mean indel F1 rises from 0.5870 to 0.5871. SNV F1 stays within 0.25 percentage points on 14 of 15 datasets: 3 up (SEQC2 chr16 0.8533 -> 0.8549, SEQC2 WES 0.9015 -> 0.9023, COLO829 chr22 0.8225 -> 0.8232), 5 unchanged, 7 down (largest short-read dips -0.25 pp on 1% ctDNA and -0.11 pp on COLO829 chr20), with 1 extra false call on HG008 HiFi 15 Mb (0.9647 -> 0.9535, -1.12 pp) from exact reverse-complement-symmetric probe/block selection; all 15 indel sets stay unchanged (13) or improve (1% ctDNA 0.4167 -> 0.4189) except a 0.08 pp shift on 10% ctDNA (0.8582 -> 0.8574). All 14 normal-vs-normal runs (7 pairs in both orders) remain at 0 false SNVs and 0 false indels, with 1 -> 0 false large deletions across the 12 short-read normal runs. Mean peak memory stays within 1.6% across all 18 runs, and PASS-call position/allele checksums match between AB/BA repeats across the 17 variant runs (and purity/ploidy match on the multi-chromosome CNV run); 7 of 18 match 0.9.0 exactly (4 variant call lists, 2 empty normal-vs-normal lists, and 1 purity/ploidy).

![SOLVUS 0.10.0 paired benchmark summary](figures/fig4_v010_benchmarks.png)

| Benchmark (same-machine 16-thread AB/BA paired) | 0.9.0 SNV F1 | 0.10.0 SNV F1 | 0.9.0 Indel F1 | 0.10.0 Indel F1 | 0.9.0 Wall (s) | 0.10.0 Wall (s) | 0.10.0 Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Open 11-dataset short-read mean | 0.8554 | 0.8552 | 0.5870 | 0.5871 | 1,136.5 | 909.9 | 1,862 |
| GIAB ctDNA 1% / 2% / 5% / 10% | 0.5050 / 0.8256 / 0.9834 / 0.9955 | 0.5025 / 0.8247 / 0.9833 / 0.9954 | 0.4167 / 0.6258 / 0.8208 / 0.8582 | 0.4189 / 0.6258 / 0.8208 / 0.8574 | 35.0–46.4 | 31.4–41.9 | 1,420 |
| COLO829 25% purity chr20 | 0.9051 | 0.9051 | 0.3750 | 0.3750 | 170.3 | 136.9 | 1,255 |
| SEQC2 AmpliSeq panel | 0.9788 | 0.9788 | 0.8485 | 0.8485 | 31.3 | 28.2 | 882 |
| SEQC2 FFPE 24h exome | 0.7262 | 0.7255 | 0.6250 | 0.6250 | 100.6 | 72.7 | 881 |
| HG008 Illumina chr20 (v0.4 draft) | 0.9836 | 0.9836 | 0.9262 | 0.9262 | 199.4 | 167.9 | 2,039 |
| HG008 PacBio HiFi chr19 | 0.9772 | 0.9772 | 0.5604 | 0.5604 | 118.5 | 108.2 | 1,838 |
| HG008 PacBio HiFi chr20 15 Mb | 0.9647 | 0.9535 | 0.7917 | 0.7917 | 28.8 | 28.0 | 1,066 |
| HG008 ONT 15 Mb | 0.9157 | 0.9157 | 0.2791 | 0.2791 | 52.6 | 45.8 | 1,324 |
| 14 normal-vs-normal runs (7 pairs in both orders) | 0 false SNVs | 0 false SNVs | 0 false indels | 0 false indels | — | — | — |

## What's new in 0.9.0

Version 0.9.0 replaces the fixed somatic scoring rules with two pair-learned empirical-Bayes expectation-maximization engines (a joint SNV noise field and a repeat-aware indel model), a post-convergence two-component hierarchical Bayesian Model Averaging step for tumor-absent samples, streaming window collection, and a guarded 1D-Newton Beta-Binomial CCF solver.

Across the 11 open short-read benchmarks on the same 16-thread machine, mean SNV F1 rises from 0.8183 to 0.8554 (+3.71 pp, advancing on 10 of 11 sets and +9.71 pp ahead of the strongest incumbent). On GIAB HG008 draft v0.4 assembly-based truth, short-read chr20 indels jump from 0.5810 to 0.9262 (+34.5 pp), PacBio HiFi indels rise from 0.0672 to 0.5604 (+49.3 pp) on chr19 and from 0.3529 to 0.7917 (+43.9 pp) on the chr20 15 Mb slice, and ONT indels double from 0.1333 to 0.2791 (+14.6 pp).

All 14 bidirectional normal-vs-normal null pairs drop from 50 total false small-variant calls (48 SNVs and 2 indels in 0.8.1) to 0 SNVs and 0 indels in 0.9.0 (with 1 unchanged large deletion on fresh-vs-FFPE). Peak somatic BAM memory falls 2.4x from 4,457 to 1,866 MiB and drops 1.1x to 5.1x lower across all 16 paired runs (AmpliSeq 5.1x, FFPE 3.3x, SEQC2 chr16 2.4x).

Two honest tradeoffs are documented openly: mean indel F1 across the 11 open short-read reference sets shifts from 0.6201 to 0.5870 (declining on 7 of 11 sets, driven most by COLO829 chr20 from 0.5517 to 0.2903 and SEQC2 chr16 from 0.8378 to 0.5833, alongside 10% ctDNA from 0.9136 to 0.8582 where 129 of 142 extra calls validate in 300x HG004 reads while AmpliSeq indels rise from 0.8387 to 0.8485). Total same-machine 16-thread wall time across the 12 open BAMs drops 4.0% from 1,181.5 to 1,134.5 s: 7 of 16 paired runs finish 1.1x to 3.7x faster (including FFPE exome 3.7x, WES 3.3x, ctDNA 1.1x to 1.6x, and ONT 1.4x), while 9 runs take 1.01x to 4.3x longer (HiFi 1.01x to 1.08x, AmpliSeq 1.8x, and Illumina tumor WGS 2.0x to 4.3x). On SEQC2 chr16, missed reference SNVs rise from 56 to 200, mostly (153 of 160 lost reference calls) inside chr16:34.3-38.4 Mb where the matched normal HCC1395BL lost one copy and 32 of 165 reference calls are common dbSNP 155 germline polymorphisms.

![SOLVUS 0.9.0 paired benchmark summary](figures/fig3_v090_benchmarks.png)

| Benchmark (same-machine 16-thread paired) | 0.8.1 SNV F1 | 0.9.0 SNV F1 | 0.8.1 Indel F1 | 0.9.0 Indel F1 | 0.8.1 Peak RSS (MiB) | 0.9.0 Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| Open 11-dataset short-read mean | 0.8183 | 0.8554 | 0.6201 | 0.5870 | 4,457 | 1,866 |
| GIAB ctDNA 1% / 2% / 5% / 10% | 0.3005 / 0.6731 / 0.9540 / 0.9851 | 0.5050 / 0.8256 / 0.9834 / 0.9955 | 0.2815 / 0.5169 / 0.8050 / 0.9136 | 0.4167 / 0.6258 / 0.8208 / 0.8582 | 1,760 | 1,426 |
| COLO829 25% purity chr20 | 0.8878 | 0.9051 | 0.3846 | 0.3750 | 1,855 | 1,252 |
| SEQC2 AmpliSeq panel | 0.9534 | 0.9788 | 0.8387 | 0.8485 | 4,457 | 880 |
| SEQC2 FFPE 24h exome | 0.7108 | 0.7262 | 0.6420 | 0.6250 | 2,884 | 866 |
| HG008 Illumina chr20 (v0.4 draft) | 0.9739 | 0.9836 | 0.5810 | 0.9262 | 3,516 | 2,007 |
| HG008 PacBio HiFi chr19 | 0.9123 | 0.9772 | 0.0672 | 0.5604 | 2,483 | 1,840 |
| HG008 PacBio HiFi chr20 15 Mb | 0.8842 | 0.9647 | 0.3529 | 0.7917 | 1,263 | 1,071 |
| HG008 ONT 15 Mb | 0.9070 | 0.9157 | 0.1333 | 0.2791 | 1,599 | 1,348 |
| 14 normal-vs-normal runs (7 pairs in both orders) | 48 false SNVs | 0 false SNVs | 2 false indels | 0 false indels | — | — |

## What's new in 0.8.1

SOLVUS 0.8.1 fixes a `v0.8.0` tumor-only segfault, eliminates full-chromosome ONT and 15 Mb HiFi ND-vs-NP EM runaways, fixes the 1-bp/2-Mb normal indel tile-edge bug, speeds up open (-9.9% across 12 BAMs) and paired HG008 BAMs, and accelerates allele-count scCNV 6.48x.

- **Tumor-only segfault fix:** Guards `n_indel` with `has_normal` (`bam_scanner.hpp:7413`), fixing a `v0.8.0` crash on real tumor-only BAMs (verified on `HG008-T` Illumina & HiFi `chr20:10–12 Mb`, both returning `0` somatic calls just like `v0.7.0`), and improves tumor-only `MQ25` dispersion calibration (`idp_t_all` at `BQ/MQ >= 20`).
- **ONT & HiFi EM-runaway cure:** Contig-wide `O(N log N)` ±50 kb spatial-density weighting with an unweighted TiN gate and weighted-unit prior scaling stops ONT avalanches while preserving single-cluster TiN across 0.2–20 Mb (`0/12` AmpliSeq collapses; with 1–3 distant SNVs beside a cluster, `tin_fraction` ranges `0.5×–2.2×` of `v0.8.0` with `<= 2` call shifts).
- **Matched `Q20/MQ20` indel calibration & weighted PAVA:** Counting tumor indel events and `idp_t`/`idp_t_all` depth at `BQ >= 20 && MQ >= 20` clears the 15 Mb HiFi ND-vs-NP indel runaway (`264 -> 0`, driven by the quality floor alone) and improves tumor-only `MQ25` dispersion, paired with weighted PAVA across repeat bins 0..3.
- **Tile-edge fix & portable parity:** Fixes the 1-bp/2-Mb `rp > t_hi` boundary in `prescan_normal_indel_tile` and adds `-ffp-contract=off` for bit-exact portable-vs-native VCF parity.
- **6.48x faster scCNV & faster BAMs:** Single-pass C++ 192-bit multiset hashing + bounds-checked sparse parity sums speed up 5,000 × 11,000 scCNV (10.933 -> 1.686 s); exact BAM fast paths speed up 11/12 open BAMs, 5/5 HG008 NP, 2/2 HG008 ND, 2/2 full ONT, and 5/6 bidirectional nulls.
- **Symmetric denominator & weighted `med_dp`:** Uses `t_alt_tot` symmetrically for SNVs and indels (`8.13e-12` max diff over 20,000 Python twin checks) and weights `med_dp` by read bases.

### Paired 0.8.0 -> 0.8.1 Benchmark Summary (Same-Container Apples-to-Apples)

| Benchmark | Metric | 0.8.0 | 0.8.1 | Change |
| --- | --- | ---: | ---: | ---: |
| Open 11-dataset short-read SNV mean | SNV F1 | 0.818264 | 0.818347 | +0.0083 pp |
| Open 11-dataset short-read Indel mean | Indel F1 | 0.621511 | 0.620096 | -0.1415 pp |
| Open 12-BAM total wall time (16t) | Wall time | 1047.8 s | 943.6 s | -9.9% |
| HG008-T Illumina full chr20 (0.8.1) | SNV / Indel F1 | 0.97387 / 0.58889 | 0.97387 / 0.58101 | +0.00 / -0.79 pp |
| HG008-T PacBio HiFi full chr19 (0.8.1) | SNV / Indel F1 | 0.90830 / 0.08333 | 0.91228 / 0.06723 | +0.40 / -1.61 pp |
| HG008-T PacBio HiFi full chr20 (0.8.1) | SNV / Indel F1 | 0.88699 / 0.16418 | 0.88699 / 0.16418 | +0.00 / +0.00 pp |
| HG008-T ONT R10.4.1 full chr19 | SNV / Indel FPs | 12,831 / 71,664 | 138 / 0 | -98.9% / -100% |
| HG008-T ONT R10.4.1 full chr20 | SNV / Indel FPs | 6,724 / 57,989 | 22 / 0 | -99.7% / -100% |
| HG008 HiFi ND-vs-NP chr20 15 Mb null | Indel / SV FPs | 264 / 2 | 0 / 0 | -100% / -100% |
| Bidirectional HiFi / ONT / FFPE N-vs-N nulls (6 pairs, 0.8.1) | False calls (SNV/IND/SV) | 0/0/0 | 0/0/0 | 0/0/0 (5/6 faster) |
| Allele-count scCNV wall time (5,000 cells x 11k SNPs, C++) | Wall time | 10.933 s | 1.686 s | 6.48x faster |
| Sparse 0/1 scCNV 20%-clone recall (BAF 0.85 / 0.90, 40 seeds) | Recall | 0.3750 / 0.5250 | 0.3500 / 0.5500 | -2.5 / +2.5 pp |

On full HG008-T ONT chromosomes, suppressing the indel avalanche emits 0 scored indels (chr19: 29/71,664/86 -> 0/0/115, F1 0.00081 -> 0; chr20: 21/57,989/102 -> 0/0/123, F1 0.00072 -> 0) and lowers SNV recall (chr19: 105 -> 96 TP, F1 0.01610 -> 0.55652; chr20: 204 -> 141 TP, 94.9% -> 65.6%, F1 0.05712 -> 0.74603).

Restricting whole-chr20 ONT calls to 10–25 Mb yields 0.90244 SNV F1 (37/3/5, near standalone 0.90698) and 0/0/28 indels (down from 7/11,877/21 in 0.8.0, vs 2/0/26 standalone).

Other tradeoffs vs. 0.8.0: ctDNA indels dip slightly (all 7 non-ctDNA open sets unchanged to 6 decimals), HG008 Illumina chr20 indels move 53/4 -> 52/4 (all-tumor-genotype 0.57609 -> 0.56831), and HiFi ND 15 Mb indels move 7/1 -> 6/0 (0.38889 -> 0.35294).

Whole-BAM FFPE vs Fresh moves 2 -> 3 SNVs (unmarked COLO829BL improves 2/2/0 -> 2/1/0), and 10 clustered paralog SNVs remain on HiFi ND-vs-NP 15 Mb.

## What's new in 0.8.0

SOLVUS 0.8.0 extends the same unified zero-tuning C++20/Python caller to native PacBio HiFi and Oxford Nanopore R10.4.1 somatic calling alongside short-read sequencing, with zero platform flags and zero pretrained weights.

- **Unified mismatch window & normal indel scan:** Replaces whole-read mismatch counts with a continuous ±150 bp window, length-scaled `bin_nm`, and a parallel <=2 Mb CIGAR-only normal germline-indel pre-scan with monotone allele-specific masking.
- **Spanning deletions & diploid realignment:** High-quality tumor spanning deletions (`MAPQ >= 20`) enter `LocusCounts::t_del_span` continuously (`< 1e-10` Python twin parity), while indel realignment evaluates up to two diploid normal haplotypes.
- **Indel denominator & normal-alt MAPQ:** Including `t_alt_tot` in the indel `other_alt` denominator drives the AmpliSeq gain (0.800 -> 0.839) and 7/12 extra HG008 Illumina indels; normal alt SNV reads count at any MAPQ while normal ref requires `MAPQ >= 5`.
- **Cross-fitted scCNV alleles:** Deterministic BLAKE2b cross-fitting on filtered query rows cuts 330-seed mean-depth-2 diploid balanced-allele false runs from 88/330 to 0/330 (sparse 0/1: 12/200 -> 3/200 in pre-release verification; 0/20 empty-cell shifts; depth >=1 holds 40/40).
- **Sparse scCNV tradeoffs & ploidy prior:** Sparse 0/1 recall moves 25->16/40 (BAF 0.90) and 30->18/40 (BAF 0.85; 22->8/40 in pre-release verification) at 20%, and per-entry hashing slows allele-count scCNV 2.3x–8.8x (up to 11x in verification; vectorized in 0.8.1). `ploidy.py` maintains `COLO829` ploidy at 3.23269 (0/120 nulls).

### Paired 0.7.0 -> 0.8.0 Benchmark Summary (Same-Container Apples-to-Apples)

| Benchmark | Metric | 0.7.0 | 0.8.0 | Change |
| --- | --- | ---: | ---: | ---: |
| Open 11-dataset short-read mean | SNV F1 | 0.81659 | 0.81826 | +0.168 pp |
| Open 11-dataset short-read mean | Indel F1 | 0.61947 | 0.62151 | +0.204 pp |
| SEQC2 WGS chr16 | SNV / Indel F1 | 0.93300 / 0.83784 | 0.94177 / 0.83784 | +0.88 / +0.00 pp |
| SEQC2 AmpliSeq | SNV / Indel F1 | 0.95344 / 0.80000 | 0.95344 / 0.83871 | +0.00 / +3.87 pp |
| HG008-T Illumina full chr20 | SNV / Indel F1 | 0.97156 / 0.49398 | 0.97387 / 0.58889 | +0.23 / +9.49 pp |
| HG008-T PacBio HiFi full chr19 | SNV / Indel F1 | 0.25175 / 0.00000 | 0.90830 / 0.08333 | +65.65 / +8.33 pp |
| HG008-T PacBio HiFi full chr20 | SNV / Indel F1 | 0.62963 / 0.00000 | 0.88699 / 0.16418 | +25.74 / +16.42 pp |
| HG008-T PacBio HiFi chr20 15 Mb window | SNV / Indel F1 | 0.04255 / 0.00000 | 0.88421 / 0.35294 | +84.17 / +35.29 pp |
| HG008-T ONT R10.4.1 chr20 15 Mb window | SNV / Indel F1 | 0.28571 / 0.00000 | 0.90698 / 0.13333 | +62.13 / +13.33 pp |
| Bidirectional HiFi / ONT / FFPE N-vs-N nulls (6 pairs) | False calls (SNV/IND/SV) | 0/0/0 | 0/0/0 | Clean |
| Diploid balanced-allele scCNV (mean depth 2, 330 seeds) | False runs | 88 / 330 | 0 / 330 | -88 runs |
| Sparse 0/1 scCNV 20%-clone recall (BAF 0.90, 40 seeds) | Recall | 0.6250 | 0.4000 | -22.5 pp |
| Sparse 0/1 scCNV 20%-clone recall (BAF 0.85, 40 seeds) | Recall | 0.7500 | 0.4500 | -30.0 pp |
| Allele-count scCNV wall time (5,000 cells x 11k SNPs) | Wall time | 1.681 s | 14.774 s | 8.79x |

HG008-T rows score tumor-exclusive truth alleles (chr20: 215 SNVs / 123 indels; chr19: 111 SNVs / 115 indels). Evaluated against all alleles in the tumor genotype (127 chr20 / 116 chr19 indels), indel F1 is 0.57609 (Illumina chr20), 0.15942 (HiFi chr20), and 0.08264 (HiFi chr19); outside AmpliSeq, the other 10 open indel sets move 0.6014 -> 0.5998.

Same-container 16-thread wall time across the 12 open BAMs rose +17.6% (871.6 s -> 1024.6 s): +2.3% on WES, +24% to +45% on ctDNA, +27% on AmpliSeq, and +70% to +87% on ONT normal pairs (single-run eval chr16 moved 80.1 -> 75.3 s, while repeated warm-cache timing in pre-release verification ran +4% to +7% slower).

Unmarked-duplicate `COLO829BL` emits 2/2/0 (A vs B; pre-release verification measured 1/1/0 B vs A and ~4–30 calls across rule toggles), while duplicate-marked stays 0/0/0; allele-only scCNV at 0.02 depth shows <=0.0045 tie jitter with 0 call flips. Whole-BAM FFPE vs Fresh stays at 2 SNVs (Fresh vs FFPE: 0 -> 1 SNV at `chrM:9377`, 1 SV unchanged).

Known issue (fixed in 0.8.1): `prescan_normal_indel_tile` stops at `rp >= t_hi`, skipping a germline indel anchored on the exact last base of a 2 Mb tile (1 bp per 2 Mb).

Note: Legacy v0.7.0 tables below (3.09-Gb genome, held-out slices, and purity panels) were not re-run after v0.8.0/v0.8.1.

## What's new in 0.7.0

- **Normal-clean indel precision (`models.hpp`, `_twin.py`):** Increases H1 Beta-Binomial precision on clean normals (`kap_eff = kap + n_dp * exp(-n_ind_any)`), lifting 3.09-Gb WGS indels <=50 bp **0.8243 to 0.8338** (+0.95 pp; +27 TP, prec 0.8513; total PASS indels 11,593 to 12,847, +29 HC / +1,225 non-HC) and open indel F1 **0.6116 to 0.6195** (+11.48 pp).
- **30-bin low-depth SNV RT-BB (`bam_scanner.hpp`):** Adds 6 bins (8–24x) before 24 bins (25–1000x) with `min(25, max(8, 0.65 * med_dp))` on interior depth, cutting unmarked FPs (33/5/1 to 3/0/0; v0.5.0 split 6/0/0 & 1/10/5) and local 5x `COLO829BL` FPs (69/240 to 56/87), while independent whole-chr 5x (~7x callable) rose 0/13 to 24/29 and symmetric 19x/19x chr16 SNV dipped 0.8595 to 0.8540.
- **Bulk-query scRNA CNV scale & OR filter (`sccnv.py`):** Computes `se_bulk_med` on the full query pool and switches the 0.1 filter from AND to OR (`(mr > 0.1) | (mq_bulk > 0.1)`), rescuing v0.6.0 `GSE148673 ATC3` (**0.0000 to 0.9687**, 12 chr) so all 8 tumors call on the matched split (0/0 normal splits; `TNBC4` 0.9631 to 0.9627, `ATC2` 0.9433 to 0.9399; matched-seed drift parity).
- **Tests & open C3 constants (`tests/test_v070.py`, `C3_CONSTANT_AUDIT.md`):** Passes **108/108** `pytest -W error`, 4/4 `clang++ -Werror`, and `no-htslib`; **24** known open C3 cliffs/edges (20 call-level, 4 cell-level; adding floor 8, fraction 0.65, and indel decay shape 1.0 across **420** rows in `docs/c3_v070_literal_classification.tsv`, 43 advisory WARN).

## What's new in 0.6.0

- **Uncapped read-end prior concentration (`bam_scanner.hpp`):** Removes `end_t_max = 4.0` while keeping `str_prior_t` capped at 4.0 (cliff #20), cutting 705 false positives (-35.9%) on full 3.09-Gb 50x human WGS (**0.9283 -> 0.9371** SNV F1; **0.8220 -> 0.8243** indel <=50 bp F1) and lifting 5 broad WGS/WES/FFPE open datasets with 0 regressions.
- **SQUAREM-1 clonal CCF EM (`ploidy.py`):** Precomputed `gammaln` terms, continuous golden-section `alpha` updates, and monotone SQUAREM-1 eliminate the 2,000-iter clonal EM cap hit on 3.09-Gb adaptive PELT WGS (`converged = true, cap_hit = false`) and cut runtime from 798.3 s to **584.1 s** (-26.8%) at **30.73 GB** RSS (-1.12 GB).
- **Structural cleanup & twin parity:** Exports and reads all seven previously omitted channel fields (`str_prior_p/t`, `end_prior_p/t`, `kappa_sub_tumor`, `pi_art_shared_abs`, `pi_art_shared_abs_indel`) in `bindings.cpp`, removes dead `eval_ploidy_grid`/`interp_baf` and obsolete `em_channel_weights`, rewrites `METHOD.md` Sections 1-7 from live code, and passes **104/104** `pytest -W error`.
- **Five additional untouched human scRNA tumors (`GSE148673`, 4 of 5 detected):** `TNBC2` **0.9984** (15 chr), `TNBC3` **0.9600** (17), `TNBC4` **0.9631** (16), `ATC2` (2.4% purity) **0.9433** (3); `ATC3` (12.8% purity, chr6 log2FC -0.46) is missed (**F1 0.0000**, 0/418 labelled cells; all 5 have 0/0 normal splits; `sccnv.py` unchanged from v0.5.2).
- **Open C3 constants (21 known open, 40 advisory WARN down from 44):** 17 call-level (`end_t_max` removed from #20; `str_t_max = 4.0` remains) + 4 cell-level; all **414** literal rows classified in `docs/c3_v060_literal_classification.tsv`.

## What's new in 0.5.2

SOLVUS 0.5.2 is a surgical `sccnv.py`-only hotfix restoring high-depth single-cell CNV diploid-drift calibration (0 bytes changed in C++ or somatic/ploidy code; reported by `@birnayt`). Re-opening `_TAU0_PRIOR_MIN_SD = 0.022` sets the open-cliff count to **21** (17 call-level, 4 cell-level; 411 literal rows in `docs/c3_v052_literal_classification.tsv`).

- **High-depth scCNV drift fix (`python/solvus/sccnv.py`):** Floors Gelman's unit-SE diploid scale at `_TAU0_PRIOR_MIN_SD = 0.022`, cutting false-call rates from 53.0% to **1.0%** (2/200, 40-cell matrix), 39.0% to **0.0%** (0/100, 100-cell 22-chr sd 0.05; 4.0% at 0.08, 15.0% at 0.10), and 54.5% to **6.0%** (12/200, 4-chr sd 0.05; 35.0% at 0.08).
- **Real tumors & altered genomes preserved:** Matches v0.5.1 on `GSE148673` (`DCIS1` **0.9982**, `TNBC1` **0.9969**, `ATC1` **0.9818**, 0/0 normal splits), 0 FPs on 14 `PBMC3k` nulls, 4/4 `semisyn_cna`, and 0/30 collapsed 12-gain tumors (trades some high-depth 0.2-log2 sensitivity under drift; 100% without drift).
- **Zero somatic/ploidy drift:** All C++ (`src/solvus_core/*`) and somatic/ploidy modules are byte-identical to v0.5.1 (`902c6b63`), confirmed by live `fd_chr20_10m` VCF body parity (`fc5716ed25bcb412`, 151 SNVs / 8 indels) and 101/101 `pytest -W error`.

## What's new in 0.5.1

SOLVUS 0.5.1 adds adaptive whole-chromosome WGS ploidy segmentation, 3 cliff closures (one re-opened in v0.5.2 above), community PR #9 (CRAM) and PR #11 (5.77x ploidy kernel speedup), and diagnostic warnings.

- **3.09-Gb 50x WGS adaptive PELT & PR #11 speedup:** Whole-chromosome BEDs (such as `primary_3gb.bed`) enable intra-chromosome adaptive PELT (`is_full_contig_bed`), recovering HCC1395 ploidy **3.10290** (vs. 3.15 ASCAT; fixed-24 was 4.609) and purity **0.99491** in **798.3 s** at **31.85 GB** RSS (SNV F1 **0.92828**, indel <=50 bp **0.82196**).
- **5.77x ploidy kernel & 1.76x end-to-end speedup (PR #11):** Exact total-CN collapse (25 to 9 states) and 64-segment chunking in `_profile_sigma_seg_alphas` (thanks to `@birnayt`) cut 3.09-Gb adaptive PELT runtime by 330 s (1,128 to 798 s) and large-segment ploidy runtime 1.60–1.76x with exact parity (`max_abs_diff <= 2.7e-12`).
- **Cliff closures & ploidy continuity:** Replaced `pi_grid`/exp 4.0 with uniform `Beta(1,1)` and `kPiGrid` with continuous 1D golden-section profile-MLE (`b2 10% chr21` **0.480 to 0.541**); per-ploidy `_class_log_weights(psi)` removes `log 2`/`log 1.5` steps (**0/960** Suite C nulls, `max_dll = -1.39`); concordant overlapping mates take `std::min` mismatch bin and saturating `uint32_t` counters.
- **CRAM reference binding & diagnostics (PR #9):** Binds the reference FASTA for relocated CRAM decoding with `.crai`/`.csi` companion indexes (thanks to `@kvnloo`), and adds warning-only `low_informative_het_snps` and multi-chromosome `possible_sample_swap_or_contamination` flags.

## What's new in 0.5.0

SOLVUS 0.5.0 makes full human whole-genome calling practical, rebuilds single-cell CNV and low-purity ploidy inference, and fixes targeted amplicon and indel realignment. Three prior v0.4.1 cliffs were resolved and tumor-only 2500 moved to `kRtbbPriorKappa` (see v0.5.2 above for the current **21** open cliffs).

- **Full 3.09-Gb 50x WGS & bounded memory:** Calls `SEQC2 WGS_FD_T_1` / `N_1` (3,088,269,832 bp, 32 threads) in **466.9 s** (7.78 min) at **31.566 GB** peak RSS (SNV F1 0.928, indel <=50 bp F1 0.822). `COLO829` chr20 peak RSS drops **7.24x** at 4t (18.79 to 2.59 GB) and **5.21x** at 16t (20.22 to 3.88 GB).
- **Exome BED memory & nulls:** Small-first-block `PagedVec` keeps 295k-interval SureSelectV6 exome RSS at **0.74 to 1.20 GB** (down from 1.79 to 2.25 GB in v0.4.1). Whole-BAM fresh vs. FFPE drops to **0 / 0 / 1**, and all 12 BED-restricted exome nulls emit **0 SNVs**.
- **Amplicon & indel realignment:** Removes the 400-read coordinate cap in `realign_bam` and adds a two-level hierarchical cross-tube strand prior plus `H_shared_abs`. `SEQC2 AmpliSeq` rises to **0.9515** SNV (255/1) and **0.8276** indel (12/1), beating Strelka2 (0.9242 / 0.7333).
- **Single-cell CNV rebuild:** Gauss-Markov BLUE profiles, even/odd cross-fitted cell-mixture EM, and quadrature spike-and-slab ARD lift `DCIS1` from **0.0000 to 0.9982** (`TNBC1` 0.9969, `ATC1` 0.9823, 0/0 normal-split false CNAs).
- **Ploidy & low-purity calibration:** Algebraic `box-t4` LRR kernel, golden-ratio dynamic `sigma_p`, 37-point `_SIGMA_SEG_GRID` for diploid null and refined modes (11-point `alpha=0` coarse scan), and Gerstung `tau` achieve **0/960** synthetic null FPs up to `S = 1,280` and detect **15/16** tumor panels (including 10% 30x and 5% 50x).
- **Unclamped `kappa_sub` & 145-model VAF-BMA:** Removes the 200 and 25,000 clamps in favor of unclamped MAP plus exact Binomial limit (`1e13`), recovers `fd_chr20` 20–30 Mb (0.895 to 0.921) and 30–40 Mb (0.906 to 0.920), and adds an unmarked-duplicate (`0x400`) warning.

| Null control (SNV / indel / SV FP) | Reference | SOLVUS 0.4.1 | SOLVUS 0.5.0 | SOLVUS 0.7.0 | RSS (v0.5.0) |
| --- | --- | ---: | ---: | ---: | ---: |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.d1.vd1.fa | 6 / 0 / 1 | 0 / 0 / 1 | 0 / 0 / 1 | 1121 MB |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.fa (no alt) | 5 / 0 / 1 | 0 / 0 / 1 | 0 / 1 / 0 | — |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.d1.vd1.fa | 4 / 0 / 0 | 3 / 0 / 0 | 2 / 0 / 0 | 1188 MB |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.fa (no alt) | — | 0 / 0 / 0 | 0 / 0 / 0 | — |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 1068 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 1 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 882 MB |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 0 / 0 / 0 | 0 / 1 / 0 | 0 / 1 / 0 | 993 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 1 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 826 MB |
| SEQC2 69.87 Mb FFPE union (in / out / union) | GRCh38.d1.vd1.fa | 0 / 0 / 0 SNV | 0 / 0 / 0 SNV | 0 / 0 / 0 SNV | 1033 MB |
| SEQC2 69.87 Mb fresh vs. FFPE union | GRCh38.d1.vd1.fa | 2 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 777 MB |
| SEQC2 WES N1 vs. N2 / N2 vs. N1 (whole BAM) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 1052 MB |
| COLO829BL chr22 50/50 split (markdup, both orders) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 532 MB |
| COLO829BL chr22 50/50 split (unmarked 11.92% dups) | GRCh38.d1.vd1.fa | 37 / 0 / 0 & 39 / 24 / 5 | 6 / 0 / 0 & 23 / 24 / 5 | 6 / 0 / 0 & 1 / 10 / 5 | 665 MB |
| SEQC2 chr20 thinned normal (5x / 10x / 20x / 40x) | GRCh38.d1.vd1.fa | 0 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | — |
| COLO829BL chr22 markdup thinned (5x / 10x / 16.5x) | GRCh38.d1.vd1.fa | 87 / 5 / 0 & 273 / 3 / 0 | 66 / 0 / 0 & 238 / 2 / 0 | 56 / 6 / 0 & 87 / 14 / 0 | — |

## Known issues (0.7.0)

- **3.09-Gb adaptive PELT runtime & memory:** Adaptive PELT across 24 full contigs finishes in **577.6 s** (vs. 584.1 s in v0.6.0) at **31.95 GB** RSS (vs. 30.73 GB; `converged = true, cap_hit = false`, ploidy **3.10290**).
- **Unmarked duplicates & extreme low-depth normals:** Markdup `COLO829BL` stays 0/0/0; unmarked `COLO829BL` emits 3/0/0 (`eval/solvus`, 6/1/0 B vs. A), 6/0/0 & 1/10/5 on the v0.5.0 split, and 4-start EM yields 0/0/19/24 SNVs (5/5 dedup nulls 0 spread). Thinned 5x emits 56/87 SNVs (from 69/240), 10x emits 6/14 (from 0/2), 16.5x stays 0/0.
- **Low-purity & small-target limits:** Held-out 2 5% chr21 stays at 0.015 (2/0); `SEQC2 AmpliSeq` indels traded 1 FP (12/1 to 12/2, 0.8000); tumor-only `fd_30_40m` SNV shifted 0.112 to 0.101; two-haplotype indel realignment shipped in v0.8.0; mate-pair `CalNormalSlot` R1/R2 swap symmetry & full local indel assembly remain queued for a future release.

## Key capabilities

- **Unified 17-hypothesis locus caller:** Scores SNVs and indels under one unified 17-hypothesis model (symmetric SNV and indel multi-allelic denominator at `models.hpp:814`) using a shared-overdispersion null, exact Binomial shared-artifact model, germline het/hom, orientation damage (FFPE/8-oxoG), strand, read-end, soft-clip, quality, mismatch, multi-allelic, duplex-discordance, and untruncated `H_shared_abs` hypotheses.
- **LOH-invariant dispersion and region-robust `kappa_sub`:** Estimates baseline SNV `kappa_sub` from the matched normal via centered chunk-level Student-t4 IRLS (paired with `fit_rtbb_tumor_2d_bma` tumor-channel dispersion) right-truncated MAP (invariant to tumor LOH), and fits 10 of 12 repeat-bin SNV/indel dispersions via pooled normal-only 2- and 3-component RT-BB MAP.
- **Hierarchical-Bayes VAF prior:** Replaces fixed pseudo-count shrinkage with a 145-model `q`-marginalized 2-component Bayesian model average over Beta VAF priors under a unit-information KL prior and exact Gamma-Poisson thinned-process marginal evidence (Jeffreys rate prior).
- **Indels and structural deletions up to 2,000 bp:** Combines CIGAR extraction (up to 250 bp), symmetric right/left soft-clip resolution (15 to 250 bp), banded affine-gap Viterbi local realignment, and supplementary `SA`-tag split-read plus discordant-pair deletion calling (251 to 2,000 bp) with exact normalized alleles.
- **Hierarchical marginalized CNV, purity/ploidy, and CCF:** Runs exact 2-channel PELT segmentation over 100 kb depth and folded-BAF bins when no BED is supplied, then marginalizes discrete copy-number states using an algebraic symmetric `box-t4` LRR kernel, shared 37-point `_SIGMA_SEG_GRID`, golden-ratio dynamic `sigma_p`, Gerstung molecular-clock `tau`, and a 2D marginal Bayes factor.
- **Automatic duplex ctDNA collapsing:** Detects `MI` (or `RX`) UMI tags automatically, collapsing PCR duplicates and separating concordant duplex pairs from single-strand damage without a separate mode switch.
- **Single-cell allele-specific CNV:** Uses Gauss-Markov BLUE gene weighting, deterministic even/odd cross-fitted 2-component cell-mixture EM, exact quadrature spike-and-slab ARD, and optional phased allele balance to suppress depth shifts and focal lineage bursts while detecting copy-neutral LOH.
- **Deterministic, safe, and portable:** Disjoint-slice OpenMP parallelism guarantees byte-identical VCF, JSON, and segment outputs across 1 and 4 threads, with strict `SEQ='*'` and `QUAL='*'` guards, GCC 15 compatibility, and clean Clang builds (`-Wall -Wextra -Werror`) under Apache-2.0.

## Installation

```bash
pip install solvus
```

If system `libhts-dev` cannot be installed and you want to link against `pysam`'s bundled `htslib` under PEP 517:

```bash
pip install pysam numpy scipy setuptools pybind11 && pip install --no-build-isolation solvus
```

`htslib` (`libhts-dev >= 1.16` on Debian/Ubuntu, `brew install htslib` on macOS, or `conda install -c bioconda htslib`) is **required** when building SOLVUS from source (`setup.py` probes system prefixes, `pkg-config`, and `pysam`'s bundled headers/library, and refuses to build without `htslib` unless `SOLVUS_ALLOW_NO_HTSLIB=1` is explicitly set; `call_somatic()` raises `RuntimeError` if built without `htslib`).

## Quick start

```bash
# Paired tumor/normal SNV, indel/SV (<= 2,000 bp), adaptive CNV, purity/ploidy, and clonal CCF
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --out results/ --threads 8

# Optional phased germline VCF (for example from CHIASM or CARINA)
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --phased-vcf phased.vcf.gz --out results/

# Direct array-level CNV, purity/ploidy, WGD, and CCF inference
solvus ploidy --input panel.npz --out ploidy.json

# Single-cell allele-specific CNV inference
solvus sccnv --input scrna.npz --out sccnv.json
```

```python
import solvus

res = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
print(res["purity"], res["ploidy"], res["is_wgd"], res["n_clones"])
```

## Benchmarks (v0.7.0)

All summary metrics below are backed by [benchmarks/numbers.json](benchmarks/numbers.json) and the release verification ledger (`v0.7.0` freshly measured on somatic, indel, WGS, open-tier, and all 8 GSE148673 scRNA suites; 960 Suite C ploidy nulls carried over with unchanged `ploidy.py`).

### Independent Open Benchmark (eval pack rev 2) & v0.7.0 Sealed Evaluation

On the frozen 15-dataset open-tier eval pack rev 2 (16 threads, 1,244 s, peak RSS **4.67 GB**), `solvus==0.7.0` reaches mean SNV F1 **0.8166** (**+5.82 pp** vs. best incumbent) and mean Indel F1 **0.6195** (**+11.48 pp**).

*Note on rev 1 vs. rev 2:* Eval pack rev 2 fixed 67 of 709 `giab_ctdna` `HG004`-minus-`HG005` indels and the open-gate trap stride (`i * 380`). Deltas above are strictly against rev 2's own incumbent bars; v0.4.1 on rev 1 was 0.8048 SNV (+4.65 pp) and 0.5330 indel (+5.95 pp).

- **AmpliSeq & WES:** `SEQC2 AmpliSeq` reaches **0.9534** SNV (256/1) and **0.8000** indel (12/2). `SEQC2 WES FD1` is 0.8842 / 0.7765; `24h FFPE WES` is 0.7108 / 0.6420; `WGS chr16` is **0.9330** / **0.8378**.
- **COLO829:** `chr20` reaches 0.9105 SNV / 0.5517 indel at **3.88 GB** RSS; `chr22` is 0.7923 / 0.2857; `25% purity chr20` is 0.8864 / **0.3846**; 22-autosome ploidy is **3.2327**.
- **ctDNA titration (200x GIAB, rev 2 truth):** 1% VAF: SNV 0.3004, indel 0.2853; 2% VAF: SNV 0.6719, indel 0.5204; 5% VAF: SNV 0.9539, indel 0.8098; 10% VAF: SNV 0.9856, indel 0.9203.
- **Single-cell CNV (`GSE148673`, 8/8 matched split):** `DCIS1` **0.9982** (17 chr), `TNBC1` **0.9969** (15), `ATC1` **0.9813** (9), `TNBC2` **0.9984** (16), `TNBC3` **0.9600** (17), `TNBC4` **0.9627** (15), `ATC2` **0.9399** (3), `ATC3` **0.9687** (12; 0/0 normal splits across all 8).
- **Open-tier nulls (8/8):** `COLO829BL` markdup **0/0/0**, `HG005` chr21 **0/0/0**, `SEQC2 WES N1 vs N2` **0/0/0**, 69.87 Mb FFPE union **0 FPs**, open-gate traps **49/50** (0/20 strand, 0/20 read-end, 0 bg), whole-BAM fresh vs. FFPE **0/0/1**, reverse **2/0/0**, unmarked `COLO829BL` **3/0/0** (B vs. A 6/1/0).
- **Sealed-tier somatic (v0.7.0, 6 blind datasets):** SNV F1 **0.7279** (+0.0004 vs. v0.6.0; vs. best incumbent 5W/0T/1L, +0.0017, CI [-0.0399, +0.0433]). Indel F1 **0.5601** (+0.0081 vs. v0.6.0; vs. best incumbent 5W/0T/1L, precision-driven, +0.0780, CI [-0.0069, +0.1629]). Deltas vs. v0.6.0 not distinct from zero at n=6; both CIs span zero; 6/6 converged, wall 1.073x, RSS 0.994x.
- **Sealed-tier scRNA (6 rotated tumors):** Mixed-cell F1 rose **0.6591 to 0.9889** (rescuing 2/6 zero-F1 collapses; near parity with `infercnvpy` 0.9772); AUROC **0.9943** (v0.6.0 already 0.9940; `infercnvpy` 0.9908, CI [-0.0009, +0.0081]); 11/12 normal splits clean (1/12 fails in both). Caveat: some labels derive from expression CNV and normals are immune/stromal.
- **Sealed-tier limits:** The sole standard-somatic loss remains a disjoint 9.99% low-purity mixture (0.0000 F1), and 1 out-of-modality stress input remains unsolved (SNV ~0.03, indel 0.0; RSS halved ~40 to ~18 GiB). Open-tier mean gains exceed sealed-tier gains because the single amplicon panel (+10.3 pp SNV, +18.8 pp indel) accounts for most of the open mean delta.

### Full 3.09-Gb 50x Human WGS (SEQC2 HCC1395 / HCC1395BL)

End-to-end calling on `WGS_FD_T_1.bwa.dedup.bam` (64.6 GB) vs. `WGS_FD_N_1.bwa.dedup.bam` (67.3 GB) across all 24 primary contigs (`chr1–22, X, Y`; 3,088,269,832 bp) on 32 threads:

- **Runtime, memory & ploidy (v0.7.0):** Adaptive PELT (`is_full_contig_bed`) finishes in **577.6 s** (vs. 584.1 s in v0.6.0) at **31.95 GB** `VmHWM` (vs. 30.73 GB; `OPENBLAS=1`, 32t). Recovers purity **0.99491**, DNA fraction **0.99671**, ploidy **3.10290** (vs. 3.15 ASCAT), and **0** warnings (`converged=true, cap_hit=false`).
- **Genome-wide `SEQC2_HC_v1.2.bed` accuracy:** SNV F1 **0.93678** (vs. 0.93714; -40 TP / -16 FP; 35,850 TP / 1,242 FP; prec 0.9665); indel <=50 bp **0.83381** (+0.95 pp; 1,322 TP / 231 FP; all-size **0.79060**; PASS indels 11,593 to 12,847).

### New held-out centers, FFPE, 1 ng input, and CASTLE 200x lines

Across five new SEQC2 chr15 slices (40 to 60 Mb, 19.63 Mb HC), SOLVUS 0.7.0 beats both Mutect2 and LoFreq on NC fresh (0.961), NV NovaSeq (0.984), and all three FFPE and 1 ng SNV slices, and beats Mutect2 on all five indel slices by 35 to 48 points (6 true indels/slice; 2 on Hs578T, 12 on HCC1954).

Carried-over v0.4.0 4-thread wall times are 55x to 64x faster than Mutect2 (19x to 28x faster than LoFreq).

| Dataset | SOLVUS 0.7.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.7.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NC fresh WGS (chr15, 20 Mb) | 0.961 | 0.936 | 0.957 | 0.800 (0.727) | 0.375 | 6.0 s |
| NV NovaSeq WGS (chr15, 20 Mb) | 0.984 | 0.963 | 0.970 | 1.000 (1.000) | 0.526 | 14.2 s |
| 6h FFPE IL WGS (chr15, 20 Mb) | 0.898 | 0.840 | 0.848 | 0.727 (0.667) | 0.250 | 11.6 s |
| 2h FFPE GZ WGS (chr15, 20 Mb) | 0.895 | 0.860 | 0.847 | 0.600 (0.545) | 0.182 | 8.0 s |
| 1 ng input WGS (chr15, 20 Mb) | 0.924 | 0.869 | 0.864 | 0.667 (0.667) | 0.320 | 7.7 s |
| Hs578T 200x WGS (chr16, 20 Mb)* | 0.783 | 0.871 | 0.944 | 0.667 (0.667) | 0.083 | 47.3 s |
| HCC1954 200x WGS (chr16, 20 Mb)* | 0.936 | 0.944 | 0.915 | 0.800 (0.800) | 0.414 | 49.0 s |

*On the two 200x CASTLE chr16 slices (10 to 30 Mb), Mutect2 timed out at 40 min unsharded and was run across four parallel 5 Mb shards at 2 threads each; the table reports the summed shard time (wall time 1051 s and 1010 s).

### Earlier held-out SEQC2 suites (EA/LL, NS, and IL centers)

Across all 19 matched 4-thread SEQC2 held-out slices (carried-over v0.4.0 wall times below), carried-over v0.4.0 ran 37.8x to 114.0x faster than Mutect2 and 17.5x to 54.3x faster than LoFreq. Indels are scored up to 50 bp to match the SEQC2 truth VCF cap (unfiltered F1 in parentheses when larger deletions are called).

| Dataset | SOLVUS 0.7.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.7.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| EA fresh WGS (chr18, 20 Mb) | 0.962 | 0.970 | 0.960 | 0.961 | 0.966 (0.933) | 0.875 | 10.9 s |
| LL fresh WGS (chr18, 20 Mb) | 0.939 | 0.933 | 0.929 | 0.895 | 0.857 (0.828) | 0.757 | 7.6 s |
| EA fresh WGS (chr17, 15 Mb) | 0.955 | 0.945 | 0.939 | 0.935 | 0.667 (0.615) | 0.667 | 10.4 s |
| 6h FFPE WGS (chr18, 20 Mb) | 0.841 | 0.865 | 0.823 | 0.726 | 0.786 (0.759) | 0.533 | 13.0 s |
| 20% DNA, 80x (chr18, 20 Mb) | 0.845 | 0.836 | 0.793 | 0.793 | 0.636 (0.609) | 0.667 | 11.2 s |
| 10% DNA, 80x (chr18, 20 Mb) | 0.620 | 0.618 | 0.529 | 0.560 | 0.400 (0.400) | 0.444 | 10.2 s |
| 5% DNA, 80x (chr18, 20 Mb) | 0.342 | 0.280 | 0.239 | 0.220 | 0.333 (0.333) | 0.300 | 10.8 s |

| Dataset | SOLVUS 0.7.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.7.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.934 | 0.914 | 0.906 | 0.908 | 0.952 (0.909) | 0.667 | 3.3 s |
| NS fresh WGS (chr19, 15 Mb) | 0.939 | 0.928 | 0.929 | 0.851 | 0.786 (0.786) | 0.667 | 8.2 s |
| 24h FFPE-F WGS (chr21, 20 Mb) | 0.905 | 0.903 | 0.861 | 0.837 | 0.957 (0.917) | 0.667 | 10.7 s |
| 50% DNA, 50x (chr21, 20 Mb) | 0.899 | 0.888 | 0.848 | 0.874 | 0.952 (0.909) | 0.710 | 12.0 s |
| 20% DNA, 50x (chr21, 20 Mb) | 0.686 | 0.686 | 0.607 | 0.583 | 0.625 (0.588) | 0.364 | 4.4 s |
| 10% DNA, 80x (chr21, 20 Mb) | 0.543 | 0.521 | 0.380 | 0.335 | 0.308 (0.308) | 0.471 | 7.2 s |
| 5% DNA, 80x (chr21, 20 Mb) | 0.015 | 0.140 | 0.084 | 0.093 | 0.000 (0.000) | 0.000 | 7.2 s |

| Dataset | SOLVUS 0.7.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.7.0 Indel <=50 (all) | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IL fresh WGS (chr22, 15 Mb) | 0.968 | 0.963 | 0.937 | 0.932 | 0.828 (0.774) | 0.667 |
| 24h FFPE IL WGS (chr22, 15 Mb) | 0.824 | 0.818 | 0.728 | 0.582 | 0.815 (0.759) | 0.417 |
| 10% DNA, 80x (chr22, 15 Mb) | 0.698 | 0.700 | 0.616 | 0.657 | 0.529 (0.500) | 0.480 |
| 5% DNA, 80x (chr22, 15 Mb) | 0.425 | 0.420 | 0.400 | 0.373 | 0.077 (0.074) | 0.111 |

On full-chromosome benchmarks (16t), SOLVUS 0.7.0 reaches SNV F1 0.950, indel <=50 bp 0.815, all 0.733 on IL chr22 and SNV F1 0.947, indel <=50 bp 0.889, all 0.847 on dev chr20.

### Real null controls (bidirectional)

All 19 forward-order real normal-vs-normal and FFPE-normal slices below are freshly measured on v0.7.0 and return diploid purity 0.000 and ploidy 2.000; the historical 50-run bidirectional reverse-order purity checks are carried over from v0.4.1. On the five chr15 nulls, SOLVUS 0.7.0 emits 1 SNV FP vs. 132 for Mutect2 and 121 for LoFreq (3 indel FPs vs. 100).

| Null pair | 0.7.0 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | Indel FP (0.7.0 / M2) | 0.7.0 Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: |
| NV1 vs NV2 N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.000 | 0.102 | 0 / 3 | 0.00 / 2.00 |
| NC vs NV N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.051 | 0.153 | 1 / 0 | 0.00 / 2.00 |
| 6h FFPE-IL-N vs NC-N (chr15, 20 Mb, new) | 0.000 | 3.769 | 3.209 | 0 / 14 | 0.00 / 2.00 |
| 2h FFPE-GZ-N vs NV-N (chr15, 20 Mb, new) | 0.051 | 0.662 | 1.019 | 0 / 8 | 0.00 / 2.00 |
| 1 ng N vs NC-N (chr15, 20 Mb, new) | 0.000 | 2.241 | 1.681 | 2 / 75 | 0.00 / 2.00 |
| EA vs LL N-vs-N (chr18, 20 Mb) | 0.000 | 0.993 | 0.567 | 0 / 14 | 0.00 / 2.00 |
| EA vs LL N-vs-N (chr17, 15 Mb) | 0.000 | 1.479 | 1.218 | 1 / 14 | 0.00 / 2.00 |
| 6h FFPE-A-N vs EA-N (chr18, 20 Mb) | 0.000 | 4.537 | 2.978 | 0 / 28 | 0.00 / 2.00 |
| NS N-vs-N (chr21, 20 Mb) | 0.000 | 0.558 | 1.723 | 0 / 5 | 0.00 / 2.00 |
| NS N-vs-N (chr19, 15 Mb) | 0.000 | 1.189 | 2.237 | 0 / 7 | 0.00 / 2.00 |
| 24h FFPE-F-N (chr21, 20 Mb) | 0.051 | 2.839 | 1.419 | 0 / 15 | 0.00 / 2.00 |
| IL N-vs-N full (chr22, 50.8 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| IL N-vs-N slice (chr22, 15 Mb) | 0.000 | 0.701 | 0.771 | 0 / 8 | 0.00 / 2.00 |
| 24h FFPE-IL-N (chr22, 15 Mb) | 1.612 | 6.658 | 4.275 | 1 / 14 | 0.00 / 2.00 |
| GIAB HG002 N-vs-N (chr22, 10 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| Dev fresh N-vs-N full (chr20, 64.4 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.101 | 0.505 | 0 / 1 | 0.00 / 2.00 |
| Dev 24h FFPE-N (chr20, 15 Mb) | 0.000 | 2.424 | 2.491 | 0 / 26 | 0.00 / 2.00 |
| Dev GIAB N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.000 | 0 / 0 | 0.00 / 2.00 |

### Allele-specific CNV, purity, ploidy, and WGD (20 panels)

![SOLVUS v0.4.0 CNV, ploidy, WGD, single-cell CNV, and CPU scaling (v0.4.0 baseline)](figures/fig2_cnv_wgd_sccnv_scaling.png)

*Figure 2 plots v0.4.0 baseline values; see the updated v0.7.0 panel table below (15/16 tumor panels detected vs. 13/16 in v0.4.0/v0.4.1).*

Without a phased VCF, SOLVUS 0.7.0 detects **15 of 16** tumor panels under the 2D quadrature Bayes factor with refined-mode peak substitution (threshold 2.30), catching 10% 50x (20.40), 10% 30x (11.68), and 5% 50x (3.31) while keeping all 4 nulls cleanly negative (-31.96 to -11.43; 5% 30x abstains at 1.33).

Across the 11 existing detected panels, mean f_DNA error is **0.0075** (0.0080 excluding 10% 50x) and matched-block ASCAT ploidy MAE is **0.137** (v0.4.1: 0.107).

| Panel (SOLVUS 12t / FACETS 1t) | Split | True f_DNA | 0.7.0 f_DNA | FACETS f_DNA | 0.7.0 Ploidy | 0.3.1* Ploidy | FACETS Ploidy | LOH F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% NC (40x) | New | 1.000 | 0.996 | 0.962 | 2.887 | 2.943 | 5.795 | 0.986 |
| HCC1395 100% NV (80x) | New | 1.000 | 0.996 | 0.969 | 2.887 | 3.075 | 5.569 | 0.986 |
| HCC1395BL NC vs NV null | New | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% EA (50x) | Held-out 3 | 1.000 | 0.996 | 0.841 | 2.868 | 2.962 | 2.979 | 0.986 |
| HCC1395 100% LL (40x) | Held-out 3 | 1.000 | 0.997 | 0.962 | 2.943 | 2.943 | 5.681 | 0.986 |
| HCC1395 75% (50x) | Held-out 3 | 0.750 | 0.741 | 0.986 | 2.685 | 2.815 | 7.512 | 0.986 |
| HCC1395 10% (50x) | Held-out 3 | 0.100 | 0.098 | 0.313 | 2.741 | 2.000 | 2.126 | 0.959 |
| HCC1395 5% (50x) | Held-out 3 | 0.050 | 0.037 | 0.000 | 3.019 | 2.000 | 2.000 | 0.897 |
| HCC1395BL EA vs LL null | Held-out 3 | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% NS (50x) | Held-out 2 | 1.000 | 0.996 | 0.944 | 3.151 | 3.792 | 2.591 | 0.986 |
| HCC1395 20% (50x) | Held-out 2 | 0.200 | 0.188 | 0.153 | 2.574 | 2.593 | 1.795 | 0.959 |
| HCC1395BL NS null | Held-out 2 | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% IL (50x) | Held-out 1 | 1.000 | 0.997 | 0.960 | 2.981 | 3.259 | 2.805 | 1.000 |
| HCC1395 75% (30x) | Held-out 1 | 0.750 | 0.738 | 0.986 | 2.667 | 2.815 | 7.614 | 0.986 |
| HCC1395 10% (30x) | Held-out 1 | 0.100 | 0.092 | 0.229 | 2.667 | 2.000 | 2.042 | 0.919 |
| HCC1395 5% (30x) | Held-out 1 | 0.050 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% (30x) | Dev | 1.000 | 0.996 | 0.988 | 2.849 | 2.925 | 4.775 | 0.986 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.484 | 0.495 | 2.648 | 2.667 | 2.854 | 0.986 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.187 | 0.448 | 2.556 | 2.500 | 2.944 | 0.959 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |

*v0.3.0 ploidy shown for the three new panels (NC, NV, and NC vs NV null). Across the 13 existing detected panels (now including 10% 30x and 5% 50x), mean f_DNA error is 0.0079.

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), carried-over v0.4.0 reached 14/14 WGD (v0.7.0 verified 9/9 dev and 0/960 (unchanged `ploidy.py`) Suite C nulls) and 14/14 clone-count accuracy (0.000 ploidy MAE; dev purity MAE 0.0011 phased and 0.0009 unphased, down from 0.0119 in v0.3.1; held-out 0.0014 phased and 0.0013 unphased).

### Traps, long indels, ctDNA, single-cell CNV, and null battery

- **Synthetic traps and duplex ctDNA:** 45/45 true variants (30 SNVs, 10 indels, 5 TiN, 0/30 traps, 0 bg); 48/48 duplex ctDNA (0 null FPs); 10/10 large indels (90–220 bp); 5/5 structural deletions (350–1,400 bp). Pooled `jointH` amplicon challenge: 0/96 traps in both orders; `ampNA/ampNB`: 0/0/0 in both orders.
- **Ploidy & base-quality nulls:** 0/960 synthetic ploidy nulls (0/400 Uniform-LRR up to `S = 1,280`, 0/180 `sigma_p` up to 0.35, 0/240 `_SIGMA_P_HI_MULT`, 0/60 `Beta`/ramp, 0/80 hypermutated diploid; max log-BF -1.39), 0/20 replicate `f00` nulls, 0/16 real bidirectional nulls, and 0/6 NovaSeq Q30/Q37/Q10 base-quality shift nulls.
- **Single-cell CNV:** 0 false calls across all 45+ null checks (PBMC 3k random/cross-lineage, Poisson redraws, 3x/5x depth shifts, linear ramps, deepest-vs-shallowest, 16/16 `log1p`/binary nulls, `DCIS1` `N_epi` vs. `N_nonepi` 0/0, `gene_chr` shuffle 0/5), and 4/4 spiked events recovered (TPR 1.0, FPR 0.0).
- **Determinism, CRAM, and RC parity:** Zero RNG calls in `src/` or `python/`. Byte-identical 1t vs. 4t and 40-interval CRAM vs. BAM; `tied`/`high`/`low_pooled` hold 58/0 (`first = 68`). Full-`chr22` RC: 639 vs. 638 SNVs (636 shared, 5 diff; 8.03% `kappa_sub` drift); R1/R2 swap diffs (27 / 5 / 9) remain queued for a future release.

### CPU scaling and peak memory (paired v0.6.0 vs. v0.7.0)

Paired isolated interleaved runs (live `v0.6.0` `9460a778` vs. `v0.7.0`; 3 repeats after 1 warmup, fresh-subprocess `VmHWM` on a 16-vCPU host; median reported):

| Workload | v0.6.0 wall | v0.7.0 wall | v0.6.0 RSS | v0.7.0 RSS |
| --- | ---: | ---: | ---: | ---: |
| 10 Mb dev chr20 (1t) | 19.53 s | 19.56 s | 197.1 MB | 197.1 MB |
| 10 Mb dev chr20 (4t) | 8.25 s | 8.21 s | 268.6 MB | 268.6 MB |
| 10 Mb dev chr20 (8t) | 6.80 s | 6.81 s | 365.6 MB | 365.6 MB |
| 10 Mb dev chr20 (16t) | 5.60 s | 5.33 s | 556.4 MB | 556.6 MB |
| Full chr20 (16t) | 21.20 s | 21.28 s | 1252.7 MB | 1251.5 MB |
| Full chr22 (16t) | 30.62 s | 30.73 s | 1045.8 MB | 1044.8 MB |
| 20% 22-autosome panel (16t) | 17.88 s | 16.93 s | 652.1 MB | 651.9 MB |
| 2000x duplex ctDNA (4t) | 1.53 s | 1.51 s | 220.5 MB | 220.4 MB |
| SEQC2 AmpliSeq BED (4t) | 29.51 s | 30.13 s | 2298.4 MB | 2324.6 MB |
| COLO829 chr20 ~100x (4t) | 289.27 s | 278.58 s | 2594.0 MB | 2594.0 MB |
| COLO829 chr20 ~100x (16t) | 97.41 s | 96.20 s | 3896.5 MB | 3895.9 MB |

## Limitations

- **Structural deletions above 900 bp (`901–2,000 bp`):** Intra-read `CIGAR D` deletions in `901–2,000 bp` are routed to the SV scanner alongside split-read alignments, so recall can drop when aligners split read support across both representations at the same locus.
- **Structural state-space limits:** Copy-number states cap at CN <= 8, ploidy search and EM refinement stay inside the canonical prior support `[1.40, 4.70]`, purity >= 1.5%, <= 5 clones, `pi_som <= 2e-3`, human germline priors 7e-4/3e-4, >= 2 alt molecules, VAF >= 0.0005, and `alpha_TiN <= 0.25`.
- **Whole-genome runtime & unmarked duplicates:** 3.09-Gb adaptive PELT runs in 577.6 s (32t, `OPENBLAS=1`) at 31.95 GB RSS; unmarked duplicates (no `0x400` flags) emit a warning and require `samtools markdup` on shotgun WGS/WES.
- **Deferred symmetry, realignment & priors:** Mate-pair `CalNormalSlot` template collapse (`giab_05` R1/R2 swap), `B >= 0.5` contact-direction math, full local indel assembly, and a non-spike `str_t_max` prior remain queued for a future release.
- **Open C3 constants:** 24 baseline v0.7.0 measured open cliffs/edges (`docs/c3_v070_literal_classification.tsv`), 25 inventoried v0.8.0/v0.8.1 literals, and 3 newly swept v0.9.0 cliff constants plus 57 unswept empirical scales (`docs/c3_v090_literal_classification.tsv`, `C3_CONSTANT_AUDIT.md`).
- **Indels & SV span:** Structural deletions cover 51–2,000 bp (larger SVs, inversions, and translocations are out of scope); very long microhomology indels (>50 bp) have lower recall than <=50 bp indels.
