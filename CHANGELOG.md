# Changelog

All notable changes to SOLVUS are documented in this file.

## [0.18.0] - 2027-01-01

### Changed
- **A whole genome in five minutes.** COLO829 and its normal, PacBio HiFi at 41x and 42x, take 297 s on 180 threads (2,034 s with 0.17.0). Reading, learning and judging now use all threads. 16, 60 and 180 threads write the same files.
- **Purity and ploidy know that only some of the cells may have a change.** Before, every segment had whole copy numbers in all cells, so a tumour with subclones fitted better as a genome of twice the copies. Now a segment may also be a mixture of two states that differ by one copy. The evidence of a karyotype is averaged over the scales of noise instead of taken at the best one, and how often genomes double is the only prior of the mean copies.
- **Depth of an exome without its target list.** Bins with only stray reads no longer set what depth is usual.
- The fit of the mixture of clones, the segmentation and the scores of karyotypes moved from Python to C++. The Python code for these steps in a build without the extension is gone, since every build has it.

### Fixed
- **Ploidy twice as high as it is.** The COLO829 genome read 6.1, and now reads 3.2 (3.0 by ASCAT).
- **A tumour found in a pair of normals.** HG002 by AVITI against HiFi over the HLA region read a purity of 0.66 and a ploidy of 5.9, because inherited variants that the normal had missed counted as evidence. It reads 0 and 2 again. The pair was misread in one of three forms of input.
- **Exomes without a target list.** A pure cell line read a purity of 0.50 (FFPE) and 0 (fresh); both now read 0.995, with ploidies of 2.90 and 2.93.

### Measured against 0.17.0
24 paired real runs with 16 threads, each version twice in turn on the same machine, and two 15 Mb parts of HG008 chr20.

- **Calls, pairs.** The passing SNVs and structural variants are the same in all 33 runs, and the indels in 31. The other two are Nanopore: HG008 chr20 loses 4 and gains 2 (F1 0.236 to 0.210), COLO829 chr20 loses 3 and gains 4 (0.226 to 0.222). In the COLO829 genome, 32 indels are lost and 14 gained of 3,863; SNVs (41,191) and structural variants are the same.
- **Why indels move at all.** The sums over threads are made in another order, which changes their last digits. The indel model stops after a fixed number of rounds, before it has settled, and on noisy long reads it can magnify such a difference. Changing one sum of 0.17.0 itself by one part in 10^12 to 10^15 gives 25 to 31 indels on paired HG008 Nanopore (28 unchanged, 26 with 0.18.0), and 195 to 1,014 without the normal (1,319 unchanged, 530 with 0.18.0). On paired COLO829 Nanopore it gives 40 or 41 (41 unchanged, 42 with 0.18.0). So two results lie just outside what these five changes give: this one, and the COLO829BL HiFi normal below. The same build still writes the same files every time, with any number of threads. This is not repaired yet.
- **Ploidy, pairs** (0.17.0, then 0.18.0). COLO829 genome, HiFi: 6.11, 3.18. COLO829 Illumina, 22 chromosomes: 6.39, 3.14 on the whole file and 3.18, 3.13 with regions. SEQC2 FFPE exome: 3.96, 2.91 with its target list. SEQC2 genome, parts: 2.08, 3.01. HCC1395 HiFi chr20: purity 0.81, 0.99. HG008 chr20 stays at 2.0 to 2.1 by all three technologies. HG008 chr19, 1.23 in the draft benchmark: 1.11, 1.21 by HiFi and 1.09, 1.37 by Nanopore. Three parts of HG008, 1.38 in the draft benchmark: 1.21 in both.
- **Ploidy, worse.** On 3 Mb of HG008 chr12 alone, called without naming the region, ploidy goes from 2.6 to 5.3; with the region it stays at 2.6. A simulated mixture with mutated alleles at 5% now reads a purity of 0.12 (0 before); at 10% it stays 0.
- **Purity and ploidy without a normal** are unreliable, as before. HG008 chr20 alone reads 5.6 by all three technologies (6.3, 5.4 and 3.3 before), and with a germline list 1.9, 4.6 and 5.7 (6.3, 2.2 and 2.7). SEQC2 exome with a list goes from 6.2 to 3.5. COLO829 gives purity 0 in 9 of 10 runs, as before.
- **Calls without a normal.** The same in 33 of 38 runs. HG008 Nanopore gives 530 indels (1,319 before) and the COLO829BL HiFi normal 507 (311 before; 275 to 441 when 0.17.0 is changed as above); nearly all are false. Three more differ by 3 to 15 indels. In the COLO829BL HiFi normal 20 SNVs change as well (11 lost, 9 gained).
- **Time.** The 24 paired runs take 2,272 s (2,482 before), 8% less. COLO829 HiFi chr20 is 34% faster and Nanopore 23%. SEQC2 chr16 and the SEQC2 pair of normals take 9% and 6% longer, and ctDNA at 1%, 2% and 5% takes 18%, 94% and 31% longer (5, 24 and 7 s). An exome without its target list takes 318 s (470 before), and loses one indel.
- **Memory.** 22 of 24 paired runs stay below 1 GiB with 16 threads, as before; the largest rise is 48 MiB. The COLO829 genome needs 20.3 GiB with 180 threads (7.3 before), 8.8 GiB with 60 and 4.6 GiB with 16.
- **More threads.** The genome takes 1,344 s with 16 threads, 396 s with 60 and 297 s with 180: on average 83 of 180 virtual processors are busy, since a few very deep places near centromeres are read by one thread each.
- **Controls.** Three pairs of normals (four runs) give no call, and eleven pairs from public archives the same calls as before. 18 million reads on 2 Mb of the centromere of chr4 finish in 12.5 minutes (14 before) without a false call.

## [0.17.0] - 2026-12-31

### Added
- **Structural variants of any size.** Deletions and duplications above 2,500 bp, inversions from 50 bp, and junctions between chromosomes (paired `SVTYPE=BND` records with `MATEID`), from split reads, with a normal or without (experimental). An event that crosses the edge of a 200 kb tile is found.
- **Cancer cell fraction and multiplicity of structural variants** (`CCF`, `MULT`) that take purity and local copy number into account. Where no purity is found, both are missing (`.`) for every variant; 0.16.0 wrote `CCF=0.0000`.
- **Wider copy-number range.** Total copy numbers above 8 are tried up to 10,000, mean ploidy from 0.95 to 6.5, and the number of subclones stops where the Bayesian information criterion does. Depth in 10 kb bins finds homozygous deletions and amplicons from about 30 kb.
- **Wheels** for CPython 3.10 to 3.13 on Linux (x86-64 and ARM, glibc 2.28) and macOS 15 (Apple silicon and Intel), with htslib and OpenMP inside and the licences of what they contain in `THIRD_PARTY_NOTICES.md`. Before, `pip install solvus` always built from source, and on macOS for one thread only. The source archive shrinks from 14.9 to 0.8 MiB.
- **Command line.** `-o` for `--out`, `--version`, a description of every option, and `-o -` for JSON on standard output in `ploidy` and `sccnv`. `OMP_THREAD_LIMIT` is obeyed.
- `benchmarks/reproduce_public.py` checks an installed SOLVUS on synthetic data.

### Changed
- **Genotypes (`GT`) follow the counts beside them.** Before, every tumour had `0/1` and every normal `0/0`.
- **Wrong inputs are refused before any read is looked at.** Exit status 2: lists of variants that are no VCF, are broken off or name other contigs than the alignments; malformed regions; less than 1 thread; an output folder that is a file or `-`; a compressed reference without both its `.fai` and `.gzi` (htslib would have written them beside it). Exit status 3: broken-off BAM and `.bed.gz` files. `infer_cnv_ploidy` refuses negative counts, more alternate reads than reads, and unknown segments.
- **SNV and indel models.** A class of artifacts for bases on which overlapping mates agree. In a pair, the tumour's own artifacts now have rates and base changes of their own, not those of the normal. What only one strand shows is an artifact of a learned rate. A gap in a comparison of alleles costs a little more than a run of changed bases, so that long gaps stay whole.
- **Tumour-only calling with a germline list.** What a list lacks is learned from homozygous sites, region by region, and for gaps by their size. An allele that the list may lack teaches less about new ones.
- **GC correction of read depth** is fitted on steps between neighbouring bins. Fitted on levels, as before, it took part of the copy-number signal away.
- Where a genome and its double fit alike, the published share of doubled tumours (30%, Bielski et al. 2018) decides.
- Every read of the deepest places counts; nothing is thinned.

### Fixed
- With a normal, a somatic variant that a germline list names without a frequency (`AF=.`, or only `AC` and `AN`) was filtered as `GERMLINE`. `AC / AN` is now used where `AF` is absent, and an unknown frequency filters nothing.
- On genomes with more than 4 million candidate sites, more than 8 threads changed what the model learns from, and so could change calls. (No released benchmark is that large.)
- Threads could bring the mates of a junction in any order, and calls near the threshold changed between runs.
- On macOS the extension is linked so that Python's own symbols are found when it is loaded. Before, building with a compiler other than Python's failed at the link.
- A pair of an FFPE normal without base qualities and a fresh normal gave 238 false SNVs; now none.

### Measured against 0.16.0
Pairs: 24 real runs, both orders, 16 threads, and two 15 Mb parts of HG008 chr20 for comparison with earlier releases. HG008 is scored against the NIST v0.4 draft benchmark (`somatic_tumornormal`, `_all.bed`), counting only alleles that the normal lacks, for both versions (123 indels on chr20). Counting all 214 indels of that file on chr20, those of the normal too, indel F1 is 0.67 on Illumina and 0.65 on HiFi (0.66 and 0.64 before). Earlier releases counted the inherited alleles in that file as well on HG008 Nanopore chr19 (122 SNVs, not 111), so 0.15.0 was listed there with 0.830 for SNVs and 0.048 for indels, and 0.16.0 has 0.872 and 0.072 here.

- **Structural variants, chr20.** Of 9 records in HG008, Illumina and HiFi find 9 (before: 2) and Nanopore 6 (0). Of 6 in COLO829, HiFi and Nanopore find 5 (0) and Illumina 2 (0). There was no false call on chr20. The four breakend records of HG008 are two junctions between chromosomes and one inverted junction, which counts twice.
- **Structural variants, chr19 and chr22.** On HG008 chr19 the truth describes a breakage-fusion-bridge chain. By place, HiFi finds 18 of 19 known records with 1 false call (chr19:248365 to chr17:83247136); one deletion of 1,401 bp is missed. Nanopore finds 10 of 19 with none false. The one known deletion of COLO829 Illumina chr22 is missed, as before.
- **Indels, F1.** Mean of 12 Illumina data sets 0.618 to 0.617, of 9 long-read ones 0.430 to 0.446. COLO829 Nanopore 0.179 to 0.226, HG008 Nanopore 0.205 to 0.236, HCC1395 HiFi 0.374 to 0.394, HG008 Illumina 0.882 to 0.896, COLO829 at 25% 0.308 to 0.333. Worse: SEQC2 AmpliSeq 0.938 to 0.903 (one call), COLO829 Illumina chr20 0.257 to 0.211, ctDNA at 1% 0.410 to 0.398, and 10 to 25 Mb of HG008 HiFi chr20 0.926 to 0.880.
- **SNVs, F1.** Mean of 12 Illumina data sets 0.8665 to 0.8661, of 9 long-read ones 0.9194 to 0.9155. No whole-chromosome or exome run falls by more than 0.6 points; 10 to 25 Mb of HG008 Nanopore chr20 falls from 0.927 to 0.895.
- **Tumour-only with a germline list, SNV F1:** better on all ten data sets (three tumours), among them SEQC2 chr16 0.28 to 0.66, COLO829 HiFi 0.14 to 0.32 and SEQC2 exome 0.65 to 0.67. The list is made from each patient's own normal: all its variants, without the true somatic sites. For 0.16.0 it was made otherwise (98.5% of the SNVs), so its values here differ from those of its own release. On SEQC2 chr16 the total of passing SNVs rises from 1,291 to 21,869, of which 1,409 lie in the scored regions: the normal cell line has lost an arm there, and the list with it. HG008 Nanopore rises from 1,219 to 5,718.
- **Tumour-only without a list:** better on 4 of ten and worse on 6, SEQC2 chr16 most (0.21 to 0.14). False SNVs rise on long reads (HG008 HiFi 1,663 to 2,917). HG008 Nanopore gives 1,241 false indels (555 before).
- **Normals alone.** Without a list, calls rise in 4 of nine (COLO829BL Nanopore 2,620 to 4,064, COLO829BL HiFi 2,133 to 2,586, SEQC2 FFPE 143 to 332, SEQC2 chr16 135 to 231), fall in 2 (HG008 Illumina 971 to 802 and HiFi 1,168 to 797), and three stay empty. With a list they fall in 8, to between 229 and 6,422, and the ninth stays empty.
- **Purity and ploidy, pairs.** COLO829, 22 chromosomes: ploidy 3.18 (3.23 before; 3.01 by ASCAT), purity 0.995. HG008 chr20 reads about 2 on Illumina, HiFi and Nanopore. On HG008 chr19 nearly the whole chromosome is left in one parent's copy; one copy and two of it fit alike, and ploidy now reads 1.1 (2.2 before).
- **Purity and ploidy without a normal** are unreliable, as before. COLO829 gives purity 0 in 9 of 10 runs. HG008 chr20 alone reads ploidy 6.3 on Illumina (2.8 before; 2.0 with its normal) and 5.4 on HiFi (2.7 before), and SEQC2 exome with a list 6.2 (3.5 before).
- **Controls.** Three pairs of normals (four runs): no call in either version. Six of at least ten pairs from public archives that gave false calls on 0.15.0 or 0.16.0: 19 false calls (265 before), and none has more than before. Four more, run once: AVITI against HiFi over the HLA region 69 (78 before) and on chrX 1 (3), HG008 Illumina against HiFi 11 (9), and HiFi without base qualities against AVITI 6 (6). An eleventh, AVITI against HiFi in the centromere of chr4, gives 4,608 (5,159 before). In a simulated FFPE stress test 200 false indels and 80 false deletions go to 0.
- **Time and memory.** The 24 paired runs take 2,493 s (2,227 before), 12% longer. Exomes, COLO829 Nanopore and HG008 HiFi chr19 take up to 31% longer; SEQC2 chr16, HG008 Nanopore chr20 and HG008 HiFi chr20 are 2 to 11% faster. 22 of 24 stay below 1 GiB (21 before); the largest rise is 102 MiB, the largest fall 249 MiB. Without a normal, one run each, the ten tumour data sets take 25% longer without a list and 8% with one. HG008 Nanopore takes 1.8 times as long, and the COLO829BL HiFi normal, where learning stops at its limit of 1,000 rounds, 4.8 times.
- **An exome without its target list.** SEQC2 FFPE exome, whole genome, 16 threads: 540 s (290 before), about the same calls (1,384 SNVs; 1,353 before). Purity reads 0.50 and ploidy 3.3 (0.97 and 2.2 before). The sample is a pure cell line with a ploidy of about 3, so the purity is wrong now, and the ploidy was wrong before.
- **Extreme depth.** 18 million reads on 2 Mb of the centromere of chr4 finish in 15 minutes with 3.2 GiB and no false call, with 4 threads and with 16. Version 0.15.0 did not finish in 30 minutes with 4 threads; 0.16.0 was not timed. On 250 kb of it alone (chr4:48.90 to 49.15 Mb) the same pair of normals gives 31 false SNVs.

## [0.16.0] - 2026-12-30

### Added
- Standard 10/11-column VCF v4.3 output with `FORMAT` `GT:AD:AF:DP` and sample names from BAM @RG SM: tags, compatible with `bcftools query`, `bcftools view -s`, and `bcftools norm`. `somatic.vcf.gz` is now written natively with multi-threaded BGZF and `.tbi` or automatic `.csi` indexing for coordinates > 512 Mb, removing external CLI dependencies and the silent plain-gzip fallback.
- Capture-target `.bed` and `.bed.gz` CNV super-binning for WES and targeted panels, plus `benchmarks/reproduce.py` to reproduce paired and tumor-only benchmarks on NIST GIAB HG008 PacBio HiFi data.

### Changed
- Rebuilt the tumor-only engine to model germline states, paralogous variants, LOH, and germline-panel weighting, cutting peak RSS by 45%–70% across COLO829 and HG008 tumor runs and reducing normal-only false calls to 0/0 on COLO829BL chr20 and chr22. SNV F1 rises on COLO829 25% mix (0.1610 -> 0.6101 BAM-only; 0.0669 -> 0.7578 with a donor-normal stand-in germline VCF) and SEQC2 WES (0.0000 -> 0.2020 BAM-only); gnomAD itself was not run.
- Non-barcoded paired calling now runs in a single pass (1.069x faster across 25 paired runs, led by GIAB ctDNA 5% at 1.79x), removes the 16-chunk calibration cap, and warns on non-CPU `--device`. `--germline-vcf` and `--pon-vcf` now use bounded-RAM indexed or streaming queries (151 MiB vs 208 MiB peak RSS on a 200k-record indexed VCF) and keep rare somatic hotspots (`AF` < 0.01) as `PASS` in paired mode.

### Fixed
- Fixed zero-read probes pinning base quality to Q40 and dropping Q30 SNVs, and intersected `--region` with `--regions-bed` when both are provided. Fixed an empty-repeat undefined-behavior crash, tightened `.pbx` file validation, and maintained read-only `site-packages` compatibility under NumPy 2.6.0.

### Known limits
- Tumor-only SNV F1 remains 0.03–0.04 on three of six germline-list runs (HG008 Illumina, HG008 HiFi, COLO829 HiFi) and is 0.0382 (chr20) and 0.0226 (chr22) on unmixed pure BAM-only COLO829. Across 11 tumor runs, true indels found fall 12 -> 2 of 471 (9/11 find none), false SNVs rise on 5/11 tumors (SEQC2 chr16 88 -> 826; COLO829 HiFi 2,713 -> 6,655), and 6 of 11 runs (all COLO829) return purity = 0 and ploidy = 2.
- Without a germline VCF, 2 previously clean normals emit false calls (143 on SEQC2 FFPE, 135 on SEQC2 chr16) while 4 other normals emit 971 to 2,620 false calls. Tumor-only calling is slower on 16/20 runs (14 by 24% or more, up to 7.1x; total 1,039.5 -> 1,423.1 s), and SEQC2 chr16 peak RSS rises (+4.7% tumor, +9.5% normal).
- Single-pass paired calling is slower on SEQC2 exome (0.75x), lowers HG008 ONT 15 Mb indel F1 0.3636 -> 0.3200 (+6 false indels), and shifts COLO829 multi-chr CNV ploidy 3.245 -> 3.230.

## [0.15.0] - 2026-12-29

### Added
- Unified deletion, insertion, and duplication discovery for 1–2,500 bp variants (tested to 2,000 bp) combining CIGAR and intra-chromosomal SA:Z: split-read alignments. On planted 51–2,000 bp variants, recall reached 99.26% on HiFi 75%, 98.89% on ONT 75%, and 85.19% on ONT 30%.
- Zero-dependency PBX v1 (.pbx) input support for single-cell CNV calling via `solvus sccnv --input *.pbx`, including mixed .pbx and array inputs.
- Continuous library-intrinsic base-quality alignment for libraries with missing or mismatched base qualities. On paired missing-quality and capped-Q30 vs Q37 normal data, SNV recall rose from 0/300 to 272/300.

### Changed
- Updated PELT segmentation pruning and added a finite-concentration guard for the Beta-Binomial model, speeding up 22-chr COLO829 CNV calling by 1.12x (52.5 to 47.0 s) with identical purity and ploidy outputs. Across the 25-dataset benchmark against v0.14.0, total wall time fell from 2437.3 to 2398.8 s (1.016x), Open 11-set Illumina gained +0.03 pp on SNVs and +0.23 pp on indels, and long-read indels rose on 7 of 9 datasets.

### Fixed
- Added bounds checks, SA:Z: integer overflow guards, and 128-bit fixed-point accumulators to prevent out-of-bounds memory access and integer overflows.
- Decoupled long-gap rate estimation from short-indel rates, reducing simulated FFPE artifacts on fresh SEQC2 chr16 reads from 240 to 0 and 303 to 0.

### Known limits
- Split-read discovery increased unmatched calls on planted 51–2,000 bp variants from 3 to 5 on HiFi 75% and from 16 to 34 on ONT 75%. Base-quality alignment produced 1 SNV false positive on the paired missing-quality and capped-Q30 vs Q37 normal set and raised shallow-normal SNV false positives from 0 to 1.
- Across the 25-dataset benchmark against v0.14.0, long-read indels dipped on 1 of 9 datasets and tied on 1 of 9. The slowest run was 0.937x as fast, and peak RSS rose on 17/25 runs by up to 3.48%.

## [0.14.0] - 2026-12-28

### Added
- Added a locus- and library-level somatic indel model to separate somatic indels from locus- and library-specific slippage and alignment spread.
- Added deterministic multi-thread tie resolution so variant calls are identical across thread counts.

### Changed
- Streaming read processing with independent per-library FASTA handles for BAM SEQ='=' decoding lowers peak host memory in 25 of 25 benchmark runs by up to 2.51x (22 / 25 runs stay under 1 GiB, up from 7 / 25 in 0.13.0).
- Indel F1 improved on 13 / 21 datasets (11-dataset Illumina mean +0.20 pp; SNV F1 unchanged at 0.8555), with the largest gains on SEQC2 WES (+7.75 pp), SEQC2 AmpliSeq (+7.26 pp), and HG008 ONT chr20 (+2.11 pp). All 21 / 21 normal-vs-normal controls stayed at 0 SNV / 0 IND / 0 SV.

### Known limits
- Runtime increased in 23 / 25 paired benchmark runs, with total time rising from 2,179 to 2,467 s and HG008 ONT 15 Mb running 49% slower (20.8 to 31.0 s).
- Indel F1 fell on 8 / 21 datasets and false-call counts rose on 15 / 21 datasets; excluding SEQC2 WES and SEQC2 AmpliSeq, the remaining 9 Illumina datasets averaged -1.42 pp in indel F1. Illumina indel F1 dropped on COLO829 chr22 (-8.95 pp, +17 extra calls), COLO829 chr20 at 25% tumor-file retention (-3.71 pp), SEQC2 WGS chr16 (-3.64 pp), GIAB ctDNA 1% VAF (-0.76 pp), and HG008 full chr20 (-0.73 pp).
- Long-read indel F1 dropped on HG008 ONT 15 Mb (-1.65 pp), HCC1395 PacBio HiFi chr20 (-1.65 pp), and HG008 ONT full chr19 (-1.22 pp). SNV F1 also dropped on HG008 ONT full chr19 (-0.87 pp) and COLO829 PacBio HiFi chr20 (-0.09 pp).

## [0.13.0] - 2026-12-28

### Changed
- Somatic variant calling now calibrates low-VAF SNVs in deep regions of shallow genomes, fits per-tile spatial error dispersion, treats missing base quality as Q30 in both SNV and indel engines, and learns indel allele-fraction shares directly from indels.
- CNV, ploidy, and scCNV calling now models uneven noise variance, Beta-Binomial BAF overdispersion, and per-cell scCNV overdispersion instead of assuming uniform noise.
- Benchmark F1 increases on several datasets, including HG008 HiFi 15 Mb indel (+2.11 pp), SEQC2 chr16 indel (+1.70 pp), and HG008 ONT chr19 SNV (+0.87 pp) and indel (+0.84 pp). HG008 ONT full chr20 runs 1.11x faster, and peak host memory decreases on 18 of 25 runs (including -92 MiB on COLO829 HiFi chr20).

### Fixed
- Sequencing error pricing now uses the individual's germline base instead of the reference base, eliminating formalin deamination false SNVs on planted-variant BAMs.
- SAMv1 parsing and pileup handling now resolve reference-matching '=' query symbols, mask unused odd-length BAM sequence nibbles, support unnamed reads, handle >= 65,536 distinct insertion strings, and bound normal-gap marker walks to the occupied pileup ring.

### Known limits
- F1 drops on FFPE 24h indel (-1.92 pp), HG008 ONT 15 Mb indel (-0.89 pp), HCC1395 HiFi chr20 SNV (-0.56 pp) and indel (-0.58 pp), and ctDNA 5% indel (-0.46 pp).
- F1 also drops on HG008 ONT chr20 SNV (-0.41 pp) and indel (-0.33 pp), COLO829 chr20 indel (-0.40 pp) and SNV, and the Open 11-dataset Illumina SNV mean (-0.04 pp). Additional F1 drops occur on SEQC2 AmpliSeq SNV, ctDNA 1% SNV and indel, COLO829 ONT chr20 SNV, SEQC2 WES SNV, and ctDNA 2% SNV.
- Runtime is slower on 19 of 25 runs (0.82x to 0.996x, and 0.95x overall across both core and extra long-read runs). Peak host memory rises on 6 runs, including +81 MiB on SEQC2 chr16.

## [0.12.0] - 2026-12-27

### Added
- Phased-copy SNV base likelihood uses linked inherited haplotypes to separate somatic substitutions from sequencing and mapping errors across long and short reads. This raises SNV F1 on HG008 ONT full chr20 (0.8318 -> 0.8950) and HG008 HiFi 15 Mb (0.9535 -> 0.9647).
- Unified 1–900 bp phased indel calling with 901–2,000 bp intra-read HiFi and ONT SV deletion calling. On 50x tumor (75% purity) / 30x normal simulated HiFi, this restores 51–289 bp insertions (110/113 vs 1/113 in 0.11.0) and 277–986 bp deletions (42/46 vs 0/46 in 0.11.0), and finds 5/31 deletions of 1,050–1,479 bp (vs 0/31 in 0.10.0 and 0.11.0).

### Changed
- Long-read runtime and several real-data indel benchmarks improve, including COLO829 HiFi chr20 runtime (357.1 -> 207.2 s) and HCC1395 HiFi chr20 indel F1 (0.3498 -> 0.3900).
- Builds now search system prefixes, `pkg-config`, and pysam's bundled htslib, and fail with install instructions instead of silently building an SNV-only fallback when htslib is absent. Source builds now succeed on Debian 12 (libhts-dev 1.16) and newer.

### Fixed
- Eliminated silent integer overflow at >= 65,536 template depth, enforced ploidy prior-domain consistency, and removed a false SV call (1 -> 0) on a fresh WES vs FFPE normal-vs-normal comparison.

### Known limits
- Indel F1 drops on SEQC2 WES (0.8000 -> 0.7692), SEQC2 chr16 (0.6286 -> 0.6027), HG008 HiFi chr19 (0.8372 -> 0.8241), and COLO829 chr20 with 25% tumor-file retention (0.3429 -> 0.3333). Indel F1 also dips on ctDNA 5%/10% (-0.52 / -0.78 pp), FFPE 24h (-0.49 pp), HG008 Illumina (-0.37 pp), COLO829 HiFi chr20 (-0.10 pp), and the open 11-dataset indel mean (0.5908 -> 0.5896).
- SNV F1 drops on 8 datasets by up to -0.27 pp (COLO829 chr22). On simulated HiFi, 277–986 bp deletion recall (42/46) remains 3 behind 0.10.0 (45/46).
- Peak RSS increases 0.3–31.7% in 23 of 25 runs (largest: SEQC2 chr16, 1,118 -> 1,472 MiB; falls -19.1% on AmpliSeq). In addition, 10 of 11 Illumina runs are slower by 0.1–13.6 s.

## [0.11.0] - 2026-12-27

### Added
- A phased, repeat-aware small-indel engine handles variants <=50 bp and routes structural deletions >50 bp to the structural-variant caller. It includes a runtime-detected AVX-512F edit solver with a portable scalar fallback.

### Changed
- Long-read indel scores rose on PacBio HiFi and ONT datasets, including HG008 HiFi chr19 (0.5604 to 0.8372) and ONT full chr20 (0.1196 to 0.1677). Short-read indel scores rose on SEQC2 WES, SEQC2 chr16, and ctDNA 2/5/10%, bringing the 11-dataset short-read mean indel score from 0.5871 to 0.5908.
- Runtime improved 1.70x across 20 paired BAM runs (2,085.9 to 1,228.4 s) and 1.97x on multi-chr CNV calling (75.3 to 38.2 s).
- BGZF tiling now uses genomic coordinates instead of compressed byte offsets, giving identical `PASS` calls across BGZF compression levels on HG008 HiFi chr19. Together with bounded memory allocation, peak memory dropped by up to 40% in 15 of 20 runs, including ONT chr20 (2,911 to 1,733 MiB).

### Fixed
- An equal-share shared-paralog null model removed false-positive SNVs on an unbedded WES normal-vs-normal pair (59 to 0). All 16 normal-vs-normal runs now return 0 SNVs, 0 indels, and 0 SVs.

### Known limits
- Short-read indel scores dropped on COLO829 chr20 (0.2903 to 0.2373), HG008 Illumina chr20 (0.9262 to 0.8917), COLO829 25% (0.3750 to 0.3429), and ctDNA 1% (0.4189 to 0.3964), as well as on FFPE and AmpliSeq. The 11-dataset short-read mean indel score (0.5908) remains below 0.8.1 (0.6201).
- On SEQC2 chr16, the SNV score dropped from 0.8549 to 0.8533 (610 to 608 TP). Compared with 0.8.1, runtime is slower on SEQC2 chr16, amplicon, and COLO829 25%.
- Peak memory rose by up to 17% in the 5 deep ctDNA and exome runs, with ctDNA increasing from 1,403–1,422 to 1,636–1,656 MiB.

## [0.10.0] - 2026-12-26

### Added
- Runtime CPU detection for AVX2 and FMA acceleration on x86_64 `g++` builds compiled without `-mavx2` (not enabled for `clang++` builds).

### Changed
- Reduced 16-thread runtime by 1.21x across the 18 paired BAM runs (1,588.5 to 1,308.9 s; 1.03x to 1.47x per run) while retaining 0.9.0 EM convergence tolerances. Peak somatic BAM RSS moved from 1,865 to 1,862 MiB.
- Across the 11 open benchmark datasets, mean SNV F1 stayed at 0.8552 and mean indel F1 moved from 0.5870 to 0.5871.

### Fixed
- Fixed reverse-complement SNV asymmetry so calls are symmetric on contigs of any length, including chromosomes whose lengths are not multiples of 64.
- Fixed indel model training to include normal-copy-loss states, eliminating spurious normal stutter attribution when normal copy loss is present.
- Reduced false large deletions across the 12 short-read normal runs from 1 to 0 while keeping 0 SNV and 0 indel calls on normal-vs-normal runs.

### Known limits
- SNV F1 on HG008 HiFi 15 Mb decreased from 0.9647 to 0.9535 (-1.12 pp, 1 extra false positive). Indel F1 on ctDNA 10% decreased from 0.8582 to 0.8574.

## [0.9.0] - 2026-12-25

### Added
- Pair-learned empirical-Bayes SNV model and repeat-aware indel EM model jointly modeling sequencing-error covariates, tumor-in-normal leakage, copy-number and paralog structure, and matched-normal copy loss. The SNV model also applies Bayesian model averaging with a sporadic single-variant baseline for low-TMB samples.

### Changed
- Open 11-dataset short-read SNV mean rose from 0.818347 to 0.855428 (improving on 10 of 11 datasets), and HG008 draft v0.4 SNV and indel scores increased across Illumina, HiFi, and ONT, including Illumina chr20 indel (0.5810 to 0.9262) and HiFi chr19 indel (0.0672 to 0.5604). False small-variant calls across all 14 normal-vs-normal null pairs dropped from 50 to 0 SNV and 0 indel, with 1 large deletion on fresh-vs-FFPE unchanged.
- Peak somatic BAM RSS dropped 2.4x from 4,457 to 1,866 MiB via streaming window collection, with lower peak RSS across all 16 paired runs. Total wall time on the 12-BAM open benchmark dropped 4.0% from 1,181.5 to 1,134.5 s.

### Fixed
- Eliminated NaN values on dense multi-repeat indel loci, as well as numeric overflow and duplicate merged calls across deleted spans. Added VCF 4.2 right-anchor handling at contig position 0.

### Known limits
- Mean open short-read indel F1 fell from 0.6201 to 0.5870, declining on 7 of 11 datasets. Drops were driven most by COLO829 chr20 (0.5517 to 0.2903) and SEQC2 chr16 (0.8378 to 0.5833), along with 10% ctDNA (0.9136 to 0.8582).
- On SEQC2 chr16, missed reference SNVs rose from 56 to 200. Most lost reference calls (153/160) lie in chr16:34.3-38.4 Mb, where the matched normal HCC1395BL lost one copy.
- Global tumor-in-normal leakage detection requires stronger clustered evidence (~60 SNVs at 1 Mb or ~90-100 at 5 Mb at 10-20% tumor-in-normal leakage) than the local spatial-density check in 0.8.1.
- Runtime was 1.01x to 4.3x slower on 9 of 16 paired runs despite the lower total wall time.

## [0.8.1] - 2026-12-24

### Fixed
- Fixed a segmentation fault in tumor-only calling when 2 or more tumor reads carry an indel or right soft clip.
- Stopped tumor-in-normal and indel-calibration false-positive runaways on full-chromosome ONT and 15 Mb HiFi data. SNV F1 rose from 0.01610 to 0.55652 on HG008-T ONT R10.4.1 full chr19 and from 0.05712 to 0.74603 on full chr20, while HG008 HiFi ND-vs-NP chr20 15 Mb null indel false positives fell from 264 to 0 and SV false positives from 2 to 0.
- Fixed a tile-boundary bug where germline indels anchored on the exact last base of a 2 Mb tile were skipped during normal-read prescanning.

### Changed
- Moved allele-count scCNV cross-fitting to C++, cutting 5,000 × 11,000 wall time from 10.933 s to 1.686 s (6.48x faster). With exact BAM scanning optimizations, 16-thread wall time fell -9.9% across 12 open BAMs (1047.8 to 943.6 s) and -4.9% to -17.9% across paired HG008 NP sets.
- Added `-ffp-contract=off` so portable (`-mno-avx2 -mno-fma`) builds produce bit-identical VCF output to `-march=native` builds on SEQC2 WES FD1. Updated SNV and indel allele-count normalization and read-base depth weighting, raising HG008 HiFi chr19 SNV F1 from 0.90830 to 0.91228.

### Known limits
- Full-chromosome ONT calling now emits 0 scored indels on HG008-T ONT R10.4.1 chr19 and chr20 (indel F1 0.00081 to 0.00000 on chr19; 0.00072 to 0.00000 on chr20) and drops chr20 SNV recall from 94.9% to 65.6%. On the HG008 HiFi ND-vs-NP chr20 15 Mb null, 10 clustered paralog SNV false positives remain.
- Calibration and model updates lowered indel F1 on ctDNA (open 11-dataset indel mean 0.621511 to 0.620096), HG008 Illumina chr20 (0.58889 to 0.58101), HG008 HiFi chr19 (0.08333 to 0.06723), and HG008 HiFi ND 15 Mb (0.38889 to 0.35294). A whole-BAM FFPE-vs-fresh null rose from 2 to 3 SNV false positives, and wall time increased on zero-BED SEQC2 WES FD1 (44.92 to 46.19 s) and an FFPE-vs-fresh null (9.57 to 9.81 s).
- With 1–3 distant SNVs beside a cluster, the tumor-in-normal estimate ranges 0.5×–2.2× of v0.8.0 and shifts calls by at most 2 (up to 3 in 1 of 4 synthetic runs with 10 distant SNVs). Under the new C++ scCNV cross-fitting, sparse 40-seed allele-count recall moved from 15 to 14/40 (BAF 0.85, 20%), from 21 to 22/40 (BAF 0.90, 20%), and from 35 to 34/40 (BAF 0.90, 30%).

## [0.8.0] - 2026-12-24

### Changed
- Unified short- and long-read somatic calling with a parallel matched-normal germline-indel pre-scan, a ±150 bp local mismatch window with allele-specific germline-indel masking, spanning-deletion counts at SNV sites, and diploid indel realignment. Normal alternate SNV reads now count at any MAPQ while normal reference reads require MAPQ >= 5, and normal `NDP` includes spanning deletions with MAPQ >= 5.
- On NIST HG008-T tumor-exclusive truth, long-read SNV F1 rose from 0.62963 to 0.88699 on PacBio HiFi full chr20 and from 0.28571 to 0.90698 on ONT R10.4.1 chr20 15 Mb, while indel F1 rose from 0.00000 to 0.16418 and 0.13333 respectively. On short reads, Illumina HG008-T chr20 indel F1 increased from 0.49398 to 0.58889, and the open 11-dataset short-read mean SNV F1 moved from 0.81659 to 0.81826 (indel F1 from 0.61947 to 0.62151).
- Single-cell CNV allele calling now uses deterministic cross-fitting, reducing mean-depth-2 diploid balanced-allele false runs from 88 / 330 to 0 / 330. Ploidy estimation now applies the scale-invariant Jeffreys prior consistently across mode scoring and 2D marginal evidence.

### Known limits
- Total wall time across the 12-BAM open benchmark increased from 871.6 s to 1024.6 s (+17.6%). Slowdowns reach +24% to +45% on ctDNA, +27% on AmpliSeq, and +70% to +87% on ONT normal pairs.
- Allele-count scCNV calls are 2.28x–8.79x slower (up to 11x in some runs), while expression-only scCNV calls are unaffected. Cross-fitting also lowers scCNV recall at sparse 0/1 depth, with BAF 0.85 (20%) recall dropping from 30 to 18/40 (or 22 to 8/40).
- The normal pre-scan misses germline indels anchored on the exact last base of each 2 Mb tile (1 base per 2 Mb).
- Unmarked duplicates in shotgun WGS/WES BAMs cause false calls on normal pairs: unmarked COLO829BL emits false calls and fluctuates between ~4 and ~30 calls across rule toggles, whereas duplicate-marked COLO829BL emits none. Run `samtools markdup` on shotgun WGS/WES inputs.
- Excluding SEQC2 AmpliSeq, the 10-dataset short-read mean indel F1 decreased from 0.6014 to 0.5998. The fresh-vs-FFPE normal pair gained 1 SNV call at chrM:9377 (0 to 1 SNV).

## [0.7.0] - 2026-12-22

### Changed
- Indel calling now increases Beta-Binomial precision when the matched normal shows no nearby indel evidence. On 3.09-Gb 50x WGS, indel F1 (<=50 bp) increased from 0.82432 to 0.83381 (all-size 0.78128 to 0.79060), and genome-wide PASS indels increased from 11,593 to 12,847.
- Low-depth SNV calibration adds 6 log-spaced depth bins from 8 to 24 with an adaptive floor based on median read depth, leaving indel and repeat-SNV calibration unchanged. This raised 19x thinned WGS chr16 SNV F1 by +1.677 pp and indel F1 by +6.838 pp (with a lower-depth normal), and reduced 5x COLO829BL false positives by 54% combined.

### Fixed
- Single-cell RNA CNV calling now computes biological-drift sampling error across the full query cell pool and keeps genes passing the 0.1 expression filter in either the reference or query pool. This fixes the v0.6.0 detection failure on GSE148673 ATC3 (F1 0.0000 to 0.9687) so all 8 tumors are detected, and raises mean mixed-cell F1 on a 6-tumor real scRNA cohort from 0.6591 to 0.9889 (zero-F1 collapses reduced from 2/6 to 0/6).

### Known limits
- Across 6 independent standard somatic datasets, SNV F1 was 0.7279 (+0.0004 vs. v0.6.0) and indel F1 was 0.5601 (+0.0081 vs. v0.6.0), neither distinguishable from zero at n = 6. Median wall time on those datasets was 1.0726x v0.6.0.
- Low-depth SNV false positives increased on 5.0x whole-chromosome COLO829BL (0 to 24 AvsB and 13 to 29 BvsA) and on 10x thinned COLO829BL (0/2 to 6/14). On symmetric 19x/19x WGS chr16, SNV F1 dropped from 0.8595 to 0.8540 (-0.55 pp, with indel F1 tied at 0.7077).
- On 3.09-Gb 50x WGS, SNV F1 decreased from 0.93714 to 0.93678 (-0.036 pp) and peak RSS increased from 30.73 to 31.95 GB, while wall time improved from 584.1 to 577.7 s. On SEQC2 AmpliSeq, indel F1 dropped from 0.8276 to 0.8000.
- On GSE148673 outside ATC3, 4 chromosome calls were lost and 8 gained, and F1 decreased on TNBC4 (0.9631 to 0.9627), ATC2 (0.9433 to 0.9399), and ATC1 (0.9818 to 0.9813). In GSE148673 scRNA dilution tests, flip counts increased on some runs (0 to 2, 0 to 1, and 0 to 2), while another run improved from 3 to 1.
- On the 6-tumor real scRNA cohort, 1/12 file-order normal splits still fails as in v0.6.0. Some reference labels in that cohort also derive partly from expression CNV and every negative cell is immune or stromal, so cell-type markers alone can separate groups.

## [0.6.0] - 2026-12-22

### Changed
- Removed the upper cap on read-end prior concentration while retaining the strand-prior cap for dilute mixtures, lifting 15-dataset open-benchmark mean SNV F1 from 0.81508 to 0.81661 with zero regressions. On 3.09-Gb 50x SEQC2 HCC1395 human WGS, false positives drop from 1,963 to 1,258 (-35.9%), raising SNV F1 from 0.92828 to 0.93714 and indel <= 50 bp F1 from 0.82196 to 0.82432.
- Accelerated clonal CCF estimation with SQUAREM-1 and continuous refinement for shared timing instead of a discrete grid. On 3.09-Gb WGS, runtime decreases from 798.32 s to 584.08 s (-26.8%) at 30.73 GB peak RSS, and `clonal_em_cap_hit` no longer triggers.
- Removed the unused read-level diagnostic EM and its obsolete `channel_summary.em_channel_weights` summary field.

### Known limits
- False calls increased on unmarked COLO829BL normal data (26 to 33, while duplicate-marked runs remain free of false calls) and on 5x thinned COLO829BL (68 to 69). False-positive rates also rose on a degraded null dataset from 1.472 to 1.612 SNV/Mb.
- On small overdispersed synthetic problems, SQUAREM-1 can take more EM steps while reaching equivalent BIC.
- In single-cell CNV evaluation on five additional human tumors from GSE148673 (unchanged from v0.5.2), 4 of 5 tumors were detected with no normal splits, but ATC3 (12.8% purity) was missed completely at F1 = 0.0000 (0/418 labelled cells).
- On 6 held-out somatic cohorts, SNV F1 moved from 0.7267 to 0.7275 and indel F1 from 0.5505 to 0.5519, with 95% confidence intervals versus the best incumbent spanning zero. Under the earlier v0.5.0 standard-error estimate, the cumulative SNV generalization gap still exceeds 2 SE.

## [0.5.2] - 2026-12-21

### Fixed
- Restored a 0.022 lower floor on the diploid across-chromosome prior scale in single-cell copy-number (scCNV) calling to reduce false CNA calls at high depth under inter-chromosomal expression drift. On the 40-cell 5-config high-depth matrix with 0.05-0.08 log2 drift, false CNA calls drop from 106/200 (53.0%) to 2/200 (1.0%).
- On 4-chromosome high-depth inputs at drift sd 0.05, false CNA calls drop from 109/200 (54.5%) to 12/200 (6.0%). Collapsed tumors remain 0/30 across heavily altered low-depth and drifted tumor preservation benchmarks.
- Low-depth 10x scRNA scCNV results (SE >= 0.022), somatic variant calling, and ploidy estimation are unchanged from v0.5.1.

### Known limits
- Raising the drift floor reduces high-depth scCNV recall on subtle 0.2-log2 CNA events when inter-chromosomal drift is present, while recall without drift stays 100%.
- False CNA calls remain elevated on high-depth inputs under stronger inter-chromosomal drift: 15/100 at drift sd 0.10 on 100-cell 22-chromosome inputs, and 35.0% (200 seeds) and 29.0% (1,000 seeds) at drift sd 0.08 on 4-chromosome inputs.

## [0.5.1] - 2026-12-21

### Added
- Relocated CRAM decoding now binds the reference FASTA and discovers companion `.crai` and `.csi` index files.
- Added diagnostic output fields `diagnostics.low_informative_het_snps` and `diagnostics.possible_sample_swap_or_contamination`, with no effect on variant calls. They warn on low informative heterozygous SNP density (< 50 across >= 1 Mb) and multi-chromosome excess homozygosity consistent with sample swaps or contamination, while staying silent on single-chromosome LOH.

### Changed
- Whole-chromosome BED inputs now run intra-chromosome adaptive joint LRR and BAF PELT segmentation. On 3.09-Gb 50x SEQC2 WGS (HCC1395), estimated ploidy improves from 4.609 to 3.10290 (vs. 3.15 ASCAT), with genome-wide SEQC2_HC SNV F1 of 0.92828 and indel <=50 bp F1 of 0.82196.
- Ploidy estimation now uses exact total copy-number state collapse and segmented chunking, giving a 1.60-1.76x end-to-end ploidy speedup with negligible numerical difference. On 3.09-Gb 50x SEQC2 WGS, wall time drops from 1,128 s to 798.3 s (peak RSS 31.85 GB).
- Replaced fixed single-cell CNV priors with data-scaled unit-SE and uniform Beta(1,1) priors, and replaced discrete grid search in tumor parameter estimation with continuous 1D profile-MLE. Normalized 3-class priors per ploidy and made mismatch binning more conservative for concordant overlapping read pairs.
- Across the 15 evaluation datasets, mean SNV F1 reaches 0.8151 (+5.67 pp) and mean indel F1 reaches 0.6116 (+10.69 pp).

### Fixed
- Prevented integer overflow in base-quality error counters using saturating accumulators and wider global sums, and fixed a stale capacity reset when clearing or freeing internal paged buffers.

## [0.5.0] - 2026-12-20

### Added
- Bounded-memory whole-genome streaming enables end-to-end 50x human WGS calling, completing the SEQC2 primary-assembly WGS pair on 32 threads in 466.9 s at 31.566 GB peak RSS (SNV F1 0.92828, indel <=50 bp F1 0.82196). Peak RSS drops from 20.22 to 3.88 GB on COLO829 chr20 at 16 threads and stays at 0.74–1.20 GB on SureSelectV6 exome BEDs with bit-identical output.
- Added tumor-only population-AF modeling, cross-chemistry tumor dispersion modeling, and a diagnostic warning when input BAMs lack the 0x400 duplicate-marking flag.

### Changed
- Updated somatic calling with amplicon and indel realignment, hierarchical strand modeling, and unclamped MAP dispersion. Across 6 unseen standard somatic datasets (vs. v0.4.0), mean SNV F1 rises from 0.7228 to 0.7267 and mean indel F1 from 0.5419 to 0.5505, while SEQC2 AmpliSeq reaches 0.9515 SNV F1 and 0.8276 indel F1.
- Rebuilt single-cell CNV calling, recovering calls on real tumor scRNA cohorts including GSE148673 with 0 normal-split false CNAs. The chromosome call posterior cutoff changed from 0.95 to 0.50 under the rebuilt posteriors.
- Updated nested-null ploidy and low-purity inference, detecting 15/16 tumor panels (up from 13/16, rescuing 10% 30x and 5% 50x panels) and lowering COLO829 22-autosome ploidy without a BED from 6.287 to 3.2365. False-positive SNVs drop to 0 across all 12 BED-restricted exome nulls, and `n_candidates_evaluated` now reports the full pre-filter candidate count.

### Known limits
- Passing 24 whole-chromosome intervals in a BED file disables intra-chromosome adaptive PELT segmentation, producing an inflated ploidy of 4.609 on the 3.09-Gb SEQC2 WGS run (vs. 2.887 on the 62-block panel). Matched-block ASCAT ploidy MAE across 11 existing detected panels worsens from 0.1067 to 0.1354 compared to v0.4.1.
- Paired 16-vCPU wall times increase by +8% to +23% on 10 Mb runs, and wall times on the 6 unseen somatic datasets are 0.62x–1.44x vs. v0.4.0. Indel F1 gains on those 6 datasets are precision-driven with no more true positives than the best incumbent on all 6, indel F1 drops on four benchmark slices, and two BED-restricted FFPE-vs-fresh exome nulls add 1 false indel.
- A disjoint 9.99% low-purity mixture and an out-of-modality stress input remain unsolved, and elevated tumor-vs-normal overdispersion causes large call drops on 5% and 10% low-purity samples. Unmarked-duplicate BAMs (such as unmarked COLO829BL) still produce false-positive SNVs, whereas duplicate-marked nulls produce 0.

## [0.4.1] - 2026-12-20

### Added
- Added `kappa_sub_at_cap`, `kappa_sub_at_floor`, `pi_som_at_cap`, `pi_som_at_floor`, `pi_som_indel_at_cap`, and `bound_hit` to the `diagnostics` object in `summary.json` to report when calibration or somatic-rate parameters hit their bounds.

### Changed
- Removed the fixed 3.0e-7 lower floor on somatic SNV and indel rate priors, replacing it with the natural Jeffreys posterior mean (keeping only a 1.0e-12 numerical guard).

### Fixed
- Fixed runaway somatic-rate priors on exome and panel data by calibrating across 16 equal-basepair buckets spanning all input regions, using an empirical tumor-depth histogram, and matching depth thresholds (>= 5) in the empirical Bayes update. Empty BAM chunks are now skipped during calibration while CRAM chunks are always checked, and empirical Bayes updates now run on zero-candidate callable regions.
- These fixes reduce false SNVs on SEQC2 whole-BAM fresh-vs-24h-FFPE (9,041 to 6 on `GRCh38.d1.vd1.fa`; 8,245 to 5 on `GRCh38.fa`), the 69.87 Mb pooled callable FFPE union (1,428 to 0), and whole-BAM WES N2-vs-N1 (477 to 0). Unrestricted duplex ctDNA recall increases from 32 to 48/48.
- Fixed stale "0.4.0" version stamps in `summary.json` (`version`) and VCF `##source=SOLVUSv...` headers so they reflect the installed package version.

### Known limits
- Full-region 16-bucket calibration increases wall time by +6.6% to +11.7% on chr20 10 Mb, +13.8% on full chr20, +35.8% on full chr22, and +76.7% on 2000x duplex ctDNA (0.83 to 1.47 s on 4 threads). Across 14 multi-interval exome nulls, wall time increases by +20% to +134% (49.8 to 116.7 s on the 69.87 Mb fresh-vs-FFPE union and 80.6 to 146.1 s on SureSelectV6 HC).
- On GIAB benchmarks, scores drop at 20% for indels (0.42685 to 0.39367), at 10% for SNVs (0.46967 to 0.46134) and indels (0.13934 to 0.12784), and at 5% for SNVs (0.14930 to 0.12710) and indels (0.03888 to 0.03037). False positives decrease on these runs (SNV false positives 63 to 44 at 20%; false positives 20 to 10 at 5%).
- On small 10 Mb windows, updated calibration and depth estimates can shift the discrete VAF model average and lower SNV accuracy. On two fresh-vs-FFPE region sets, structural variant calls increase from 0 to 1 and 1 to 2 while SNV calls drop from 74 to 2.

## [0.4.0] - 2026-12-20

### Added
- When `--phased-vcf` is not supplied, adjacent germline heterozygous SNPs linked by >= 2 concordant normal fragments (zero discordance) are grouped into micro-haplotypes from the normal BAM. Each tumor fragment casts at most one vote per block, and internally conflicting fragments are discarded.
- A symmetric global LRR baseline offset, returned as `delta_lrr`, makes purity and ploidy calls invariant to global depth-ratio shifts.
- A tiled streaming engine keeps output identical across thread counts. It cuts wall time 1.4x to 4.6x vs. v0.3.1 (37.8x to 114.0x faster than Mutect2 on 19 matched 4-thread SEQC2 slices) and cuts peak RSS 8 to 609 MB on 7 of 8 measured benchmarks.

### Changed
- Purity, ploidy, and copy-number modeling now uses standardized GC-ridge LRR correction, a shared outlier-robust hierarchical null model, uncapped candidate modes with equal-weight copy-number and SNV model averaging, and deterministic ordering. Results are now invariant to input segment and variant order.
- Matched-block ASCAT ploidy error drops from 0.285 to 0.107 across 11 existing detected panels, and 1 of 2 held-out 10% panels (the 50x panel) is now detected without `--phased-vcf`. All 50/50 bidirectional real normal runs remain at 0.000/2.000 purity/ploidy, SNV and indel calls are identical to v0.3.1 on 21/21 datasets, and the VCF header updates to `##source=SOLVUSv0.4.0`.

### Known limits
- Unphased detection on held-out 10% panels without `--phased-vcf` remains borderline or missed. The 50x held-out 10% panel passes with a narrow margin (gain 10.08 vs. threshold 9.97), while the 30x held-out 10% panel remains missed (gain 5.36 vs. threshold 9.97).
- Several individual panels shift farther from matched-block ASCAT ploidy, and against the 62-block mean of 3.007, 6 panels grow in ploidy error by 0.019 to 0.130. Individual panels also drop 1 exact block out of 62 while within-1-copy accuracy and LOH F1 rise.
- Peak RSS rises from 214.0 to 232.8 MB on the remaining benchmark of the 8 measured benchmarks.

## [0.3.1] - 2026-12-20

### Added
- Standalone script `benchmarks/check_bidirectional_nulls.py` to record `purity`, `ploidy`, `is_wgd`, and `dll_null` for sample pairs in both input orders.

### Changed
- Updated the VCF source header to `##source=SOLVUSv0.3.1`.

### Fixed
- Fixed false tumor and whole-genome duplication (WGD) calls caused by symmetric diploid BAF jitter in the diploid null likelihood ratio test. The segment-level BAF random-effect SD is now optimized symmetrically under both the diploid null and alternative hypotheses in both the C++ and pure-Python paths.
- All 17 real normal-vs-normal and FFPE-normal pairs tested in both orientations now return `purity` 0.000, `ploidy` 2.000, and `is_wgd` False, eliminating all 5 false calls from v0.3.0.
- On synthetic diploid BAF-jitter nulls, false positives drop from 72/160 (61 WGD) in v0.3.0 to 0/160 (0 WGD).

### Known limits
- Removing the diploid null asymmetry reduces sensitivity on low-purity unphased samples. On the 50x unphased 10% 22-autosome panel, SOLVUS now abstains (`f_DNA` drops from 0.0796 to 0.0000 and `ploidy` from 2.963 to 2.000), while the other 16/17 22-autosome panels and all SNV, indel, ctDNA, SV, and scCNV outputs are unchanged.

## [0.3.0] - 2026-12-20

### Added
- Structural deletion calling for 251 to 2,000 bp events using supplementary split reads and discordant read pairs, with dual-breakpoint normal checks and normalized VCF `REF` and `ALT` alleles.
- New indel, repeat-context, and insert-size diagnostics (`pi_art_shared_indel`, `rep_snv_kappa`, `kappa_ins`, `kappa_del`, `eps_ins`, `eps_del`, `eps_ins_long`, `eps_del_long`, `isize_median`, `isize_sigma`) in `summary.json` under `channel_summary`, along with CNV warnings in `diagnostics.warnings`.

### Changed
- Replaced pooled SNV calibration and fixed VAF priors with chunk-based normal-only calibration and Bayesian model averaging, and raised the normal SNV base-quality floor from Q8 to 10 with continuous suboptimal-alignment mapping quality penalties. Extended shared-overdispersion, length-stratified error, repeat-context dispersion, and shared-artifact modeling to indels.
- Replaced heuristic purity, ploidy, and copy-number scoring with a marginalized hierarchical model for copy number, whole-genome doubling, and left-truncated clonal CCF estimation.

### Fixed
- Fixed indel shared-artifact scoring so an unrelated nearby germline indel no longer suppresses artifact classification, and retained low-normal-VAF germline and shared-artifact indels before tumor-in-normal estimation. Fixed split-read handling for microhomology, large insertions, and normal MAPQ.
- Fixed BAF concentration under-sampling on few-segment single-chromosome inputs that could cause a false fallback to zero. Raised the clonal CCF EM iteration limit so strongly left-truncated mixtures converge.
- Added memory-safety guards for missing BAM sequences and base qualities (emitting a `tumor_no_qual` warning and deterministic UMI collapse), array bounds validation, OpenMP thread clamping, and safer stale `.tbi` removal. Fixed C++20 and GCC 15 / glibc 2.40 compilation errors.

### Known limits
- The highest SNV repeat-context dispersion bin remains fixed rather than fitted from data, because fitting it increased SNV false positives. CNV calling is skipped with a warning when fewer than 3 mappable segments are available.

## [0.2.0] - 2026-12-19

### Added
- Extended indel detection and local realignment from 80 bp to 250 bp, and added symmetric split-read soft-clip resolution for deletions and insertions of 15..250 bp.
- Added adaptive 2-channel PELT CNV segmentation over GC-corrected 100 kb depth ratios and folded BAF when `regions_bed` is omitted, replacing fixed 1 Mb tiling.
- Added joint multi-class Empirical-Bayes EM estimation of somatic and artifact class priors along with an ascertainment-corrected Beta VAF prior.

### Changed
- Replaced fixed overdispersion constants with a 2-component Beta-Binomial estimator fitted strictly on the matched normal BAM. This makes overdispersion calibration invariant to tumor purity and LOH.
- Updated the SNV error model using recalibrated read-end and base-quality error multipliers from overlap-deduplicated interior bases. High-quality SNV bins now share site-error overdispersion, and the shared-artifact model uses an exact Binomial.
- Matched-normal germline evidence now uses raw MAPQ so paralogous germline heterozygotes are not missed. Structurally discordant non-proper-pair tumor reads are downweighted into the low-MAPQ channel.
- Updated CNV and ploidy inference with profile-likelihood BAF overdispersion estimation, truncated clonal CCF normalization, and Student-t LRR weighting. Ploidy fitting now excludes segments without usable BAF, and the diploid null test uses an Extended BIC penalty.

### Fixed
- Fixed purity and ploidy coordinate ascent stopping prematurely before both parameters converged, and moved SNP and SNV finiteness checks ahead of the empty-segment early return. Raised the clonal and Empirical-Bayes EM iteration caps so runs converge without hitting the iteration limit.

## [0.1.0] - 2026-12-19

### Added
- Initial release of SOLVUS (`solvus`), an Apache-2.0 C++20/Python engine with zero tuning knobs.
