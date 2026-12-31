# SOLVUS

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

**SOLVUS** calls somatic SNVs, indels, structural insertions/deletions/duplications up to 2,000 bp, tumour purity, ploidy, allele-specific copy number, and single-cell copy number directly from BAM or `.pbx` inputs with no dataset-specific tuning.

![SOLVUS 0.16.0 against 0.15.0: tumour-only calling, clinical workflow tests, 25 paired runs and controls](figures/fig10_v016_benchmarks.png)

*Figure 1. SOLVUS 0.16.0 against 0.15.0: tumour-only calling on 11 tumour runs and 9 normals, clinical workflow tests on simulated reads, 25 paired runs, and controls with no tumour. The germline list is made from each patient's own normal and stands in for a population database.*

## Why SOLVUS

- **One unified model across technologies:** Runs on paired tumour/normal or tumour-only Illumina WGS, WES, AmpliSeq, FFPE, ctDNA, PacBio HiFi, and Oxford Nanopore BAMs without platform presets or training checkpoints.
- **Unified C++20 tumour-only engine:** Models germline heterozygous/homozygous alleles, paralogous sequence variants, and Mendelian LOH conservation directly from a single BAM with continuous germline-panel weighting, plus bounded-RAM tabix `--germline-vcf` and `--pon-vcf` filtering that protects rare somatic hotspots (such as variants at AF 1e-6).
- **Clinical VCF and workflow ready:** Emits standard 10-column (tumour-only) or 11-column (paired) VCF v4.3 with `@RG SM:` sample headers and `FORMAT` (`GT:AD:AF:DP`), compressed and indexed natively through linked `libhts` BGZF (`.tbi`, automatic `.csi` fallback above 512 Mb) without external CLI tools, plus automatic capture-target `.bed`/`.bed.gz` super-binning for WES copy-number segmentation.
- **Single-pass paired speed and memory:** Non-barcoded paired runs complete in a single read pass (1.07x faster across all 25 paired runs, 1.09x across the 20 core runs, 22 of 25 under 1 GiB RAM) with the 16-part calibration cap removed (benchmarked at up to 16 threads; identical across 16t vs 7t on HiFi and 1t vs 4t on synthetic reads).
- **Strict paired negative controls:** Zero false somatic calls across all 21 real paired normal-vs-normal controls (fresh, FFPE, WES, HiFi, ONT) and diploid single-cell CNV nulls, plus native zero-dependency `.pbx` single-cell CNV input.

## Install

```bash
pip install solvus
```

Building from source requires a C++20 compiler, `libhts` development headers (`libhts-dev` / `htslib`), and Python 3.10+.

## Quick start

```bash
# Paired tumour / normal somatic SNV, indel, SV, purity, ploidy, and allele-specific CNV
solvus call --tumor tumor.bam --normal normal.bam --ref hg38.fa --out out_paired --threads 16

# Tumour-only calling with indexed germline VCF and panel of normals
solvus call --tumor tumor.bam --ref hg38.fa --germline-vcf gnomad.vcf.gz --pon-vcf pon.vcf.gz --out out_to --threads 16

# Whole-exome sequencing with gzipped capture targets
solvus call --tumor wes_t.bam --normal wes_n.bam --ref hg38.fa --regions-bed exons.bed.gz --out out_wes --threads 16

# Single-cell copy number directly from a .pbx matrix
solvus sccnv --input cells.pbx --out out_sccnv --threads 16
```

## Reproduce

Verify core paired, tumour-only, clinical VCF/BGZF/WES, and negative-control checks locally in under 60 seconds with zero downloads (requires optional `pysam`), or download public NIST GIAB HG008 PacBio HiFi data from NCBI FTP and score SOLVUS paired and tumour-only calls:

```bash
python3 benchmarks/reproduce.py --quick --out reproduce_quick.json
python3 benchmarks/reproduce.py --all --data-dir ./data --region chr20:1-15000000
```

## Limitations

- **Tumour-only tradeoffs:** Without a matched normal, tumour-only calling remains substantially less accurate than paired calling. Unmixed COLO829 BAM-only SNV F1 is 0.04 on chr20 and 0.02 on chr22; three of six runs with a germline list remain at SNV F1 0.03 to 0.04 (HG008 Illumina, HG008 HiFi, COLO829 HiFi); true indels drop to 2 of 471 across 11 tumours; 16 of 20 tumour-only runs are slower than v0.15.0 (14 by 24% or more, up to 7.1x); 6 of 11 tumour-only runs (all COLO829) return purity 0 and ploidy 2; and normal-only controls without a germline VCF emit 135 to 143 false calls on two previously clean normals and 971 to 2,620 false calls across four other normals (HG008 and COLO829BL). The six `--germline-vcf` evaluations in Figure 1 use a donor-normal SNP list (98.5% of normal SNPs, true somatic sites removed) standing in for gnomAD; gnomAD itself was not run.
- Structural indel calling spans 51 to 2,000 bp (longer rearrangements, inversions, and translocations are not yet modeled, and 1,001 to 2,500 bp events crossing a 200 kb window edge are not yet measured).
- See [METHOD.md](METHOD.md) for the mathematical formulation, [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md) for the complete constant audit, and [CHANGELOG.md](CHANGELOG.md) for full release history.

## Citation

```bibtex
@software{tarashansky2026solvus,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {SOLVUS: Unified Bayesian Somatic Variant Calling, Copy Number, and Single-Cell CNA Inference},
  version = {0.16.0},
  year    = {2026},
  url     = {https://github.com/openevidence/solvus},
  note    = {Corresponding author: OpenEvidence}
}
```

## License

Apache-2.0. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
