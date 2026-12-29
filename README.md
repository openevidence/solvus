# SOLVUS

SOLVUS is an open-source somatic variant caller that detects substitutions, insertions, deletions, structural deletions, allele-specific copy number, tumor purity, ploidy, whole-genome doubling, and clonal structure from aligned sequencing reads with zero tuning knobs.

It learns each sample's sequencing errors, alignment artifacts, mapping biases, copy-number landscape, and repeat slippage directly from the data itself, running identically across short-read whole genomes, exomes, amplicon panels, FFPE specimens, low-VAF circulating tumor DNA, PacBio HiFi, Oxford Nanopore, and single-cell RNA-seq.

![SOLVUS benchmarks: peak memory, variant accuracy, normal-vs-normal controls, and determinism](figures/fig8_v014_benchmarks.png)

*Figure 1. Paired benchmark overview for SOLVUS v0.14.0 across short-read and long-read cancer genomes, exomes, amplicons, FFPE, ctDNA mixtures, and normal-vs-normal negative controls.*

## Why SOLVUS

- **One unified model across every assay:** Handles Illumina WGS, WES, amplicon panels, FFPE, low-VAF ctDNA, PacBio HiFi, and Oxford Nanopore without assay-specific presets or hand-tuned filters.
- **Sub-gigabyte peak memory:** Streaming window and site projection keeps 22 of 25 open chromosome benchmarks under 1 GiB of RAM while preserving deterministic results across thread counts and file compression levels.
- **Strong control of false positives:** Produces zero false calls across all 21 real normal-vs-normal negative controls (including cross-preparation fresh versus FFPE exome and genome pairs, unmarked duplicates, and thinned coverage).
- **Joint somatic, copy-number, and single-cell inference:** Infers somatic SNVs, insertions and deletions up to 900 bp (plus unsplit intra-read deletions up to 2,000 bp), allele-specific copy number, purity, ploidy, whole-genome doubling, clonal fractions, and single-cell allele-specific copy number in one package.

## Installation

```bash
pip install solvus
```

Building from source requires `htslib` (`libhts-dev` on Debian/Ubuntu, `brew install htslib` on macOS, or `conda install -c bioconda htslib`). If system `libhts-dev` is unavailable, you can link against `pysam`'s bundled `htslib`:

```bash
pip install pysam numpy scipy setuptools pybind11 && pip install --no-build-isolation solvus
```

## Quick start

```bash
# Paired tumor/normal SNVs, indels, structural deletions, copy number, purity, and ploidy
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --out results/ --threads 8

# Optional phased germline VCF for haplotype-aware calling
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --phased-vcf phased.vcf.gz --out results/

# Array-level copy number, purity, ploidy, whole-genome doubling, and clonal fractions
solvus ploidy --input panel.npz --out ploidy.json

# Single-cell allele-specific copy-number inference
solvus sccnv --input scrna.npz --out sccnv.json
```

```python
import solvus

res = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
print(res["purity"], res["ploidy"], res["is_wgd"], res["n_clones"])
```

## How it works

SOLVUS fits a sample-specific generative model of read support rather than applying fixed quality or allele-fraction cutoffs. For substitutions, a covariate error field models base quality, mapping quality, strand, read position, sequence context, and tumor-in-normal contamination jointly with inherited haplotype phasing. For insertions and deletions, a local place- and library-level spread model separates true somatic mutations from locus-specific homopolymer slippage, mapping noise, and spliced-transcript intron gaps. Copy number, purity, ploidy, and clonal fractions are inferred jointly from depth ratios and folded germline allele balance using exact optimal segmentation. Full mathematical derivations are documented in [METHOD.md](METHOD.md).

## Limitations

- Events larger than 2,000 bp and complex structural rearrangements (inversions, translocations, and split-read duplications above 900 bp) are outside the current gap caller's scope.
- Matched tumor-normal pairing provides the strongest separation from rare germline alleles; tumor-only accuracy on pure tumors remains lower without a population allele-frequency reference.
- On low-purity tumors below roughly 10% purity or very shallow coverage, detection power drops for both substitutions and subclonal copy-number alterations.
- Long homopolymer runs (12 bp and longer) on noisy reads remain the hardest source of residual indel false positives.

## History, citation, and license

- Full release history and detailed per-version benchmark tables live in [CHANGELOG.md](CHANGELOG.md) and [GitHub Releases](https://github.com/openevidence/solvus/releases).
- Machine-readable benchmark receipts are stored in [benchmarks/numbers.json](benchmarks/numbers.json).
- If you use SOLVUS in published work, please cite [CITATION.cff](CITATION.cff).
- Licensed under the Apache-2.0 License (see [LICENSE](LICENSE)).
