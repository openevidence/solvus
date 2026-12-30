# SOLVUS

SOLVUS is an open-source somatic variant caller that detects substitutions, insertions, deletions, structural variants up to 2,500 bp (tested to 2,000 bp), allele-specific copy number, tumor purity, ploidy, whole-genome doubling, and clonal structure from aligned sequencing reads with zero tuning knobs.

It learns each sample's sequencing errors, base-quality scale, alignment artifacts, mapping biases, copy-number landscape, and repeat slippage directly from the data itself, running identically across short-read whole genomes, exomes, amplicon panels, FFPE specimens, low-VAF circulating tumor DNA, PacBio HiFi, Oxford Nanopore, and single-cell RNA-seq.

![SOLVUS v0.15.0 against v0.14.0: false calls, planted indels, 25 paired runs and checks](figures/fig9_v015_benchmarks.png)

*Figure 9. SOLVUS 0.15.0 against 0.14.0. (A) False calls without a tumour, on simulated FFPE damage, thin normals and long reads, and on 21 runs of two real normals. (B) Planted indels of 51 to 2,000 bp and SNVs found in simulated long reads, and SNVs found when base qualities differ. (C) Indel F1, speed and peak memory on 25 paired runs. (D) Calls under different threads, file compression and strand; checks run on both versions; one .pbx file.*

## Why SOLVUS

- **One unified model across every assay:** Handles Illumina WGS, WES, amplicon panels, FFPE, low-VAF ctDNA, PacBio HiFi, and Oxford Nanopore without assay-specific presets or hand-tuned filters, including continuous library-intrinsic base-quality alignment when tumor and normal files carry different quality scales or missing qualities.
- **Unified short indels and 51–2,000 bp structural variants:** Combines CIGAR gaps, soft-clip consensus, and split-read alignments in one phased caller to resolve deletions, insertions, and tandem duplications up to 2,500 bp (tested to 2,000 bp), recovering 99.3% on high-purity HiFi and 98.9% on ONT planted benchmarks with zero normal false calls.
- **Strong control of false positives:** Produces zero false calls across all 21 real normal-vs-normal negative controls (including cross-preparation fresh versus FFPE exome and genome pairs, unmarked duplicates, and thinned coverage) and eliminates runaway indel false calls on simulated FFPE chimeric and slippage damage via a decoupled unimodal long-gap rate prior.
- **Sub-gigabyte peak memory and deterministic execution:** Streaming window and site projection keeps 22 of 25 open chromosome benchmarks under 1 GiB of RAM with identical calls across thread counts and file compression levels.
- **Joint somatic, copy-number, and single-cell inference:** Infers somatic SNVs, indels, structural variants, allele-specific copy number (with exact optimal segmentation and full-support Beta-Binomial likelihoods), purity, ploidy, whole-genome doubling, clonal fractions, and single-cell copy number directly from `.npz`, `.h5ad`, sparse matrices, or native zero-dependency `.pbx` files.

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
# Paired tumor/normal SNVs, indels, 51–2,500 bp structural variants, copy number, purity, and ploidy
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --out results/ --threads 8

# Optional phased germline VCF for haplotype-aware calling
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --phased-vcf phased.vcf.gz --out results/

# Array-level copy number, purity, ploidy, whole-genome doubling, and clonal fractions
solvus ploidy --input panel.npz --out ploidy.json

# Single-cell allele-specific copy-number inference (native .pbx or .npz)
solvus sccnv --input cells.pbx --ref-column cell_type --ref-values normal --out sccnv.json
```

```python
import solvus

res = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
print(res["purity"], res["ploidy"], res["is_wgd"], res["n_clones"])

sc = solvus.call_sc_cnv_pbx("cells.pbx", ref_column="cell_type", ref_values=["normal"])
```

## How it works

SOLVUS fits a sample-specific generative model of read support rather than applying fixed quality or allele-fraction cutoffs. For substitutions, a covariate error field models base quality (continuously aligned to each library's empirical upper-tail quality scale), mapping quality, strand, read position, sequence context, and tumor-in-normal contamination jointly with inherited haplotype phasing. For insertions, deletions, and structural variants up to 2,500 bp, a local place- and library-level spread model with a decoupled unimodal long-gap rate prior separates true somatic mutations from homopolymer slippage, FFPE chimeras, mapping noise, and spliced-transcript intron gaps. Copy number, purity, ploidy, and clonal fractions are inferred jointly from depth ratios and folded germline allele balance using exact optimal segmentation. Full mathematical derivations are documented in [METHOD.md](METHOD.md).

## Limitations

- Inline structural variants (deletions, insertions, and duplications) cover 51–2,500 bp (tested to 2,000 bp; larger events, inversions, and translocations are out of scope; events of 1,001–2,500 bp straddling a 200 kb tile edge fall outside the 1 kb tile overlap, not measured).
- Matched tumor-normal pairing provides the strongest separation from rare germline alleles; tumor-only accuracy on pure tumors remains lower without a population allele-frequency reference.
- On low-purity tumors below roughly 10% purity or very shallow coverage, detection power drops for both substitutions and subclonal copy-number alterations.
- Long homopolymer runs (12 bp and longer) on noisy reads remain the hardest source of residual indel false positives.

## History, citation, and license

- Full release history and detailed per-version benchmark tables live in [CHANGELOG.md](CHANGELOG.md) and [GitHub Releases](https://github.com/openevidence/solvus/releases).
- Machine-readable benchmark receipts are stored in [benchmarks/numbers.json](benchmarks/numbers.json).
- If you use SOLVUS in published work, please cite [CITATION.cff](CITATION.cff).
- Licensed under the Apache-2.0 License (see [LICENSE](LICENSE)).

## Citation

```bibtex
@software{tarashansky2026solvus,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {SOLVUS: Zero-Tuning Joint Somatic Variant, Allele-Specific Copy-Number, Purity/Ploidy, Clonal Structure, ctDNA, and Single-Cell CNV Caller},
  year    = {2026},
  url     = {https://github.com/openevidence/solvus},
  note    = {Corresponding author: OpenEvidence}
}
```
