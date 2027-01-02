# SOLVUS

Part of [Panbiota](https://github.com/openevidence/panbiota) — OpenEvidence's open-source computational biology stack.

**SOLVUS** calls somatic SNVs, indels and structural variants, tumour purity, ploidy and allele-specific copy number from the BAM or CRAM files of a tumour and its normal, and copy number of single cells from count matrices. It has zero tuning knobs.

## Why SOLVUS

- **One model for all kinds of data.** It takes a tumour with its normal, from Illumina genomes, exomes, amplicons, FFPE and ctDNA, PacBio HiFi or Oxford Nanopore. There are no presets, no trained checkpoints and no settings per platform. A tumour without its normal can be called too; this is experimental.
- **Rearrangements of any size.** Deletions, duplications and inversions, and junctions between chromosomes as VCF breakends, come from the same pass over the reads as SNVs and indels. Where a purity is found, each has a cancer cell fraction that takes purity and local copy number into account. Where none is found, `CCF` and `MULT` are missing (`.`).
- **Copy number from none to very many.** Homozygous deletions from about 30 kb, amplicons, near-haploid to pentaploid tumours, and as many subclones as the data support. Up to 10,000 copies and a mean ploidy from 0.95 to 6.5 are tried. Tests, all simulated, cover 32 and 60 copies and ploidies of 1.15 and 5.4.
- **Quiet on pairs of normals.** Three pairs of real normals, exome, HiFi and Nanopore, gave no false call. Harder pairs are under Limitations.
- **A whole genome in five minutes.** A tumour and its normal, PacBio HiFi at 41x and 42x, take 297 seconds on 180 threads, 6.6 minutes on 60 and 22 minutes on 16. On 16 threads that needs 4.6 GiB of memory, on 180 it needs 20.3.
- **Fits into pipelines.** Standard VCF 4.3, compressed and indexed without other tools. Broken-off inputs are refused with a clear error, and the number of threads changes no call.

![SOLVUS 0.18.0 against 0.17.0 and against Mutect2, Strelka2 and LoFreq: time and memory on a whole genome, purity and ploidy, accuracy on 11 public data sets, and false calls on pairs of normals](https://raw.githubusercontent.com/openevidence/solvus/main/figures/fig12_v018_benchmarks.png)

*SOLVUS 0.18.0 calls a tumour and its normal, PacBio HiFi at 41x and 42x, in 5 minutes on 180 threads instead of 34, with the same files as on 16 and 60 threads, but needs 20.3 GiB of memory instead of 7.3; of 15 wrong readings of purity or ploidy 8 are now right, 7 runs on single chromosomes or small regions still find no tumour, and 2 other cases got worse. On 11 public data sets, which were also used while it was developed, it has the best SNV F1 on 10 and the best indel F1 on 8 beside Mutect2, Strelka2 and LoFreq, and is behind on SEQC2 chromosome 16 and on the indels of COLO829 chromosome 20; hard pairs of normals still give false calls, 4,608 in a centromere.*

## Install

```bash
pip install solvus
```

The release workflow builds wheels for CPython 3.10 to 3.13 on Linux (x86-64 and ARM, glibc 2.28 or later) and macOS 15 or later (Apple silicon and Intel). They need nothing else and use several threads. Everywhere else `pip` builds from source, which needs a C++20 compiler and the `htslib` headers (`libhts-dev`), and on macOS also `brew install libomp`: without it the build has one thread, and says so when asked for more.

## Quick start

```bash
# Paired tumour / normal somatic SNV, indel, SV, purity, ploidy, and allele-specific CNV
solvus call --tumor tumor.bam --normal normal.bam --ref hg38.fa --out out_paired --threads 16

# Tumour-only calling (experimental) with known germline variants and a panel of normals
solvus call --tumor tumor.bam --ref hg38.fa --germline-vcf gnomad.vcf.gz --pon-vcf pon.vcf.gz --out out_to --threads 16

# Whole-exome sequencing with gzipped capture targets
solvus call --tumor wes_t.bam --normal wes_n.bam --ref hg38.fa --regions-bed exons.bed.gz --out out_wes --threads 16

# Single-cell copy number from a .pbx matrix
solvus sccnv --input cells.pbx --out cells.json --threads 16
```

## Reproduce

[benchmarks/reproduce_public.py](https://github.com/openevidence/solvus/blob/main/benchmarks/reproduce_public.py) checks an installed SOLVUS on synthetic data: variants found and artifacts refused, valid VCF, same output from BAM and CRAM and with any number of threads, and no calls on normals. [benchmarks/reproduce.py](https://github.com/openevidence/solvus/blob/main/benchmarks/reproduce.py) adds exome and copy-number checks (`--quick`: 20 seconds on 16 cores, 2 to 3 minutes on small machines), or scores SOLVUS on public NIST HG008 HiFi reads (`--all`: needs `samtools`, and downloads 0.9 GB plus the region). All need `pysam`.

```bash
python3 benchmarks/reproduce_public.py
python3 benchmarks/reproduce.py --quick
python3 benchmarks/reproduce.py --all --data-dir ./data --region chr20:1-15000000
```

## Limitations

- **Other callers are better in places.** On chromosome 16 of the SEQC2 cell line SOLVUS has an SNV F1 of 0.86 and an indel F1 of 0.60; Strelka2 has 0.93 and 0.82, Mutect2 0.92 and 0.68, and LoFreq, run for SNVs only, 0.94. Of the 191 SNVs it misses there, 156 lie next to the centromere (34 to 38 Mb), where the normal cell line has lost one copy. On COLO829 chromosome 20 Strelka2 finds indels better (F1 0.31 against 0.21), and at a quarter of the tumour reads so do Strelka2 (0.47) and Mutect2 (0.42 against 0.33). The public data sets of this comparison were also used while SOLVUS was developed, so its lead on new data may be smaller.
- **Indels from Nanopore reads** are mostly missed: F1 lies between 0.08 and 0.22 on whole chromosomes. There the indel model has not settled when it stops, so that rounding alone can change which ones are called; the same version on the same input gives the same calls.
- **Which indels count in HG008.** The scores here use the 123 indels on chromosome 20 that only the tumour has. The draft benchmark file lists 214 there, with those that the normal has as well. Scored against all 214, the same calls have an F1 of 0.67 (Illumina) and 0.65 (HiFi), not 0.90 and 0.88.
- **A tumour without its normal is experimental, and much harder.** With a list of known germline variants, SNV F1 lies between 0.04 and 0.71 on ten data sets from three tumours, and without one below 0.15 on eight of them. Nearly all indels called this way are false. A normal alone still gives up to several thousand calls.
- **These lists were better than yours may be.** Each was made from the patient's own normal, and true somatic sites were taken out of it. gnomAD was not tried. Where such a normal has itself lost a chromosome arm, the list lacks alleles there: SEQC2 chromosome 16 gave 21,869 SNVs, of which only 1,409 lie in the regions that are scored.
- **Purity and ploidy need several chromosomes.** On one chromosome or less a genome and its double can fit alike, and then ploidy may be off by a factor of two: 3 Mb of HG008 chromosome 12 read 2.6 or 5.3, depending on whether the region is named. Two large subclones at once can mislead it too. Even with the normal, no tumour is found (purity 0) on COLO829 chromosome 20 or 22 alone, on the SEQC2 amplicons, or on 15 Mb of HG008 from Nanopore reads. Without a normal they are often wrong or not found at all: HG008 chromosome 20 reads a ploidy of 5.6 from Illumina, where it is 2.0 with the normal, and COLO829 gives purity 0 in most such runs.
- **Two different platforms for tumour and normal** leave false calls where short reads cannot show an inherited allele. Eleven pairs of normals from public archives gave false calls in earlier versions, most of them mixed in this way. All eleven were run with 0.18.0: nine give 0 to 11, short against HiFi reads over the HLA region give 69, and short against HiFi reads in the centromere give 4,608.
- **Give an exome its target list.** Without `--regions-bed` the whole genome is searched, at read depths near zero. One such run took 5 minutes instead of 1.5.
- **Breakpoints in repeats** may be missed, above all with short reads. New insertions longer than the reads are not assembled.
- **Centromeres need room.** 18 million reads on 2 Mb of a centromere took 12 to 15 minutes and 3.1 GiB, and this pair of normals gave no call. The same pair on 250 kb of it alone gave 31 false SNVs. Call such places as part of a larger region.

[METHOD.md](https://github.com/openevidence/solvus/blob/main/METHOD.md) explains the model and lists its fixed constants. [CHANGELOG.md](https://github.com/openevidence/solvus/blob/main/CHANGELOG.md) has the history.

## Citation

```bibtex
@software{tarashansky2026solvus,
  author  = {Tarashansky, Alexander and {OpenEvidence}},
  title   = {SOLVUS: Unified Bayesian Somatic Variant Calling, Copy Number, and Single-Cell CNA Inference},
  version = {0.18.0},
  year    = {2027},
  url     = {https://github.com/openevidence/solvus},
  note    = {Corresponding author: OpenEvidence}
}
```

## License

Apache-2.0. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence. The wheels contain other libraries; see [THIRD_PARTY_NOTICES.md](https://github.com/openevidence/solvus/blob/main/THIRD_PARTY_NOTICES.md).
