# SOLVUS v0.9.0 Release Claim & Evidence Ledger

- **Package version:** `0.9.0` (base `v0.8.1` `7ee336486d38ab9f7a968c41c2aab0f3d443e5dc`)
- **Canonical `source_sha256`:** `86e38d8f94afaebc30f4455de84418759cdf08d1a70536c5daad85e2caecc17b`
- **Same-container paired benchmark platform:** 16-thread Google Spot `c3d-highcpu-16` (`cap_memory=True`, `v0.8.1` and `v0.9.0` executed back-to-back inside the exact same container per dataset)
- **Full unpacked-sdist test suite:** `22/22` files, `205/205` tests `100%` PASS (`python3 -W error -m build`, `twine check --strict`, UBSan C++ guards included)

## Verified Claims

1. **Short-read somatic SNV accuracy (`+3.71 pp` mean across 11 open benchmarks):**
   Mean open short-read SNV F1 rises from 0.818347 (`v0.8.1`) to 0.855428 (`v0.9.0`), improving on 10 of 11 datasets (+9.706 pp ahead of the best incumbent). Key gains: GIAB ctDNA 1% (0.3005 -> 0.5050), 2% (0.6731 -> 0.8256), 5% (0.9540 -> 0.9834), 10% (0.9851 -> 0.9955), SEQC2 AmpliSeq (0.9534 -> 0.9788), COLO829 25% purity chr20 (0.8878 -> 0.9051), COLO829 chr20 (0.9116 -> 0.9128), COLO829 chr22 (0.7984 -> 0.8225), SEQC2 WES FD1 (0.8852 -> 0.9015), and SEQC2 FFPE 24h (0.7108 -> 0.7262).
2. **HG008 draft v0.4 assembly-truth short- and long-read gains:**
   - Illumina chr20: SNV 0.9739 -> 0.9836 (+0.97 pp), Indel 0.5810 -> 0.9262 (+34.52 pp).
   - PacBio HiFi chr19: SNV 0.9123 -> 0.9772 (+6.49 pp), Indel 0.0672 -> 0.5604 (+49.32 pp).
   - PacBio HiFi chr20 15 Mb: SNV 0.8842 -> 0.9647 (+8.05 pp), Indel 0.3529 -> 0.7917 (+43.87 pp).
   - ONT chr20 15 Mb: SNV 0.9070 -> 0.9157 (+0.87 pp), Indel 0.1333 -> 0.2791 (+14.57 pp).
3. **Zero false small-variant calls across all 14 bidirectional normal-vs-normal null pairs (`50 -> 0`):**
   Every one of the 12 short-read/WES/FFPE/5x/unmarked/depth-asymmetry null pairs plus 2 HG008 HiFi normal-vs-normal pairs emits 0 SNVs and 0 indels (down from 48 SNVs and 2 indels in `v0.8.1`; 1 unchanged large deletion on `wholebam_fresh_vs_ffpe`). Isolated 1-variant and 3-variant 1 Mb low-TMB spikes recall 1/1 and 3/3 with 0 FPs; planted repeat-error stutter guard recalls 50/50 with 0 FPs.
4. **Memory reduction (`1.1x to 5.1x` lower across all 16 paired runs) & net `-4.0%` 12-BAM wall time:**
   Peak somatic BAM RSS drops 2.39x from 4456.74 to 1866.06 MiB (AmpliSeq 4,457 -> 880 MiB, 5.1x; FFPE 2,884 -> 866 MiB, 3.3x; SEQC2 chr16 3,895 -> 1,651 MiB, 2.4x; COLO829 chr20 3,658 -> 1,866 MiB, 2.0x). Total 12-BAM open wall time falls from 1181.52 to 1134.45 s (-4.0%), with 7 of 16 runs 1.1x to 3.7x faster and 9 runs 1.01x to 4.3x slower.
5. **CNV, ploidy, scCNV, and invariance parity:**
   COLO829 multi-chromosome CNV (`purity=0.99491`, `ploidy=3.23269`, `is_wgd=True`) and `gse148673` scCNV (`0.9813 / 0.9982 / 0.9969`, `0/0` normal-split false CNAs) are bit-identical. BED shuffle (`0/303`), BAM read-order shuffle (`0/53`), 5-repeat determinism (`0/303` flips), and 3-size null scaling (`0/0/0`) are clean; 2 Mb reverse-complement SNV has `sym_diff = 1` (`47` vs `46`, single borderline `3/98` site from probe-window grid alignment).

## Honest Limitations & Tradeoffs

- **Open short-read indel mean:** Shifts from 0.620096 to 0.586978 (-3.31 pp, +8.228 pp vs best incumbent), declining on 7 of 11 open short-read datasets (most on COLO829 chr20 0.5517 -> 0.2903 and SEQC2 chr16 0.8378 -> 0.5833, plus 10% ctDNA 0.9136 -> 0.8582 where orthogonal 300x HG004/HG005 inspection confirmed 129 of 142 extra calls are true HG004 indels absent from `ctdna_v2.atom.vcf.gz`; SEQC2 AmpliSeq indels rise 0.8387 -> 0.8485).
- **SEQC2 chr16 normal-LOH stretch:** Missed reference SNVs rise from 56 to 200, mostly (153 of 160 lost reference SNVs) inside `chr16:34.3-38.4 Mb` where the matched normal `HCC1395BL` lost one parental copy and 32 of 165 reference SNVs are common `dbSNP 155` germline polymorphisms.
- **WGS runtime on Illumina tumor chromosomes:** While FFPE exome (3.7x), WES (3.3x), ctDNA (1.1x-1.6x), and ONT (1.4x) accelerate, Illumina tumor WGS chromosomes run 2.0x to 4.3x slower than `v0.8.1` (`colo829_illumina_purity25_chr20` 39.5 -> 170.5 s).
- **C3 constant inventory:** 113 named constants audited in `docs/c3_v090_literal_classification.tsv` (`52 INFRA/TILE`, `57 EMPIRICAL_UNSWEPT`, `1 HARMLESS_FLAT`, `3 CLIFF/HEURISTIC`: `kUsualTilt`, `kContrast`, `kStep`).
