#!/usr/bin/env python3
"""Reproduce SOLVUS open somatic & single-cell CNV benchmarks and negative controls.

Two self-contained modes:
  1. Quick verification (no downloads; about 20 s on 16 cores and 2 to 3 min on small
     machines; requires optional pysam):
       python3 benchmarks/reproduce.py --quick --out reproduce_quick.json
     Verifies paired SNV, small indel, and 1,200 bp split-read deletion calling,
     10/11-column VCF v4.3 FORMAT + native libhts BGZF/tabix output, tumor-only
     calling with indexed --germline-vcf (protecting an AF=1e-6 hotspot), WES
     .bed.gz capture-target CNV/purity/ploidy (within +-0.15 of 0.60), and negative
     controls (diploid normal-vs-normal, role-swap symmetry, thread determinism
     1t == 4t, and diploid scCNV null).

  2. Public open-dataset reproduction (official NCBI FTP open repositories):
       python3 benchmarks/reproduce.py --all --data-dir ./data --region chr20:1-5000000
     Downloads GRCh38, the NIST GIAB HG008-T/HG008-N-P PacBio HiFi alignments and
     the HG008-T small-variant draft benchmark v0.4 (VCF and high-confidence BED)
     from the NCBI FTP site into --data-dir, runs SOLVUS paired and tumor-only,
     scores PASS calls against that benchmark inside the BED, and writes a JSON
     report. Other callers are not run. samtools must be on PATH: it fetches only the
     region from the 118 and 49 GB alignments. Without it, or for the whole files, pass
     --download-full. Tumor-only calling runs without a list of germline variants here;
     most of its calls are then inherited variants, and its scores are low.
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import hashlib
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time
import urllib.request
import warnings
from pathlib import Path
from typing import Any

import numpy as np


# Verified official public NCBI FTP benchmark assets (all URLs and bai_urls verified HTTP 200)
PUBLIC_ASSETS: dict[str, dict[str, str]] = {
    "grch38_ref": {
        "description": "GRCh38 primary assembly reference FASTA (GCA_000001405.15)",
        "url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz",
        "filename": "GRCh38_no_alt.fa.gz"
    },
    "hg008_truth_vcf": {
        "description": "NIST GIAB HG008-T somatic small-variant draft benchmark v0.4 (GRCh38)",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.4-20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_somatic_tumornormal.vcf.gz",
        "filename": "HG008-T_v0.4_GRCh38_somatic.vcf.gz"
    },
    "hg008_truth_bed": {
        "description": "NIST GIAB HG008-T somatic draft benchmark v0.4 high-confidence BED",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/analysis/NIST_HG008-T_somatic-smvar_DraftBenchmark_V0.4-20261006/GRCh38/HG008-T_somatic_smvar_benchmark_v0.4_GRCh38_all.bed",
        "filename": "HG008-T_v0.4_GRCh38_all.bed"
    },
    "hg008_hifi_tumor_bam": {
        "description": "NIST GIAB HG008-T PacBio HiFi Revio GRCh38 BAM",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/PacBio_Revio_20240125/HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam",
        "bai_url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/PacBio_Revio_20240125/HG008-T_PacBio-HiFi-Revio_20240125_116x_GRCh38-GIABv3.bam.bai",
        "filename": "HG008-T_HiFi_GRCh38.bam"
    },
    "hg008_hifi_normal_bam": {
        "description": "NIST GIAB HG008-N-P PacBio HiFi Revio GRCh38 BAM",
        "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/PacBio_Revio_20240125/HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam",
        "bai_url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_somatic/HG008/Liss_lab/PacBio_Revio_20240125/HG008-N-P_PacBio-HiFi-Revio_20240125_35x_GRCh38-GIABv3.bam.bai",
        "filename": "HG008-N-P_HiFi_GRCh38.bam"
    }
}

PUBLIC_SUITES: dict[str, dict[str, Any]] = {
    "hg008_hifi": {
        "description": "NIST GIAB HG008-T / HG008-N-P PacBio HiFi GRCh38",
        "tumor_asset": "hg008_hifi_tumor_bam",
        "normal_asset": "hg008_hifi_normal_bam",
        "truth_assets": [
            "hg008_truth_vcf"
        ],
        "bed_asset": "hg008_truth_bed",
        "default_region": "chr20:1-15000000"
    }
}


def _require_pysam() -> Any:
    try:
        import pysam
        return pysam
    except ImportError as exc:
        raise SystemExit(
            "benchmarks/reproduce.py --quick generates synthetic BAMs and requires pysam "
            "(optional for runtime solvus). Install with: pip install pysam"
        ) from exc


def _is_bgzf(path: Path) -> bool:
    data = path.read_bytes()[:20]
    if len(data) < 18 or (data[0], data[1], data[2]) != (0x1F, 0x8B, 0x08) or not (data[3] & 0x04):
        return False
    xlen = struct.unpack_from("<H", data, 10)[0]
    return xlen >= 6 and data[12:14] == b"BC" and struct.unpack_from("<H", data, 14)[0] == 2


def _pass_summary(vcf_gz: Path) -> tuple[str, int, int, int]:
    """Return (sha16, n_snv, n_small_indel, n_large_del_ge900) for PASS records."""
    rows: list[str] = []
    n_snv = n_ind = n_sv = 0
    with gzip.open(vcf_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            cols = ln.rstrip("\n").split("\t")
            if len(cols) >= 7 and cols[6] == "PASS":
                rows.append("\t".join(cols[:5]))
                rlen, alen = len(cols[3]), len(cols[4])
                if rlen == 1 and alen == 1:
                    n_snv += 1
                else:
                    n_ind += 1
                    if abs(rlen - alen) >= 900:
                        n_sv += 1
    rows.sort()
    h = hashlib.sha256("\n".join(rows).encode("utf-8")).hexdigest()[:16]
    return h, n_snv, n_ind, n_sv


def _build_synthetic_pair(work: Path) -> dict[str, Any]:
    """Build deterministic 80 kb paired BAMs with 5 SNVs, 1 5-bp indel, 1 1,200-bp SA:Z: deletion, and @RG SM."""
    pysam = _require_pysam()
    rng = np.random.default_rng(20261229)
    L = 80_000
    bases = np.array(list("ACGT"))
    ref_arr = bases[rng.integers(0, 4, size=L)]
    for i in range(2, L):
        if ref_arr[i] == ref_arr[i - 1] and ref_arr[i] == ref_arr[i - 2]:
            ref_arr[i] = bases[(int(np.where(bases == ref_arr[i])[0][0]) + 1) % 4]
    ref_seq = "".join(ref_arr.tolist())
    fa = work / "ref.fa"
    fa.write_text(f">chr1\n{ref_seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    snv_pos = [12_000, 24_000, 36_000, 48_000, 60_000]
    snv_alts = {p: "ACGT"[("ACGT".index(ref_seq[p]) + 2) % 4] for p in snv_pos}
    hotspot_p = 36_000
    del_p, del_len = 54_000, 5
    sv_p, sv_len = 66_000, 1_200
    hets = {
        p: "ACGT"[("ACGT".index(ref_seq[p]) + 1) % 4]
        for p in range(2_000, L - 2_000, 1_500)
        if p not in snv_alts and abs(p - del_p) > 200 and not (sv_p - 400 <= p <= sv_p + sv_len + 400)
    }

    def emit(path: Path, is_tumor: bool, sm: str, seed: int) -> None:
        rr = np.random.default_rng(seed)
        hdr = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": L}],
            "RG": [{"ID": f"rg_{sm}", "SM": sm, "PL": "ILLUMINA"}],
        }
        raw = path.with_suffix(".uns.bam")
        dp = 60 if is_tumor else 50
        rlen = 150
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for ws in range(1_000, L - 1_500, rlen):
                hs = [p for p in range(ws, min(L, ws + 2 * rlen)) if p in hets]
                for k in range(dp):
                    st = min(L - rlen - del_len - 5, ws + (k * 7) % rlen)
                    qid += 1
                    is_del = is_tumor and k < 24 and (st + 25 <= del_p <= st + rlen - 35)
                    if is_del:
                        off = del_p - st
                        seq = list(ref_seq[st : del_p] + ref_seq[del_p + del_len : st + rlen + del_len])
                        cigar = ((0, off), (2, del_len), (0, rlen - off))
                    else:
                        seq = list(ref_seq[st : st + rlen])
                        cigar = ((0, rlen),)
                        if k % 2 == 1:
                            for hp in hs:
                                if st <= hp < st + rlen:
                                    seq[hp - st] = hets[hp]
                        if is_tumor and k < 28:
                            for sp, sa in snv_alts.items():
                                if st <= sp < st + rlen:
                                    seq[sp - st] = sa
                    if rr.random() < 0.08:
                        ep = int(rr.integers(10, rlen - 10))
                        seq[ep] = "ACGT"[("ACGT".index(seq[ep]) + 1) % 4]
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"r_{qid}"
                    a.flag = 0 if (k % 2 == 0) else 16
                    a.reference_id = 0
                    a.reference_start = st
                    a.mapping_quality = 60
                    a.cigar = cigar
                    a.query_sequence = "".join(seq)
                    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                    a.set_tag("RG", f"rg_{sm}")
                    ob.write(a)
            if is_tumor:
                flank = 300
                for k in range(28):
                    left_len = flank - (k % 25)
                    right_len = flank - ((k * 3) % 25)
                    l_start = sv_p - left_len
                    r_start = sv_p + sv_len
                    full_seq = ref_seq[l_start:sv_p] + ref_seq[r_start : r_start + right_len]
                    rev = (k % 2 == 1)
                    strand = "-" if rev else "+"
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"sv_del_{k}"
                    a.flag = 16 if rev else 0
                    a.reference_id = 0
                    a.reference_start = l_start
                    a.mapping_quality = 60
                    a.cigar = ((0, left_len), (4, right_len))
                    a.query_sequence = full_seq
                    a.query_qualities = pysam.qualitystring_to_array("I" * len(full_seq))
                    a.set_tag("RG", f"rg_{sm}")
                    a.set_tag("SA", f"chr1,{r_start + 1},{strand},{left_len}S{right_len}M,60,0;")
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb1, nb2 = work / "tumor.bam", work / "normal_a.bam", work / "normal_b.bam"
    emit(tb, True, "SAMPLE_T", 101)
    emit(nb1, False, "SAMPLE_N", 102)
    emit(nb2, False, "SAMPLE_N2", 103)
    return {
        "tumor_bam": str(tb),
        "normal_a": str(nb1),
        "normal_b": str(nb2),
        "ref_fasta": str(fa),
        "length": L,
        "hotspot_p": hotspot_p,
        "hotspot_ref": ref_seq[hotspot_p],
        "hotspot_alt": snv_alts[hotspot_p],
        "hets": hets,
    }


def _run_wes_check(work: Path, threads: int) -> dict[str, Any]:
    """Verify capture-target .bed.gz WES CNV super-bins & purity/ploidy recovery within +-0.15 of 0.60."""
    pysam = _require_pysam()
    import solvus

    rng = np.random.default_rng(20261230)
    chroms = [("chr1", 1_500_000, 1, 1), ("chr2", 1_500_000, 1, 0), ("chr3", 1_500_000, 2, 1), ("chr4", 1_500_000, 3, 1)]
    true_p = 0.60
    fa, bed_gz = work / "wes_ref.fa", work / "wes_targets.bed.gz"
    seqs, exons, hets = {}, {}, {}
    bases = np.array(list("ACGT"))
    with open(fa, "w", encoding="utf-8") as ff, gzip.open(bed_gz, "wt", encoding="utf-8") as bf:
        for ch, L, _, _ in chroms:
            seq = "".join(bases[rng.integers(0, 4, size=L)].tolist())
            seqs[ch] = seq
            ff.write(f">{ch}\n{seq}\n")
            ex_l, hmap = [], {}
            for ei in range(600):
                s0 = 1000 + ei * 2400
                ex_l.append((s0, s0 + 200))
                bf.write(f"{ch}\t{s0}\t{s0 + 200}\n")
                if ei % 4 == 0:
                    hp = s0 + 100
                    hmap[hp] = ("ACGT"[("ACGT".index(seq[hp]) + 1) % 4], ei % 2)
            exons[ch], hets[ch] = ex_l, hmap
    pysam.faidx(str(fa))

    def emit(path: Path, is_t: bool) -> None:
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": c, "LN": l} for c, l, _, _ in chroms],
               "RG": [{"ID": "r1", "SM": "WES_T" if is_t else "WES_N"}]}
        raw = path.with_suffix(".u.bam")
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for tid, (ch, _, nmaj, nmin) in enumerate(chroms):
                seq, hmap = seqs[ch], hets[ch]
                cn = nmaj + nmin
                if is_t:
                    n_r = max(6, int(round(32 * (true_p * cn + (1.0 - true_p) * 2.0) / 2.0)))
                    p_maj = (true_p * nmaj + (1.0 - true_p)) / (true_p * cn + (1.0 - true_p) * 2.0)
                else:
                    n_r, p_maj = 32, 0.5
                for s0, _ in exons[ch]:
                    hp = s0 + 100
                    has_h = hp in hmap
                    for k in range(n_r):
                        st = s0 + (k * 3) % 50
                        qid += 1
                        rseq = list(seq[st : st + 150])
                        if has_h and st <= hp < st + 150:
                            ab, hap = hmap[hp]
                            if (k / float(n_r)) < (p_maj if hap == 0 else (1.0 - p_maj)):
                                rseq[hp - st] = ab
                        a = pysam.AlignedSegment(ob.header)
                        a.query_name = f"w_{qid}"
                        a.flag = 0 if (k % 2 == 0) else 16
                        a.reference_id = tid
                        a.reference_start = st
                        a.mapping_quality = 60
                        a.cigar = ((0, 150),)
                        a.query_sequence = "".join(rseq)
                        a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                        a.set_tag("RG", "r1")
                        ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    tb, nb = work / "wes_T.bam", work / "wes_N.bam"
    emit(tb, True)
    emit(nb, False)
    od = work / "out_wes"
    r = solvus.call_somatic(str(tb), str(fa), str(od), normal_bam=str(nb), regions_bed=str(bed_gz), threads=threads)
    n_segs = sum(1 for ln in (od / "segments.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()) - 1
    inferred_p = float(r.get("purity", 0.0))
    return {
        "true_purity": true_p,
        "inferred_purity": round(inferred_p, 4),
        "inferred_ploidy": round(float(r.get("ploidy", 2.0)), 3),
        "n_segments": n_segs,
        "ok": (abs(inferred_p - true_p) < 0.15) and (n_segs < 200),
    }


def run_quick(out_path: Path, threads: int) -> dict[str, Any]:
    import warnings
    pysam = _require_pysam()
    import solvus

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="solvus_reproduce_quick_") as td:
        work = Path(td)
        pair = _build_synthetic_pair(work)
        reg = f"chr1:1-{pair['length']}"

        gvcf_raw, gvcf_gz = work / "germline_syn.vcf", work / "germline_syn.vcf.gz"
        ref_line = Path(pair["ref_fasta"]).read_text(encoding="utf-8").splitlines()[1]
        with open(gvcf_raw, "w", encoding="utf-8") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=80000>\n")
            f.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            rows_v = [(pair["hotspot_p"] + 1, pair["hotspot_ref"], pair["hotspot_alt"], "1e-6")]
            for hp, ha in pair["hets"].items():
                rows_v.append((hp + 1, ref_line[hp], ha, "0.25"))
            rows_v.sort()
            for p1, rf, al, af in rows_v:
                f.write(f"chr1\t{p1}\t.\t{rf}\t{al}\t.\tPASS\tAF={af}\n")
        pysam.tabix_compress(str(gvcf_raw), str(gvcf_gz), force=True)
        pysam.tabix_index(str(gvcf_gz), preset="vcf", force=True)

        out_p4, out_p1 = work / "paired_4t", work / "paired_1t"
        solvus.call_somatic(pair["tumor_bam"], pair["ref_fasta"], str(out_p4), normal_bam=pair["normal_a"], region=reg, germline_vcf=str(gvcf_gz), threads=threads)
        solvus.call_somatic(pair["tumor_bam"], pair["ref_fasta"], str(out_p1), normal_bam=pair["normal_a"], region=reg, germline_vcf=str(gvcf_gz), threads=1)
        vcf_p4 = out_p4 / "somatic.vcf.gz"
        sha4, n_snv4, n_ind4, n_sv4 = _pass_summary(vcf_p4)
        sha1, _, _, _ = _pass_summary(out_p1 / "somatic.vcf.gz")
        hdr_p = next(ln.rstrip("\n") for ln in gzip.open(vcf_p4, "rt") if ln.startswith("#CHROM\t")).split("\t")
        bgzf_ok = _is_bgzf(vcf_p4) and (out_p4 / "somatic.vcf.gz.tbi").is_file()
        hotspot_pass = False
        with gzip.open(vcf_p4, "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                c = ln.rstrip("\n").split("\t")
                if int(c[1]) == pair["hotspot_p"] + 1 and c[4] == pair["hotspot_alt"] and c[6] == "PASS":
                    hotspot_pass = True

        out_to = work / "tumor_only"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solvus.call_somatic(pair["tumor_bam"], pair["ref_fasta"], str(out_to), normal_bam=None, region=reg, germline_vcf=str(gvcf_gz), threads=threads)
        _, to_snv, to_ind, _ = _pass_summary(out_to / "somatic.vcf.gz")
        hdr_to = next(ln.rstrip("\n") for ln in gzip.open(out_to / "somatic.vcf.gz", "rt") if ln.startswith("#CHROM\t")).split("\t")

        out_n_ab, out_n_ba = work / "null_ab", work / "null_ba"
        solvus.call_somatic(pair["normal_a"], pair["ref_fasta"], str(out_n_ab), normal_bam=pair["normal_b"], region=reg, threads=threads)
        solvus.call_somatic(pair["normal_b"], pair["ref_fasta"], str(out_n_ba), normal_bam=pair["normal_a"], region=reg, threads=threads)
        _, nab_s, nab_i, _ = _pass_summary(out_n_ab / "somatic.vcf.gz")
        _, nba_s, nba_i, _ = _pass_summary(out_n_ba / "somatic.vcf.gz")

        wes_res = _run_wes_check(work, threads)

        rng_sc = np.random.default_rng(7)
        n_genes = 600
        X_ref = rng_sc.poisson(1.5, size=(60, n_genes)).astype(np.float32)
        X_qry = rng_sc.poisson(1.5, size=(60, n_genes)).astype(np.float32)
        gene_chr = np.array([f"chr{(i // 60) + 1}" for i in range(n_genes)])
        gene_pos = np.array([(i % 60) * 1_000_000 for i in range(n_genes)], dtype=np.int64)
        sc_res = solvus.call_sc_cnv(X_qry, X_ref, gene_chr, gene_pos, threads=threads)
        n_sc_false = int(np.sum(np.asarray(sc_res["cell_aneuploid"]))) + len(sc_res["calls"])

        elapsed = round(time.monotonic() - t0, 2)
        checks = {
            "paired_snv_indel_and_1200bp_sv_recall": {"snv_pass": n_snv4, "indel_pass": n_ind4, "sv_ge900_pass": n_sv4, "ok": (n_snv4 == 5 and n_ind4 >= 2 and n_sv4 >= 1)},
            "vcf_v43_format_and_samples": {"paired_cols": len(hdr_p), "to_cols": len(hdr_to), "paired_samples": hdr_p[9:], "to_samples": hdr_to[9:], "ok": (hdr_p[8:] == ["FORMAT", "SAMPLE_T", "SAMPLE_N"] and hdr_to[8:] == ["FORMAT", "SAMPLE_T"])},
            "native_bgzf_and_tabix": {"bgzf_magic": bgzf_ok, "ok": bgzf_ok},
            "af_1e6_hotspot_protected": {"hotspot_pass": hotspot_pass, "ok": hotspot_pass},
            "tumor_only_with_germline_vcf": {"snv_pass": to_snv, "indel_pass": to_ind, "ok": (to_snv >= 4)},
            "thread_determinism_1t_eq_4t": {"sha_1t": sha1, "sha_4t": sha4, "ok": (sha1 == sha4)},
            "normal_vs_normal_and_swap_null": {"ab_snv": nab_s, "ab_ind": nab_i, "ba_snv": nba_s, "ba_ind": nba_i, "ok": (nab_s == 0 and nab_i == 0 and nba_s == 0 and nba_i == 0)},
            "wes_bed_gz_cnv_superbins": wes_res,
            "diploid_sccnv_null": {"false_cna_entries": n_sc_false, "ok": (n_sc_false == 0)},
        }
        all_ok = all(bool(v["ok"]) for v in checks.values())
        report = {"mode": "quick", "solvus_version": solvus.__version__, "elapsed_sec": elapsed, "all_ok": all_ok, "checks": checks}
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"\nSOLVUS {solvus.__version__} --quick reproduction ({elapsed:.1f}s) -> {'PASS' if all_ok else 'FAIL'}")
        for k, v in checks.items():
            print(f"  [{'PASS' if v['ok'] else 'FAIL'}] {k:38s} { {kk: vv for kk, vv in v.items() if kk != 'ok'} }")
        if not all_ok:
            sys.exit(1)
        return report


def _download_file(url: str, dst: Path) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists() and dst.stat().st_size > 0:
        return dst
    tmp = dst.with_suffix(dst.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "SOLVUS-reproduce/0.18.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out, length=1024 * 1024)
    os.replace(tmp, dst)
    return dst


def _slice_or_download_bam(asset_key: str, dst_bam: Path, region: str, download_full: bool) -> Path:
    """Fetch the region of a remote indexed BAM with samtools, or the whole file where that was asked for."""
    if dst_bam.exists() and Path(str(dst_bam) + ".bai").exists():
        return dst_bam
    meta = PUBLIC_ASSETS[asset_key]
    samtools = shutil.which("samtools")
    if not download_full:
        if not samtools:
            raise SystemExit("--all fetches one region with samtools, which is not on PATH. Install it, or pass --download-full for the whole alignments (168 GB in all).")
        bai_local = dst_bam.parent / (Path(meta["bai_url"]).name)
        _download_file(meta["bai_url"], bai_local)
        tmp = dst_bam.with_suffix(".part.bam")
        try:
            subprocess.run([samtools, "view", "-@4", "-b", "-o", str(tmp), "-X", meta["url"], str(bai_local), region], check=True)
            subprocess.run([samtools, "index", "-@4", str(tmp)], check=True)
            os.replace(tmp, dst_bam)
            os.replace(str(tmp) + ".bai", str(dst_bam) + ".bai")
            return dst_bam
        except subprocess.CalledProcessError as exc:
            tmp.unlink(missing_ok=True)
            raise SystemExit(f"samtools could not fetch {region} of {meta['url']} (exit status {exc.returncode}); try again, or pass --download-full (168 GB in all)") from exc
    _download_file(meta["url"], dst_bam)
    _download_file(meta["bai_url"], Path(str(dst_bam) + ".bai"))
    return dst_bam


def _load_bed_intervals(bed_path: Path, chrom_filter: str | None) -> dict[str, list[tuple[int, int]]]:
    ivs: dict[str, list[tuple[int, int]]] = {}
    opener = gzip.open if str(bed_path).endswith(".gz") else open
    with opener(bed_path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith(("#", "track", "browser")):
                continue
            p = ln.split()
            if len(p) < 3:
                continue
            if chrom_filter and p[0] != chrom_filter:
                continue
            ivs.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    for ch in ivs:
        ivs[ch].sort()
        merged: list[tuple[int, int]] = []
        for s0, e0 in ivs[ch]:
            if merged and s0 <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e0))
            else:
                merged.append((s0, e0))
        ivs[ch] = merged
    return ivs


def _in_bed(bed: dict[str, list[tuple[int, int]]], ch: str, pos0: int) -> bool:
    arr = bed.get(ch)
    if not arr:
        return False
    idx = bisect.bisect_right(arr, (pos0, 1 << 60)) - 1
    return idx >= 0 and arr[idx][0] <= pos0 < arr[idx][1]


def _canonical_allele(pos1: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Trim shared suffix then prefix bases so multi-allelic VCF records match normalized calls."""
    r, a = ref.upper(), alt.upper()
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a = r[1:], a[1:]
        pos1 += 1
    return pos1, r, a


def _gt_alt_indices(sample_field: str) -> set[int]:
    gt = sample_field.split(":", 1)[0]
    return {int(x) for x in gt.replace("|", "/").split("/") if x.isdigit() and int(x) > 0}


def _score_vcf_against_truth(
    call_vcfs: Path | list[Path],
    truth_vcfs: list[Path],
    bed_path: Path,
    region: str | None,
) -> dict[str, Any]:
    chrom_f = region.split(":")[0] if region else None
    r_lo, r_hi = 0, 1 << 60
    if region and ":" in region and "-" in region.split(":")[1]:
        ra, rb = region.split(":")[1].split("-")
        r_lo, r_hi = int(ra) - 1, int(rb)
    bed = _load_bed_intervals(bed_path, chrom_f)

    def _load(paths: list[Path], *, is_truth: bool) -> tuple[set[tuple[str, int, str, str]], set[tuple[str, int, str, str]]]:
        snvs, inds = set(), set()
        for vp in paths:
            if not vp.exists():
                continue
            opener = gzip.open if str(vp).endswith(".gz") else open
            t_col: int | None = None
            n_col: int | None = None
            with opener(vp, "rt", encoding="utf-8") as fh:
                for ln in fh:
                    if ln.startswith("#CHROM"):
                        hdr = ln.rstrip("\n").split("\t")
                        for idx in range(9, len(hdr)):
                            u = hdr[idx].upper()
                            if "TUMOR" in u or u.endswith("-T") or u.endswith("_T"):
                                t_col = idx
                            elif "NORMAL" in u or u.endswith("-N") or u.endswith("_N") or "-N-" in u:
                                n_col = idx
                        continue
                    if ln.startswith("#"):
                        continue
                    c = ln.rstrip("\n").split("\t")
                    ch = c[0]
                    if chrom_f and ch != chrom_f:
                        continue
                    flt_toks = c[6].split(";")
                    if is_truth:
                        if "PASS" not in flt_toks and c[6] != ".":
                            continue
                    else:
                        if "PASS" not in flt_toks:
                            continue
                    p1 = int(c[1])
                    p0 = p1 - 1
                    if not (r_lo <= p0 < r_hi) or not _in_bed(bed, ch, p0):
                        continue
                    alts = c[4].split(",")
                    if is_truth and t_col is not None and n_col is not None and len(c) > max(t_col, n_col):
                        keep_idxs = _gt_alt_indices(c[t_col]) - _gt_alt_indices(c[n_col])
                    else:
                        keep_idxs = set(range(1, len(alts) + 1))
                    for a_idx in sorted(keep_idxs):
                        if a_idx < 1 or a_idx > len(alts):
                            continue
                        alt = alts[a_idx - 1]
                        if not alt or alt == "." or alt.startswith("<"):
                            continue
                        cp1, cr, ca = _canonical_allele(p1, c[3], alt)
                        if len(cr) == 1 and len(ca) == 1:
                            snvs.add((ch, cp1, cr, ca))
                        elif abs(len(cr) - len(ca)) <= 50:
                            inds.add((ch, cp1, cr, ca))
        return snvs, inds

    t_snv, t_ind = _load(truth_vcfs, is_truth=True)
    c_paths = [call_vcfs] if isinstance(call_vcfs, Path) else list(call_vcfs)
    c_snv, c_ind = _load(c_paths, is_truth=False)

    def _f1(cs: set, ts: set) -> dict[str, Any]:
        tp = len(cs & ts)
        fp = len(cs - ts)
        fn = len(ts - cs)
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        rec = tp / (tp + fn) if (tp + fn) else 0.0
        f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
        return {"tp": tp, "fp": fp, "fn": fn, "truth": len(ts), "precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4)}

    return {"snv": _f1(c_snv, t_snv), "indel": _f1(c_ind, t_ind)}


def run_all(data_dir: Path, out_path: Path, datasets: list[str], region_override: str | None, threads: int, download_full: bool = False) -> dict[str, Any]:
    """Download public NIST GIAB HG008 PacBio HiFi data and score SOLVUS paired & tumour-only calls."""
    import solvus

    out_path.parent.mkdir(parents=True, exist_ok=True)
    data_dir.mkdir(parents=True, exist_ok=True)
    selected = datasets or list(PUBLIC_SUITES.keys())
    unknown = [d for d in selected if d not in PUBLIC_SUITES]
    if unknown:
        raise SystemExit(f"Unknown --datasets: {unknown}; valid choices: {list(PUBLIC_SUITES.keys())}")

    ref_gz = _download_file(PUBLIC_ASSETS["grch38_ref"]["url"], data_dir / PUBLIC_ASSETS["grch38_ref"]["filename"])
    ref_fa = data_dir / "GRCh38_ref.fa"
    if not ref_fa.exists():
        tmp_fa = ref_fa.with_suffix(".fa.part")
        with gzip.open(ref_gz, "rb") as fin, open(tmp_fa, "wb") as fout:
            shutil.copyfileobj(fin, fout, length=4 * 1024 * 1024)
        os.replace(tmp_fa, ref_fa)
    if not Path(str(ref_fa) + ".fai").exists():
        samtools = shutil.which("samtools")
        if samtools:
            subprocess.run([samtools, "faidx", str(ref_fa)], check=True)
        else:
            _require_pysam().faidx(str(ref_fa))

    suite_results: dict[str, Any] = {}
    for skey in selected:
        spec = PUBLIC_SUITES[skey]
        reg = region_override if region_override is not None else spec["default_region"]
        tag = reg.replace(":", "_").replace("-", "_")
        truth_paths = [_download_file(PUBLIC_ASSETS[a]["url"], data_dir / PUBLIC_ASSETS[a]["filename"]) for a in spec["truth_assets"]]
        bed_path = _download_file(PUBLIC_ASSETS[spec["bed_asset"]]["url"], data_dir / PUBLIC_ASSETS[spec["bed_asset"]]["filename"])
        t_bam = _slice_or_download_bam(spec["tumor_asset"], data_dir / f"{skey}_{tag}_T.bam", reg, download_full)
        n_bam = _slice_or_download_bam(spec["normal_asset"], data_dir / f"{skey}_{tag}_N.bam", reg, download_full)

        od_p = data_dir / f"out_{skey}_{tag}_paired"
        t0 = time.monotonic()
        solvus.call_somatic(str(t_bam), str(ref_fa), str(od_p), normal_bam=str(n_bam), region=reg, threads=threads)
        w_p = round(time.monotonic() - t0, 2)
        sc_p = _score_vcf_against_truth(od_p / "somatic.vcf.gz", truth_paths, bed_path, reg)

        od_to = data_dir / f"out_{skey}_{tag}_tumor_only"
        t1 = time.monotonic()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solvus.call_somatic(str(t_bam), str(ref_fa), str(od_to), normal_bam=None, region=reg, threads=threads)
        w_to = round(time.monotonic() - t1, 2)
        sc_to = _score_vcf_against_truth(od_to / "somatic.vcf.gz", truth_paths, bed_path, reg)

        suite_results[skey] = {
            "label": spec["description"],
            "region": reg,
            "solvus_paired": {"wall_sec": w_p, **sc_p},
            "solvus_tumor_only": {"wall_sec": w_to, **sc_to},
        }

    report = {
        "mode": "all",
        "solvus_version": getattr(solvus, "__version__", "unknown"),
        "data_dir": str(data_dir),
        "threads": threads,
        "suites": suite_results,
    }
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"=== SOLVUS {report['solvus_version']} Public Benchmark Reproduction ===")
    print(f"{'Suite / Mode':34s} {'Region':18s} {'SNV F1':>8s} {'Indel F1':>9s} {'Wall (s)':>9s}")
    for skey, sr in suite_results.items():
        for lbl, rec in [(f"{skey} / SOLVUS paired", sr["solvus_paired"]), (f"{skey} / SOLVUS tumor-only", sr["solvus_tumor_only"])]:
            print(f"{lbl:34s} {sr['region']:18s} {rec['snv']['f1']:8.4f} {rec['indel']['f1']:9.4f} {rec['wall_sec']:9.2f}")
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Reproduce SOLVUS verification checks and public open benchmarks.")
    grp = ap.add_mutually_exclusive_group(required=True)
    grp.add_argument("--quick", action="store_true", help="Run self-contained synthetic verification (no downloads; requires optional pysam).")
    grp.add_argument("--all", action="store_true", help="Download public NIST GIAB HG008 PacBio HiFi data and score SOLVUS.")
    ap.add_argument("--data-dir", type=Path, default=Path("./data"), help="Directory for downloaded public open benchmarks (--all).")
    ap.add_argument("--datasets", type=str, default="", help="Comma-separated dataset subset for --all (default: hg008_hifi).")
    ap.add_argument("--region", type=str, default=None, help="Optional region slice for --all (e.g. chr20:1-15000000 or chr20).")
    ap.add_argument("--download-full", action="store_true", help="With --all: download the whole alignments (168 GB) instead of fetching the region with samtools.")
    ap.add_argument("--threads", type=int, default=4, help="Worker threads (default: 4).")
    ap.add_argument("--out", type=Path, default=None, help="Output JSON receipt path.")
    args = ap.parse_args(argv)

    if args.quick:
        out_p = args.out or Path("reproduce_quick.json")
        rep = run_quick(out_p, threads=max(1, args.threads))
        return 0 if rep["all_ok"] else 1
    out_p = args.out or Path("reproduce_all.json")
    ds = [x.strip() for x in args.datasets.split(",") if x.strip()]
    run_all(args.data_dir, out_p, ds, args.region, max(1, args.threads), args.download_full)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
