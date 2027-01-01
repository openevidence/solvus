#!/usr/bin/env python3
"""Self-contained public verification script for SOLVUS.

Runs strictly on synthetic public-style data (zero downloads, zero private paths)
against the currently installed `solvus` package and exits 0 when all core
scientific, output-spec, determinism, and safety checks pass.

Usage:
    python3 reproduce_public.py [--threads 4] [--out receipt.json]

Optional external tools on PATH (`samtools`, `bcftools`, `bgzip`, `tabix`):
when present, strict CRAM parity, BGZF `.fa.gz` parity, `tabix` range queries,
and `bcftools norm --check-ref e` VCF v4.3 validation are also executed.
"""
from __future__ import annotations

import argparse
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
import warnings
from pathlib import Path
from typing import Any

import numpy as np


_BGZF_EOF = (
    b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00"
    b"BC\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
)
_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def _is_valid_bgzf(path: Path) -> bool:
    raw = path.read_bytes()
    if len(raw) < len(_BGZF_EOF) + 18:
        return False
    if (raw[0], raw[1], raw[2]) != (0x1F, 0x8B, 0x08) or not (raw[3] & 0x04):
        return False
    xlen = struct.unpack_from("<H", raw, 10)[0]
    has_bc = xlen >= 6 and raw[12:14] == b"BC" and struct.unpack_from("<H", raw, 14)[0] == 2
    return has_bc and raw.endswith(_BGZF_EOF)


def _read_vcf_records(vcf_gz: Path) -> tuple[list[str], list[list[str]]]:
    headers: list[str] = []
    rows: list[list[str]] = []
    with gzip.open(vcf_gz, "rt", encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("#"):
                headers.append(ln)
            elif ln:
                rows.append(ln.split("\t"))
    return headers, rows


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()[:16]


def _build_synthetic_dataset(work: Path) -> dict[str, Any]:
    import pysam

    rng = np.random.default_rng(20261231)
    L = 30_000
    bases = np.array(list("ACGT"))
    arr = bases[rng.integers(0, 4, size=L)]
    for i in range(2, L):
        if arr[i] == arr[i - 1] and arr[i] == arr[i - 2]:
            arr[i] = bases[(int(np.where(bases == arr[i])[0][0]) + 1) % 4]
    ref_upper = "".join(arr.tolist())
    # Include lowercase bases and an N gap to verify reference handling
    ref_mixed = (
        ref_upper[:8_000]
        + ref_upper[8_000:8_500].lower()
        + ref_upper[8_500:24_000]
        + ("N" * 100)
        + ref_upper[24_100:]
    )
    fa = work / "ref.fa"
    fa.write_text(f">chr1\n{ref_mixed}\n", encoding="utf-8")
    pysam.faidx(str(fa))

    snvs = {
        4_000: "ACGT"[("ACGT".index(ref_upper[4_000]) + 2) % 4],
        8_250: "ACGT"[("ACGT".index(ref_upper[8_250]) + 2) % 4],  # inside lowercase ref
        12_000: "ACGT"[("ACGT".index(ref_upper[12_000]) + 2) % 4],  # hotspot protected at AF=1e-6
    }
    del5_p, del5_len = 15_000, 5
    ins3_p, ins3_seq = 18_000, "GTA"
    sv_p, sv_len = 21_000, 1_200
    ffpe_p = ref_upper.index("C", 10_000)

    hets = {
        p: "ACGT"[("ACGT".index(ref_upper[p]) + 1) % 4]
        for p in range(1_200, L - 1_200, 1_200)
        if all(abs(p - x) > 200 for x in (*snvs.keys(), del5_p, ins3_p, ffpe_p))
        and not (sv_p - 400 <= p <= sv_p + sv_len + 400)
        and not (23_800 <= p <= 24_300)
    }

    def emit_bam(
        path: Path,
        *,
        is_tumor: bool,
        sm: str,
        seed: int,
        dp: int = 60,
        ffpe_sites: list[int] | None = None,
        add_sv: bool = False,
    ) -> None:
        rr = np.random.default_rng(seed)
        hdr = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": L}],
            "RG": [{"ID": "rg1", "SM": sm, "PL": "ILLUMINA"}],
        }
        raw = path.with_suffix(".uns.bam")
        rlen = 150
        ffpe_set = set(ffpe_sites or [])
        with pysam.AlignmentFile(str(raw), "wb", header=hdr) as ob:
            qid = 0
            for ws in range(200, L - 400, rlen):
                hs = [p for p in range(ws, min(L, ws + 2 * rlen)) if p in hets]
                fs = [p for p in range(ws, min(L, ws + 2 * rlen)) if p in ffpe_set]
                for k in range(dp):
                    st = min(L - rlen - 10, ws + (k * 7) % rlen)
                    qid += 1
                    is_rev = (k % 2 == 1)
                    is_f1r2 = (k % 4 < 2)
                    flag = (67 if not is_rev else 147) if is_f1r2 else (131 if not is_rev else 83)
                    if is_tumor and k < int(dp * 0.4) and (st + 25 <= del5_p <= st + rlen - 35):
                        off = del5_p - st
                        seq = list(ref_upper[st:del5_p] + ref_upper[del5_p + del5_len : st + rlen + del5_len])
                        cigar = ((0, off), (2, del5_len), (0, rlen - off))
                    elif is_tumor and k < int(dp * 0.4) and (st + 25 <= ins3_p <= st + rlen - 35):
                        off = ins3_p - st
                        seq = list(ref_upper[st:ins3_p] + ins3_seq + ref_upper[ins3_p : st + rlen - len(ins3_seq)])
                        cigar = ((0, off), (1, len(ins3_seq)), (0, rlen - off - len(ins3_seq)))
                    else:
                        seq = list(ref_upper[st : st + rlen])
                        cigar = ((0, rlen),)
                        if k % 2 == 1:
                            for hp in hs:
                                if st <= hp < st + rlen:
                                    seq[hp - st] = hets[hp]
                        if is_tumor and k < int(dp * 0.5):
                            for sp, sa in snvs.items():
                                if st <= sp < st + rlen:
                                    seq[sp - st] = sa
                        if fs and is_f1r2 and k < int(dp * 0.5):
                            for fp in fs:
                                if st <= fp < st + rlen:
                                    seq[fp - st] = "T"
                    if rr.random() < 0.06:
                        ep = int(rr.integers(10, rlen - 10))
                        if seq[ep] in "ACGT":
                            seq[ep] = "ACGT"[("ACGT".index(seq[ep]) + 1) % 4]
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"r_{qid}"
                    a.flag = flag
                    a.reference_id = 0
                    a.reference_start = st
                    a.next_reference_id = 0
                    a.next_reference_start = min(L - rlen - 10, st + 200)
                    a.template_length = 350 if not is_rev else -350
                    a.mapping_quality = 60
                    a.cigar = cigar
                    a.query_sequence = "".join(seq)
                    a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                    a.set_tag("RG", "rg1")
                    ob.write(a)
            if add_sv:
                flank = 300
                for k in range(24):
                    ll = flank - (k % 20)
                    rl = flank - ((k * 3) % 20)
                    l_st = sv_p - ll
                    r_st = sv_p + sv_len
                    fseq = ref_upper[l_st:sv_p] + ref_upper[r_st : r_st + rl]
                    rev = (k % 2 == 1)
                    a = pysam.AlignedSegment(ob.header)
                    a.query_name = f"sv_{k}"
                    a.flag = 16 if rev else 0
                    a.reference_id = 0
                    a.reference_start = l_st
                    a.mapping_quality = 60
                    a.cigar = ((0, ll), (4, rl))
                    a.query_sequence = fseq
                    a.query_qualities = pysam.qualitystring_to_array("I" * len(fseq))
                    a.set_tag("RG", "rg1")
                    a.set_tag("SA", f"chr1,{r_st + 1},{'-' if rev else '+'},{ll}S{rl}M,60,0;")
                    ob.write(a)
        pysam.sort("-o", str(path), str(raw))
        pysam.index(str(path))
        raw.unlink()

    ffpe_null_sites = [
        i for i in range(1_500, L - 1_500, 1_000) if ref_upper[i] == "C" and i not in hets
    ][:20]

    tb = work / "tumor.bam"
    nb1 = work / "normal_a.bam"
    nb2 = work / "normal_b.bam"
    n_ffpe = work / "normal_ffpe.bam"
    emit_bam(tb, is_tumor=True, sm="TUMOR SAMPLE", seed=101, dp=60, ffpe_sites=[ffpe_p], add_sv=True)
    emit_bam(nb1, is_tumor=False, sm="NORMAL_A", seed=102, dp=50)
    emit_bam(nb2, is_tumor=False, sm="NORMAL_B", seed=103, dp=50)
    emit_bam(n_ffpe, is_tumor=False, sm="NORMAL_FFPE", seed=104, dp=60, ffpe_sites=ffpe_null_sites)

    # Multiallelic germline VCF protecting hotspot at 12_000 (AF=1e-6, common alt=0.5)
    gvcf = work / "germline.vcf"
    gvcf_gz = work / "germline.vcf.gz"
    other_alt = "ACGT"[("ACGT".index(ref_upper[12_000]) + 1) % 4]
    with open(gvcf, "w", encoding="utf-8") as f:
        f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=30000>\n")
        f.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        rows_g = [(12_001, ref_upper[12_000], f"{snvs[12_000]},{other_alt}", "1e-6,0.5")]
        for hp, ha in hets.items():
            rows_g.append((hp + 1, ref_upper[hp], ha, "0.25"))
        rows_g.sort()
        for p1, rf, al, af in rows_g:
            f.write(f"chr1\t{p1}\t.\t{rf}\t{al}\t.\tPASS\tAF={af}\n")
    pysam.tabix_compress(str(gvcf), str(gvcf_gz), force=True)
    pysam.tabix_index(str(gvcf_gz), preset="vcf", force=True)

    return {
        "ref_fa": fa,
        "ref_upper": ref_upper,
        "length": L,
        "tumor_bam": tb,
        "normal_a": nb1,
        "normal_b": nb2,
        "normal_ffpe": n_ffpe,
        "germline_vcf_gz": gvcf_gz,
        "snvs": snvs,
        "ffpe_p": ffpe_p,
        "del5_p": del5_p,
        "ins3_p": ins3_p,
        "sv_p": sv_p,
        "sv_len": sv_len,
    }


def run_suite(threads: int, out_json: Path | None) -> dict[str, Any]:
    import solvus
    from solvus._io import build_vcf_v43, write_vcf_gz_atomic

    t0 = time.monotonic()
    checks: dict[str, dict[str, Any]] = {}
    samtools = shutil.which("samtools")
    bcftools = shutil.which("bcftools")
    bgzip = shutil.which("bgzip")
    tabix = shutil.which("tabix")

    with tempfile.TemporaryDirectory(prefix="solvus_public_repro_") as td:
        work = Path(td)
        ds = _build_synthetic_dataset(work)
        reg = f"chr1:1-{ds['length']}"

        # 1. Paired calling + germline multiallelic hotspot protection + FFPE trap rejection
        out_p4 = work / "paired_4t"
        solvus.call_somatic(
            str(ds["tumor_bam"]), str(ds["ref_fa"]), str(out_p4),
            normal_bam=str(ds["normal_a"]), region=reg,
            germline_vcf=str(ds["germline_vcf_gz"]), threads=threads,
        )
        vcf4 = out_p4 / "somatic.vcf.gz"
        hdrs, rows = _read_vcf_records(vcf4)
        col_hdr = next(h for h in hdrs if h.startswith("#CHROM\t")).split("\t")
        pass_rows = [r for r in rows if r[6] == "PASS"]
        pass_snvs = {(int(r[1]) - 1, r[4]) for r in pass_rows if len(r[3]) == 1 and len(r[4]) == 1}
        pass_dels = [r for r in pass_rows if len(r[3]) > len(r[4])]
        pass_inss = [r for r in pass_rows if len(r[4]) > len(r[3])]
        has_sv = any(len(r[3]) - len(r[4]) >= 1000 for r in pass_dels)
        ffpe_pass = any(int(r[1]) - 1 == ds["ffpe_p"] for r in pass_rows)
        hotspot_pass = (12_000, ds["snvs"][12_000]) in pass_snvs

        checks["paired_recall_and_ffpe_trap"] = {
            "pass_snv_count": len(pass_snvs),
            "expected_snvs": len(ds["snvs"]),
            "has_5bp_del": any(len(r[3]) - len(r[4]) == 5 for r in pass_dels),
            "has_3bp_ins": any(len(r[4]) - len(r[3]) == 3 for r in pass_inss),
            "has_1200bp_sv_del": has_sv,
            "ffpe_trap_rejected": not ffpe_pass,
            "multiallelic_af1e6_hotspot_kept": hotspot_pass,
            "ok": (
                len(pass_snvs) == len(ds["snvs"])
                and any(len(r[3]) - len(r[4]) == 5 for r in pass_dels)
                and any(len(r[4]) - len(r[3]) == 3 for r in pass_inss)
                and has_sv
                and (not ffpe_pass)
                and hotspot_pass
            ),
        }

        # 2. Genuine BGZF + .tbi + VCF v4.3 header + optional bcftools/tabix validation
        bgzf_ok = _is_valid_bgzf(vcf4) and (out_p4 / "somatic.vcf.gz.tbi").is_file()
        sm_ok = col_hdr[8:] == ["FORMAT", "TUMOR_SAMPLE", "NORMAL_A"]
        bcftools_ok = True
        bcftools_note = "bcftools not on PATH (skipped)"
        if bcftools:
            rn = subprocess.run(
                [bcftools, "norm", "--check-ref", "e", "-f", str(ds["ref_fa"]), "-Ov", str(vcf4)],
                capture_output=True, text=True,
            )
            bcftools_ok = (rn.returncode == 0)
            bcftools_note = rn.stderr.strip().splitlines()[-1] if rn.stderr.strip() else "ok"
        tabix_ok = True
        if tabix:
            rt = subprocess.run([tabix, str(vcf4), reg], capture_output=True, text=True)
            tabix_ok = (rt.returncode == 0 and len(rt.stdout.strip().splitlines()) == len(rows))
        checks["vcf_v43_bgzf_tabix_bcftools"] = {
            "bgzf_magic_and_eof": bgzf_ok,
            "format_and_sanitized_rg_sm": sm_ok,
            "bcftools_norm_ok": bcftools_ok,
            "bcftools_note": bcftools_note,
            "tabix_query_ok": tabix_ok,
            "ok": bgzf_ok and sm_ok and bcftools_ok and tabix_ok,
        }

        # 3. Contig > 512 Mb automatic .csi fallback
        od_csi = work / "out_csi"
        vcf_big = build_vcf_v43(
            [("chrBig", 650_000_000)],
            [{
                "chrom": "chrBig", "pos1": 600_000_000, "ref": "A", "alt": "G", "filter": "PASS",
                "vaf": 0.5, "dp": 60, "t_ref": 30, "t_alt": 30, "ndp": 50, "nad": 0,
                "log_bf": 20.0, "post": 0.9999, "ccf": 1.0, "mult": 1,
                "f1r2": 15, "f2r1": 15, "fwd": 15, "rev": 15, "duplex": 0,
            }],
            tumor_sample="T", normal_sample="N",
        )
        write_vcf_gz_atomic(od_csi, vcf_big, threads=threads)
        csi_ok = (od_csi / "somatic.vcf.gz.csi").is_file() and not (od_csi / "somatic.vcf.gz.tbi").is_file()
        checks["csi_fallback_gt_512mb"] = {"csi_created": csi_ok, "ok": csi_ok}

        # 4. Thread determinism (1t vs threads)
        out_p1 = work / "paired_1t"
        solvus.call_somatic(
            str(ds["tumor_bam"]), str(ds["ref_fa"]), str(out_p1),
            normal_bam=str(ds["normal_a"]), region=reg,
            germline_vcf=str(ds["germline_vcf_gz"]), threads=1,
        )
        h4 = (
            _sha256_bytes(gzip.open(out_p4 / "somatic.vcf.gz", "rb").read()),
            _sha256_bytes((out_p4 / "segments.tsv").read_bytes()),
            _sha256_bytes((out_p4 / "summary.json").read_bytes()),
        )
        h1 = (
            _sha256_bytes(gzip.open(out_p1 / "somatic.vcf.gz", "rb").read()),
            _sha256_bytes((out_p1 / "segments.tsv").read_bytes()),
            _sha256_bytes((out_p1 / "summary.json").read_bytes()),
        )
        checks["thread_determinism_1t_vs_nt"] = {"threads": threads, "sha_1t": h1[0], "sha_nt": h4[0], "ok": h1 == h4}

        # 5. CRAM + BGZF .fa.gz exact parity (when samtools & bgzip are available)
        if samtools and bgzip:
            t_cram, n_cram = work / "t.cram", work / "n.cram"
            subprocess.run([samtools, "view", "-C", "-T", str(ds["ref_fa"]), "-o", str(t_cram), str(ds["tumor_bam"])], check=True)
            subprocess.run([samtools, "index", str(t_cram)], check=True)
            subprocess.run([samtools, "view", "-C", "-T", str(ds["ref_fa"]), "-o", str(n_cram), str(ds["normal_a"])], check=True)
            subprocess.run([samtools, "index", str(n_cram)], check=True)
            fa_gz = work / "ref.fa.gz"
            with open(ds["ref_fa"], "rb") as fin, open(fa_gz, "wb") as fout:
                subprocess.run([bgzip, "-c"], stdin=fin, stdout=fout, check=True)
            subprocess.run([samtools, "faidx", str(fa_gz)], check=True)
            out_cram = work / "out_cram"
            solvus.call_somatic(
                str(t_cram), str(fa_gz), str(out_cram),
                normal_bam=str(n_cram), region=reg,
                germline_vcf=str(ds["germline_vcf_gz"]), threads=threads,
            )
            h_cram = _sha256_bytes(gzip.open(out_cram / "somatic.vcf.gz", "rb").read())
            checks["cram_and_bgzf_fagz_parity"] = {"bam_sha": h4[0], "cram_fagz_sha": h_cram, "ok": h4[0] == h_cram}
        else:
            checks["cram_and_bgzf_fagz_parity"] = {"skipped": True, "reason": "samtools/bgzip not on PATH", "ok": True}

        # 6. Negative controls: clean N-vs-N, role-swap, FFPE-damaged N-vs-Fresh N, diploid scCNV
        null_counts = {}
        for lbl, a_bam, b_bam in [
            ("nvn_ab", ds["normal_a"], ds["normal_b"]),
            ("nvn_ba", ds["normal_b"], ds["normal_a"]),
            ("ffpe_vs_fresh", ds["normal_ffpe"], ds["normal_a"]),
        ]:
            od = work / f"null_{lbl}"
            solvus.call_somatic(str(a_bam), str(ds["ref_fa"]), str(od), normal_bam=str(b_bam), region=reg, threads=threads)
            _, r_null = _read_vcf_records(od / "somatic.vcf.gz")
            null_counts[lbl] = sum(1 for r in r_null if r[6] == "PASS")
        rng_sc = np.random.default_rng(7)
        X_ref = rng_sc.poisson(1.5, size=(40, 400)).astype(np.float32)
        X_qry = rng_sc.poisson(1.5, size=(40, 400)).astype(np.float32)
        gchr = np.array([f"chr{(i // 40) + 1}" for i in range(400)])
        gpos = np.array([(i % 40) * 1_000_000 for i in range(400)], dtype=np.int64)
        sc = solvus.call_sc_cnv(X_qry, X_ref, gchr, gpos, threads=threads)
        null_counts["diploid_sccnv"] = int(np.sum(np.asarray(sc["cell_aneuploid"]))) + len(sc["calls"])
        checks["paired_and_sccnv_negative_controls"] = {
            **null_counts,
            "ok": all(v == 0 for v in null_counts.values()),
        }

        # 7. Input validation & symlink safety
        val_ok = {}
        # 7a. Corrupt BAM refused
        bad_bam = work / "corrupt.bam"
        bad_bam.write_text("not a bam", encoding="utf-8")
        try:
            solvus.call_somatic(str(bad_bam), str(ds["ref_fa"]), str(work / "o_bad"), threads=1)
            val_ok["corrupt_bam_refused"] = False
        except Exception:
            val_ok["corrupt_bam_refused"] = True
        # 7b. Symlink output refused
        sym_d = work / "sym_out"
        sym_d.mkdir()
        tgt = work / "target.txt"
        tgt.write_text("keep", encoding="utf-8")
        os.symlink(tgt, sym_d / "somatic.vcf.gz")
        try:
            solvus.call_somatic(str(ds["tumor_bam"]), str(ds["ref_fa"]), str(sym_d), normal_bam=str(ds["normal_a"]), region=reg, threads=1)
            val_ok["symlink_refused"] = False
        except Exception:
            val_ok["symlink_refused"] = (tgt.read_text(encoding="utf-8") == "keep")
        # 7c. NaN rejected in infer_cnv_ploidy & call_sc_cnv
        try:
            solvus.infer_cnv_ploidy(np.array([np.nan, 0.0, 0.1]), np.array([1e6, 1e6, 1e6]), np.array([0, 1, 2]), np.array([30, 30, 30]), np.array([15, 15, 15]))
            val_ok["ploidy_nan_rejected"] = False
        except ValueError:
            val_ok["ploidy_nan_rejected"] = True
        X_bad = X_qry.copy()
        X_bad[0, 0] = np.nan
        try:
            solvus.call_sc_cnv(X_bad, X_ref, gchr, gpos)
            val_ok["sccnv_nan_rejected"] = False
        except ValueError:
            val_ok["sccnv_nan_rejected"] = True
        checks["input_validation_and_safety"] = {**val_ok, "ok": all(val_ok.values())}

    elapsed = round(time.monotonic() - t0, 2)
    all_ok = all(bool(v["ok"]) for v in checks.values())
    report = {
        "solvus_version": getattr(solvus, "__version__", "unknown"),
        "have_htslib": bool(getattr(solvus._core, "HAVE_HTSLIB", False)),
        "have_openmp": bool(getattr(solvus._core, "HAVE_OPENMP", False)),
        "threads": threads,
        "elapsed_sec": elapsed,
        "all_ok": all_ok,
        "checks": checks,
    }
    if out_json is not None:
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"SOLVUS {report['solvus_version']} public verification ({elapsed:.1f}s) -> {'PASS' if all_ok else 'FAIL'}")
    for k, v in checks.items():
        summary = {kk: vv for kk, vv in v.items() if kk != "ok"}
        print(f"  [{'PASS' if v['ok'] else 'FAIL'}] {k:34s} {summary}")
    return report


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Self-contained public verification script for SOLVUS.")
    ap.add_argument("--threads", type=int, default=4, help="Worker threads (default: 4)")
    ap.add_argument("--out", type=Path, default=None, help="Optional JSON receipt path")
    args = ap.parse_args(argv)
    rep = run_suite(max(1, args.threads), args.out)
    return 0 if rep["all_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
