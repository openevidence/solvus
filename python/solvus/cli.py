"""Command-line interface for SOLVUS."""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np

from solvus._io import (
    CorruptInputError,
    InputMissingError,
    UnsafeOutputError,
    atomic_write_json,
    check_safe_output_path,
)
from solvus.ploidy import infer_cnv_ploidy
from solvus._pbx import PbxError, is_pbx_source
from solvus.sccnv import call_sc_cnv, call_sc_cnv_pbx
from solvus.somatic import call_somatic


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="solvus", description="SOLVUS joint somatic caller (zero tuning knobs)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_call = sub.add_parser("call", help="Call somatic SNVs/indels and CNV/ploidy from BAM")
    p_call.add_argument("--tumor", required=True)
    p_call.add_argument("--ref", required=True)
    p_call.add_argument("--out", required=True)
    p_call.add_argument("--normal", default=None)
    p_call.add_argument("--region", default=None)
    p_call.add_argument("--regions-bed", default=None)
    p_call.add_argument("--phased-vcf", default=None)
    p_call.add_argument("--germline-vcf", default=None)
    p_call.add_argument("--pon-vcf", default=None)
    p_call.add_argument("--threads", type=int, default=4)
    p_call.add_argument("--device", default="cpu")
    p_call.add_argument("--verbose", action="store_true")

    p_pl = sub.add_parser("ploidy", help="Infer joint purity/ploidy/WGD/CCF from NPZ panel")
    p_pl.add_argument("--input", required=True)
    p_pl.add_argument("--out", required=True)
    p_pl.add_argument("--threads", type=int, default=1)

    p_sc = sub.add_parser("sccnv", help="Call single-cell CNVs from NPZ or PBX (.pbx) count matrix")
    p_sc.add_argument("--input", required=True, help="Input .npz file, local .pbx file, or .pbx HTTP(S) URL")
    p_sc.add_argument("--out", required=True)
    p_sc.add_argument("--ref-pbx", default=None, help="Optional reference diploid .pbx file or URL")
    p_sc.add_argument("--ref-column", default=None, help="Cell metadata column in .pbx identifying reference cells (e.g. cell_type or cluster)")
    p_sc.add_argument("--ref-values", nargs="+", default=None, help="Reference cell label(s) inside --ref-column")
    p_sc.add_argument("--gene-coords", default=None, help="Optional TSV/BED mapping gene names/IDs to (chrom, start[, end]) when .pbx lacks gene/chrom")
    p_sc.add_argument("--threads", type=int, default=1)

    args = ap.parse_args(argv)
    try:
        if args.cmd == "call":
            call_somatic(
                args.tumor, args.ref, args.out,
                normal_bam=args.normal, region=args.region, regions_bed=args.regions_bed,
                phased_vcf=args.phased_vcf, germline_vcf=args.germline_vcf, pon_vcf=args.pon_vcf,
                threads=args.threads, device=args.device, verbose=args.verbose,
            )
            return 0
        if args.cmd == "ploidy":
            out_p = Path(args.out)
            check_safe_output_path(out_p)
            if not os.path.isfile(args.input):
                raise InputMissingError(f"Missing input NPZ: {args.input}")
            try:
                d = np.load(args.input, allow_pickle=False)
            except Exception as exc:
                raise CorruptInputError(str(exc)) from exc
            res = infer_cnv_ploidy(
                d["seg_lrr"], d["seg_weights"], d["snp_seg"], d["snp_dp_t"], d["snp_alt_t"],
                snp_ps=d["snp_ps"] if "snp_ps" in d else None,
                snp_phase=d["snp_phase"] if "snp_phase" in d else None,
                snv_seg=d["snv_seg"] if "snv_seg" in d else None,
                snv_dp_t=d["snv_dp_t"] if "snv_dp_t" in d else None,
                snv_alt_t=d["snv_alt_t"] if "snv_alt_t" in d else None,
                threads=args.threads,
            )
            ser = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in res.items()}
            atomic_write_json(out_p, ser)
            return 0
        if args.cmd == "sccnv":
            out_p = Path(args.out)
            check_safe_output_path(out_p)
            if is_pbx_source(args.input):
                if not args.input.startswith(("http://", "https://")) and not os.path.isfile(args.input):
                    raise InputMissingError(f"Missing input PBX: {args.input}")
                try:
                    res = call_sc_cnv_pbx(
                        args.input,
                        ref_source=args.ref_pbx,
                        ref_column=args.ref_column,
                        ref_values=args.ref_values,
                        gene_coords=args.gene_coords,
                        threads=args.threads,
                    )
                except PbxError as exc:
                    raise CorruptInputError(str(exc)) from exc
            else:
                if not os.path.isfile(args.input):
                    raise InputMissingError(f"Missing input NPZ: {args.input}")
                try:
                    d = np.load(args.input, allow_pickle=False)
                except Exception as exc:
                    raise CorruptInputError(str(exc)) from exc
                gpos = d["gene_pos"] if "gene_pos" in d else d["gene_mid"]
                res = call_sc_cnv(
                    d["X_query"], d["X_ref"], d["gene_chr"], gpos,
                    allele_chr=d["allele_chr"] if "allele_chr" in d else None,
                    allele_dp=d["allele_dp"] if "allele_dp" in d else None,
                    allele_alt=d["allele_alt"] if "allele_alt" in d else None,
                    ref_clusters=d["ref_clusters"] if "ref_clusters" in d else None,
                    threads=args.threads,
                )
            ser = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in res.items()}
            atomic_write_json(out_p, ser)
            return 0
        return 2
    except UnsafeOutputError as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 4
    except CorruptInputError as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 3
    except InputMissingError as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 2
    except Exception as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
