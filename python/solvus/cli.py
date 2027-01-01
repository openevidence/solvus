"""Command-line interface for SOLVUS."""
from __future__ import annotations

import argparse
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np

from solvus import __version__
from solvus._io import (
    CorruptInputError,
    InputMissingError,
    InvalidListError,
    UnsafeOutputError,
    atomic_write_json,
    check_safe_output_path,
    sanitize_json,
)
from solvus.ploidy import infer_cnv_ploidy
from solvus._pbx import PbxError, is_pbx_source
from solvus.sccnv import call_sc_cnv, call_sc_cnv_pbx
from solvus.somatic import call_somatic


def _count(text: str) -> int:
    try:
        n = int(text)
    except ValueError:
        n = 0
    if n < 1:
        raise argparse.ArgumentTypeError(f"must be a whole number of 1 or more, not {text!r}")
    return n


def _folder(text: str) -> str:
    if text == "-":
        raise argparse.ArgumentTypeError("'call' writes several files and needs a folder, not standard output")
    return text


def _write_json(out: str, result: dict) -> None:
    ser = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in result.items()}
    if out == "-":
        clean, _, _ = sanitize_json(ser)
        print(json.dumps(clean, indent=2, allow_nan=False))
    else:
        atomic_write_json(Path(out), ser)


def _check_file_out(out: str) -> None:
    if out != "-":
        check_safe_output_path(Path(out))
        if os.path.isdir(out):
            raise InputMissingError(f"The output file is a folder: {out}")


def _parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="solvus", description="SOLVUS joint somatic caller (zero tuning knobs)")
    ap.add_argument("--version", action="version", version=f"solvus {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    threads = {"type": _count, "metavar": "N"}

    p = sub.add_parser("call", help="Call somatic SNVs, indels, structural variants, copy number and ploidy from BAM or CRAM")
    p.add_argument("--tumor", required=True, metavar="BAM", help="tumour alignments, sorted and indexed (BAM or CRAM)")
    p.add_argument("--normal", default=None, metavar="BAM", help="alignments of the same person's normal; strongly recommended (without: experimental)")
    p.add_argument("--ref", required=True, metavar="FASTA", help="reference the reads were aligned to, with its .fai (and .gzi if compressed)")
    p.add_argument("-o", "--out", required=True, type=_folder, metavar="DIR", help="folder for somatic.vcf.gz, its index, segments.tsv and summary.json")
    p.add_argument("--region", default=None, metavar="CHR[:FROM-TO]", help="call only here, for example chr20 or chr20:1-15000000")
    p.add_argument("--regions-bed", default=None, metavar="BED", help="call only in these intervals, such as an exome's targets (.bed or .bed.gz)")
    p.add_argument("--germline-vcf", default=None, metavar="VCF", help="known germline variants with INFO/AF, or AC and AN, such as gnomAD")
    p.add_argument("--pon-vcf", default=None, metavar="VCF", help="panel of normals: alleles listed here are filtered")
    p.add_argument("--phased-vcf", default=None, metavar="VCF", help="phased heterozygous variants of the normal (GT and PS), for copy number")
    p.add_argument("--threads", default=4, help="threads to use (default: 4); their number changes no result", **threads)
    p.add_argument("--device", default="cpu", help="kept for older scripts: SOLVUS runs on the CPU")
    p.add_argument("--verbose", action="store_true", help="report progress on standard error")

    p = sub.add_parser("ploidy", help="Infer purity, ploidy, genome doubling and subclones from segments in an .npz file")
    p.add_argument("--input", required=True, metavar="NPZ", help="arrays seg_lrr, seg_weights, snp_seg, snp_dp_t, snp_alt_t; optional snp_ps, snp_phase, snv_seg, snv_dp_t, snv_alt_t")
    p.add_argument("-o", "--out", required=True, metavar="JSON", help="result file, or - for standard output")
    p.add_argument("--threads", default=1, help="threads to use (default: 1)", **threads)

    p = sub.add_parser("sccnv", help="Call copy number of single cells from a count matrix (.npz or .pbx)")
    p.add_argument("--input", required=True, metavar="FILE", help=".npz file, .pbx file, or address of a .pbx file")
    p.add_argument("-o", "--out", required=True, metavar="JSON", help="result file, or - for standard output")
    p.add_argument("--ref-pbx", default=None, metavar="FILE", help="diploid reference cells, as a .pbx file or address")
    p.add_argument("--ref-column", default=None, metavar="NAME", help="column of the .pbx cell table that marks reference cells, such as cell_type")
    p.add_argument("--ref-values", nargs="+", default=None, metavar="VALUE", help="values of --ref-column that mean a reference cell")
    p.add_argument("--gene-coords", default=None, metavar="TSV", help="gene names with chromosome and start, where the .pbx has none")
    p.add_argument("--threads", default=1, help="threads to use (default: 1)", **threads)
    return ap


def main(argv: list[str] | None = None) -> int:
    ap = _parser()
    args = ap.parse_args(argv)
    try:
        if args.cmd == "call":
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)  # each is printed once, by call_somatic itself
                call_somatic(
                    args.tumor, args.ref, args.out,
                    normal_bam=args.normal, region=args.region, regions_bed=args.regions_bed,
                    phased_vcf=args.phased_vcf, germline_vcf=args.germline_vcf, pon_vcf=args.pon_vcf,
                    threads=args.threads, device=args.device, verbose=args.verbose,
                )
            return 0
        if args.cmd == "ploidy":
            _check_file_out(args.out)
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
            _write_json(args.out, res)
            return 0
        if args.cmd == "sccnv":
            _check_file_out(args.out)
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
            _write_json(args.out, res)
            return 0
        return 2
    except UnsafeOutputError as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 4
    except (InvalidListError, InputMissingError) as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 2
    except CorruptInputError as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"solvus: {exc}", file=sys.stderr)
        return 3


if __name__ == "__main__":
    raise SystemExit(main())
