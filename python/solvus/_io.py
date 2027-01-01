"""Safe I/O, symlink refusal, atomic replace, input validation, VCF v4.3, and strict JSON."""
from __future__ import annotations

import gzip
import itertools
import json
import math
import os
import shutil
import subprocess
import tempfile
import zlib
from collections.abc import Iterable
from pathlib import Path
from typing import Any


class InputMissingError(FileNotFoundError):
    """Exit code 2: missing/unreadable input or invalid CLI arguments."""


class CorruptInputError(ValueError):
    """Exit code 3: corrupt or malformed BAM/FASTA/input."""


class InvalidListError(CorruptInputError):
    """Exit code 2: a germline, panel or phased VCF that is not one, or that names other contigs than the alignments do."""


class UnsafeOutputError(ValueError):
    """Exit code 4: unsafe output path (e.g. symlink target)."""


_GZIP_MAGIC = b"\x1f\x8b"
_CRAM_MAGIC = b"CRAM"


def is_cram_file(path: str) -> bool:
    """Return True if path has CRAM magic bytes or a .cram suffix."""
    try:
        with open(path, "rb") as f:
            head = f.read(4)
    except OSError:
        head = b""
    return head == _CRAM_MAGIC or path.lower().endswith(".cram")


def open_alignment_pysam(path: str, ref_fasta: str):
    """Open a BAM or CRAM file via pysam, binding ref_fasta for CRAM decoding."""
    import pysam

    if is_cram_file(path):
        return pysam.AlignmentFile(path, "rc", reference_filename=ref_fasta)
    return pysam.AlignmentFile(path, "rb")


def check_safe_output_path(path: Path) -> None:
    """Refuse existing symlink targets before opening or creating them."""
    if os.path.lexists(path) and os.path.islink(path):
        raise UnsafeOutputError(f"Refusing to write through symlink output path: {path}")


def check_safe_out_dir(out_dir: Path, names: tuple[str, ...]) -> None:
    if os.path.lexists(out_dir) and os.path.islink(out_dir) and not os.path.isdir(out_dir):
        raise UnsafeOutputError(f"Output directory is a broken/file symlink: {out_dir}")
    if os.path.lexists(out_dir) and not os.path.isdir(out_dir):
        raise InputMissingError(f"The output folder is a file: {out_dir}")
    if os.path.isdir(out_dir):
        for nm in names:
            check_safe_output_path(out_dir / nm)


def sanitize_json(obj: Any) -> tuple[Any, int, int]:
    """Recursively replace non-finite floats with 0.0 and count (nan, inf)."""
    if isinstance(obj, float):
        if math.isnan(obj):
            return 0.0, 1, 0
        if math.isinf(obj):
            return 0.0, 0, 1
        return obj, 0, 0
    if isinstance(obj, dict):
        out = {}
        nn, ni = 0, 0
        for k, v in obj.items():
            sv, a, b = sanitize_json(v)
            out[str(k)] = sv
            nn += a
            ni += b
        return out, nn, ni
    if isinstance(obj, (list, tuple)):
        out_l = []
        nn, ni = 0, 0
        for v in obj:
            sv, a, b = sanitize_json(v)
            out_l.append(sv)
            nn += a
            ni += b
        return out_l, nn, ni
    return obj, 0, 0


def atomic_write_bytes(path: Path, data: bytes) -> None:
    check_safe_output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    check_safe_output_path(path)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        check_safe_output_path(path)
        os.replace(tmp_name, path)
    except Exception:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    clean, _, _ = sanitize_json(payload)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False) + "\n"
    atomic_write_bytes(path, text.encode("utf-8"))


_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def require_complete(path: str, label: str, error: type[CorruptInputError] = CorruptInputError) -> None:
    """Refuse a blocked-gzip file that lacks its closing empty block: a copy that broke off reads as if the data ended there."""
    with open(path, "rb") as f:
        head = f.read(18)
        if head[:4] != b"\x1f\x8b\x08\x04" or head[12:14] != b"BC":
            return
        f.seek(0, os.SEEK_END)
        size = f.tell()
        f.seek(max(0, size - len(_BGZF_EOF)))
        if f.read() != _BGZF_EOF:
            raise error(f"Truncated {label} (its closing BGZF block is missing): {path}")


def _indexed_contigs(path: str) -> list[str] | None:
    """The contigs with records, as the tabix index next to the file has them; None without an index that can be read."""
    for suffix, magic, at in ((".tbi", b"TBI\x01", 32), (".csi", b"CSI\x01", 40)):
        if not os.path.isfile(path + suffix):
            continue
        try:
            with gzip.open(path + suffix, "rb") as f:
                head = f.read(at + 4)
                if head[:4] == magic and len(head) == at + 4:
                    return [x.decode() for x in f.read(int.from_bytes(head[at:], "little")).split(b"\0") if x]
        except (OSError, EOFError, UnicodeDecodeError):
            pass
    return None


def require_shared_contigs(path: str, label: str, contigs: Iterable[str]) -> None:
    """Refuse, before any alignment is read, a file that is not a VCF, that is broken off, or that names none of the
    alignments' contigs ("1" for "chr1"): it would match nothing, and say so nowhere."""
    known = set(contigs)
    declared: list[str] = []
    named = ""
    otherwise = False  # whether the file writes a contig of the alignments with "chr" where they do not, or without
    recorded = _indexed_contigs(path)
    with open(path, "rb") as f:
        head = f.read(18)
    packed = head[:2] == _GZIP_MAGIC
    try:
        with (gzip.open if packed else open)(path, "rt", encoding="utf-8", errors="replace") as f:
            first, titled = "", False
            for line in f:
                if line.startswith("##contig=<"):
                    declared += [x[3:] for x in line[10:].rstrip(">\n").split(",") if x.startswith("ID=")]
                titled = titled or line.startswith("#CHROM\tPOS\t")
                if line.strip() and not line.startswith("#"):
                    first = line
                    break
            columns = first.split("\t")
            if not titled or (first and (len(columns) < 8 or not columns[1].isdigit())):
                raise InvalidListError(f"Not a VCF ({'its first record is malformed' if titled else 'it has no #CHROM line'}): {label} {path}")
            in_header = bool(known.intersection(declared))
            # Without an index, records are read until one settles it
            for contig in recorded or (x.split("\t", 1)[0] for x in itertools.chain([first], f) if x.strip()):
                if contig in known:
                    named = ""
                    break
                named = named or contig
                if (contig[3:] if contig.startswith("chr") else "chr" + contig) in known:
                    named, otherwise = contig, True
                    break
                if in_header and not recorded:
                    break
            else:
                named = named or next(iter(declared), "")
            if packed and head[12:14] != b"BC":  # plain gzip does not say at its end that it is whole
                while f.read(1 << 20):
                    pass
    except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
        raise InvalidListError(f"Truncated or corrupt {label}: {path} ({exc})") from exc
    if named and (otherwise or not in_header):
        raise InvalidListError(f"No contig of {label} is in the alignments ({named!r} there, {next(iter(contigs), '')!r} here): {path}")


def validate_bam_and_fasta(
    tumor_bam: str,
    ref_fasta: str,
    normal_bam: str | None = None,
) -> list[tuple[str, int]]:
    """Validate BAM/FASTA existence, magic bytes, index, and headers before writing outputs."""
    from solvus import _core

    for label, p in [("tumor_bam", tumor_bam), ("ref_fasta", ref_fasta)] + (
        [("normal_bam", normal_bam)] if normal_bam is not None else []
    ):
        if not p or not os.path.isfile(p):
            raise InputMissingError(f"Missing {label}: {p}")
        if not os.access(p, os.R_OK):
            raise InputMissingError(f"Unreadable {label}: {p}")

    # Check FASTA index
    with open(ref_fasta, "rb") as f:
        wanted = [".fai", ".gzi"] if f.read(2) == _GZIP_MAGIC else [".fai"]
    absent = [x for x in wanted if not os.path.isfile(ref_fasta + x)]
    if absent:  # htslib would write it next to the reference, or fail where that folder is read-only
        raise InputMissingError(f"Missing FASTA index ({' and '.join(absent)}) for {ref_fasta}; make it with: samtools faidx {ref_fasta}")

    # Quick BAM/CRAM magic check (BGZF starts with gzip header; CRAM starts with b"CRAM")
    for label, p in [("tumor_bam", tumor_bam)] + ([("normal_bam", normal_bam)] if normal_bam else []):
        with open(p, "rb") as f:
            head = f.read(4)
        if len(head) < 4:
            raise CorruptInputError(f"Truncated {label}: {p}")
        p_low = p.lower()
        if p_low.endswith(".bam") and head[:2] != _GZIP_MAGIC:
            raise CorruptInputError(f"Invalid BAM header magic in {label}: {p}")
        if p_low.endswith(".cram") and head != _CRAM_MAGIC:
            raise CorruptInputError(f"Invalid CRAM header magic in {label}: {p}")
        require_complete(p, label)

    for label, p in [("tumor_bam", tumor_bam)] + ([("normal_bam", normal_bam)] if normal_bam else []):
        p_low = p.lower()
        if is_cram_file(p):
            cands = (
                p + ".crai",
                (p[:-5] + ".crai") if p_low.endswith(".cram") else "",
            )
            if not any(os.path.isfile(cand) for cand in cands if cand):
                raise InputMissingError(f"Missing CRAM index (.crai) for {label}: {p}")
        else:
            cands = (
                p + ".bai",
                p + ".csi",
                (p[:-4] + ".bai") if p_low.endswith(".bam") else "",
                (p[:-4] + ".csi") if p_low.endswith(".bam") else "",
            )
            if not any(os.path.isfile(cand) for cand in cands if cand):
                raise InputMissingError(f"Missing BAM index (.bai/.csi) for {label}: {p}")

    if getattr(_core, "HAVE_HTSLIB", False):
        try:
            contigs = _core.validate_inputs(tumor_bam, normal_bam or "", ref_fasta)
        except Exception as exc:
            msg = str(exc)
            if "missing" in msg.lower() or "index" in msg.lower() or "cannot open" in msg.lower():
                raise InputMissingError(msg) from exc
            raise CorruptInputError(msg) from exc
        return [(str(c), int(l)) for c, l in contigs]

    import pysam

    try:
        with pysam.FastaFile(ref_fasta) as _:
            pass
        with open_alignment_pysam(tumor_bam, ref_fasta) as tf:
            if not tf.has_index():
                kind = "CRAM" if is_cram_file(tumor_bam) else "BAM"
                raise InputMissingError(f"Missing {kind} index for {tumor_bam}")
            contigs = [(str(c), int(l)) for c, l in zip(tf.references, tf.lengths)]
        if normal_bam:
            with open_alignment_pysam(normal_bam, ref_fasta) as nf:
                if not nf.has_index():
                    kind = "CRAM" if is_cram_file(normal_bam) else "BAM"
                    raise InputMissingError(f"Missing {kind} index for {normal_bam}")
    except (InputMissingError, CorruptInputError):
        raise
    except Exception as exc:
        raise CorruptInputError(str(exc)) from exc
    return contigs


def write_vcf_gz_atomic(out_dir: Path, vcf_text: str, *, threads: int = 4) -> Path:
    """Atomically write BGZF-compressed somatic.vcf.gz and its tabix (.tbi/.csi) index."""
    vcf_gz = out_dir / "somatic.vcf.gz"
    vcf_tbi = out_dir / "somatic.vcf.gz.tbi"
    vcf_csi = out_dir / "somatic.vcf.gz.csi"
    check_safe_output_path(vcf_gz)
    check_safe_output_path(vcf_tbi)
    check_safe_output_path(vcf_csi)
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_bytes = vcf_text.encode("utf-8")

    # 1. Preferred path: SOLVUS's linked libhts multi-threaded BGZF + native tbx_index_build3 (zero CLI dependency!)
    from . import _core
    native_writer = getattr(_core, "write_bgzf_vcf_and_index", None)
    if native_writer is not None:
        fd_tmp, tmp_gz = tempfile.mkstemp(prefix=".somatic.vcf.gz.", suffix=".tmp", dir=str(out_dir))
        os.close(fd_tmp)
        tmp_tbi = f"{tmp_gz}.tbi"
        tmp_csi = f"{tmp_gz}.csi"
        try:
            idx_ext = native_writer(raw_bytes, tmp_gz, max(1, int(threads)))
            check_safe_output_path(vcf_gz)
            check_safe_output_path(vcf_tbi)
            check_safe_output_path(vcf_csi)
            if idx_ext == ".csi":
                if not os.path.isfile(tmp_csi):
                    raise RuntimeError("Native libhts CSI index was not created")
                os.replace(tmp_gz, vcf_gz)
                os.replace(tmp_csi, vcf_csi)
                if os.path.lexists(vcf_tbi):
                    os.unlink(vcf_tbi)
            else:
                if not os.path.isfile(tmp_tbi):
                    raise RuntimeError("Native libhts tabix index was not created")
                os.replace(tmp_gz, vcf_gz)
                os.replace(tmp_tbi, vcf_tbi)
                if os.path.lexists(vcf_csi):
                    os.unlink(vcf_csi)
            return vcf_gz
        except Exception:
            for p in (tmp_gz, tmp_tbi, tmp_csi):
                try:
                    os.unlink(p)
                except OSError:
                    pass
            raise

    # 2. Fallback for no-htslib builds: pysam.tabix_compress/index or bgzip+tabix CLI (NEVER silent plain gzip!)
    bgzip_bin = shutil.which("bgzip")
    tabix_bin = shutil.which("tabix")
    fd_tmp, tmp_gz = tempfile.mkstemp(prefix=".somatic.vcf.gz.", suffix=".tmp", dir=str(out_dir))
    os.close(fd_tmp)
    tmp_tbi = f"{tmp_gz}.tbi"
    try:
        if bgzip_bin and tabix_bin:
            proc = subprocess.run(
                [bgzip_bin, "-c", "-@", str(max(1, min(8, int(threads))))],
                input=raw_bytes,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=True,
            )
            with open(tmp_gz, "wb") as f:
                f.write(proc.stdout)
                f.flush()
                os.fsync(f.fileno())
            subprocess.run([tabix_bin, "-f", "-p", "vcf", str(tmp_gz)], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=True)
        else:
            try:
                import pysam
            except ImportError as exc:
                raise RuntimeError(
                    "Writing BGZF-compressed indexed VCF requires SOLVUS linked with htslib, "
                    "pysam, or bgzip+tabix on PATH."
                ) from exc
            tmp_raw = f"{tmp_gz}.raw"
            try:
                with open(tmp_raw, "wb") as f:
                    f.write(raw_bytes)
                pysam.tabix_compress(tmp_raw, tmp_gz, force=True)
                pysam.tabix_index(tmp_gz, preset="vcf", force=True)
            finally:
                try:
                    os.unlink(tmp_raw)
                except OSError:
                    pass
        check_safe_output_path(vcf_gz)
        check_safe_output_path(vcf_tbi)
        os.replace(tmp_gz, vcf_gz)
        if not os.path.isfile(tmp_tbi):
            raise RuntimeError("Tabix index was not created for somatic.vcf.gz")
        os.replace(tmp_tbi, vcf_tbi)
        return vcf_gz
    except Exception:
        for p in (tmp_gz, tmp_tbi):
            try:
                os.unlink(p)
            except OSError:
                pass
        raise


def _genotype(ref: int, alt: int, least_het: float) -> str:
    """Diploid genotype that the counts of molecules show. One stray molecule makes no allele."""
    if ref + alt == 0:
        return "./."
    share = alt / (ref + alt)
    if alt >= 4 and share >= 0.85:
        return "1/1"
    return "0/1" if alt >= 2 and share >= least_het else "0/0"


def build_vcf_v43(
    contigs: list[tuple[str, int]],
    records: list[dict[str, Any]],
    *,
    tumor_sample: str = "TUMOR",
    normal_sample: str | None = None,
) -> str:
    """Format deterministic 10/11-column VCF v4.3 text with standard FORMAT (GT:AD:AF:DP) and sample columns."""
    from . import __version__
    t_sm = (tumor_sample or "TUMOR").strip() or "TUMOR"
    n_sm = None if normal_sample is None else ((normal_sample or "NORMAL").strip() or "NORMAL")
    if n_sm is not None and n_sm == t_sm:
        t_sm = f"{t_sm}_TUMOR"
        n_sm = f"{n_sm}_NORMAL"
    lines = [
        "##fileformat=VCFv4.3",
        f"##source=SOLVUSv{__version__}",
    ]
    for cname, clen in contigs:
        lines.append(f"##contig=<ID={cname},length={clen}>")
    lines.extend([
        '##FILTER=<ID=PASS,Description="High-posterior somatic variant">',
        '##FILTER=<ID=LOW_EV,Description="Insufficient somatic evidence">',
        '##FILTER=<ID=GERMLINE,Description="Consistent with germline variant">',
        '##FILTER=<ID=ARTIFACT_ORIENT,Description="Orientation-biased strand damage artifact">',
        '##FILTER=<ID=ARTIFACT_STRAND,Description="Strand-biased alignment or sequencing artifact">',
        '##FILTER=<ID=ARTIFACT_END,Description="Read-end proximity artifact">',
        '##FILTER=<ID=ARTIFACT_CLIP,Description="Soft-clip adjacent alignment artifact">',
        '##FILTER=<ID=ARTIFACT_MAPQ,Description="Mapping quality or excess mismatch artifact">',
        '##FILTER=<ID=ARTIFACT_BQ,Description="Low base quality artifact">',
        '##FILTER=<ID=ARTIFACT_DUP,Description="Single-strand discordant or duplex artifact">',
        '##FILTER=<ID=ARTIFACT_MULTI,Description="Multiallelic noise locus">',
        '##FILTER=<ID=ARTIFACT_SHARED,Description="Shared tumor/normal systematic artifact">',
        '##FILTER=<ID=ARTIFACT_SPLICED,Description="Molecules without an intron, as copies of messenger RNA are">',
        '##INFO=<ID=VAF,Number=1,Type=Float,Description="Tumor variant allele fraction">',
        '##INFO=<ID=DP,Number=1,Type=Integer,Description="Tumor collapsed total depth">',
        '##INFO=<ID=AD,Number=R,Type=Integer,Description="Tumor collapsed allele depths (ref,alt)">',
        '##INFO=<ID=NDP,Number=1,Type=Integer,Description="Normal collapsed total depth">',
        '##INFO=<ID=NAD,Number=1,Type=Integer,Description="Normal collapsed alt depth">',
        '##INFO=<ID=LOGBF,Number=1,Type=Float,Description="Log Bayes factor (somatic vs non-somatic)">',
        '##INFO=<ID=POST,Number=1,Type=Float,Description="Posterior probability somatic">',
        '##INFO=<ID=CCF,Number=1,Type=Float,Description="Estimated cancer cell fraction (. where no purity was found)">',
        '##INFO=<ID=MULT,Number=1,Type=Integer,Description="Estimated integer copy multiplicity (. where no purity was found)">',
        '##INFO=<ID=F1R2,Number=1,Type=Integer,Description="Single-strand F1R2 alt molecule count">',
        '##INFO=<ID=F2R1,Number=1,Type=Integer,Description="Single-strand F2R1 alt molecule count">',
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Tandem duplication">',
        '##ALT=<ID=INV,Description="Inversion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variant">',
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">',
        '##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">',
        '##INFO=<ID=STRAND,Number=2,Type=Integer,Description="Single-strand alt counts (fwd,rev)">',
        '##INFO=<ID=DUPLEX,Number=1,Type=Integer,Description="Duplex-confirmed alt molecule count">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction of the alternate allele">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{t_sm}" + (f"\t{n_sm}" if n_sm is not None else ""),
    ])
    for r in records:
        post = max(0.0, min(1.0, float(r["post"])))
        qual_val = min(999.0, -10.0 * math.log10(max(1e-100, 1.0 - post))) if post < 1.0 else 999.0
        dp = int(r["dp"])
        t_ref = int(r["t_ref"])
        t_alt = int(r["t_alt"])
        vaf = float(r["vaf"])
        ndp = int(r["ndp"])
        nad = int(r["nad"])
        ccf = "." if r["ccf"] is None else f"{r['ccf']:.4f}"
        mult = "." if r["mult"] is None else int(r["mult"])
        sv_prefix = ""
        if r.get("svtype") == "BND":
            mate_s = f";MATEID={r['mate_id']}" if r.get("mate_id") else ""
            sv_prefix = f"SVTYPE=BND{mate_s};"
        elif r.get("svtype"):
            sv_prefix = f"SVTYPE={r['svtype']};END={int(r['end1'])};SVLEN={int(r['svlen'])};"
        info = (
            f"{sv_prefix}VAF={vaf:.6f};DP={dp};AD={t_ref},{t_alt};"
            f"NDP={ndp};NAD={nad};LOGBF={r['log_bf']:.4f};POST={post:.6f};"
            f"CCF={ccf};MULT={mult};F1R2={int(r['f1r2'])};F2R1={int(r['f2r1'])};"
            f"STRAND={int(r['fwd'])},{int(r['rev'])};DUPLEX={int(r['duplex'])}"
        )
        rec_id = r.get("id", ".") or "."
        # A somatic allele is there at any share; what was filtered as an artifact is not
        t_gt = "0/0" if r["filter"] not in ("PASS", "GERMLINE") else "1/1" if t_alt >= 4 and vaf >= 0.85 else "0/1"
        t_col = f"{t_gt}:{t_ref},{t_alt}:{vaf:.4f}:{dp}"
        if n_sm is not None:
            n_ref = max(0, ndp - nad)
            n_af = (nad / ndp) if ndp > 0 else 0.0
            n_col = f"{_genotype(n_ref, nad, 0.15)}:{n_ref},{nad}:{n_af:.4f}:{ndp}"
            lines.append(
                f"{r['chrom']}\t{int(r['pos1'])}\t{rec_id}\t{r['ref']}\t{r['alt']}\t{qual_val:.1f}\t{r['filter']}\t{info}\tGT:AD:AF:DP\t{t_col}\t{n_col}"
            )
        else:
            lines.append(
                f"{r['chrom']}\t{int(r['pos1'])}\t{rec_id}\t{r['ref']}\t{r['alt']}\t{qual_val:.1f}\t{r['filter']}\t{info}\tGT:AD:AF:DP\t{t_col}"
            )
    return "\n".join(lines) + "\n"
