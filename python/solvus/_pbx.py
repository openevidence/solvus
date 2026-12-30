"""Zero-dependency reference reader for PBX v1 (.pbx) cell files.

Implements the exact PBX1 v1 binary specification using only Python's standard
library (`zlib`, `struct`, `json`, `base64`, `urllib.request`) plus `numpy`
(with optional `scipy.sparse`, `anndata`/`pandas`, and `zstandard`/`compression.zstd`
when available).

Key guarantees:
- Works identically on local paths (`str | os.PathLike`) and HTTP(S) Range URLs.
- Verifies header, directory, and block CRC-32 checksums on every read.
- Streams cell chunks natively via Zstandard (`compression.zstd` on Python 3.14+
  or `zstandard`) when installed, and transparently falls back to deflate-raw
  gene shards (pure stdlib `zlib`, zero extra dependencies) for bit-identical counts.
- Safe to vendor directly into any package as `_pbx.py` (no new mandatory deps,
  zero external portal coupling).
"""
from __future__ import annotations

import base64
import json
import math
import os
import struct
import urllib.request
import zlib
from pathlib import Path
from typing import Any, Iterator

import numpy as np

MAGIC = b"PBX1\x00\x00\x00\x00"
VERSION = 1
HEADER = struct.Struct("<8sHHIQIIIIIIQII")
HEADER_LENGTH = 64
CODEC_NONE, CODEC_ZSTD, CODEC_DEFLATE = 0, 1, 2
ESCAPE = 255
FRONT_READ = 256 * 1024

DTYPES = {
    "f32": "<f4", "f64": "<f8", "u8": "|u1", "i8": "|i1",
    "u16": "<u2", "u32": "<u4", "i32": "<i4",
}


_EXCLUDED_BASE_NAMES = frozenset({
    "pseudotime", "flow", "branch", "fates",
    "fate_entropy", "cyclic_phase", "growth_rate",
})
_EXCLUDED_CELL_BLOCKS = frozenset({f"cell/{k}" for k in _EXCLUDED_BASE_NAMES} | _EXCLUDED_BASE_NAMES)


class PbxError(ValueError):
    """Raised when a .pbx file is invalid, truncated, or fails CRC-32 verification."""


def is_pbx_source(obj: Any) -> bool:
    """Return True when `obj` is a `.pbx` file path, `.pbx` HTTP(S) URL, or has PBX1 magic."""
    if isinstance(obj, PbxReader):
        return True
    if isinstance(obj, (str, os.PathLike)):
        s = os.fspath(obj)
        low = s.split("?", 1)[0].lower()
        if low.endswith(".pbx"):
            return True
        if not low.startswith(("http://", "https://")) and os.path.isfile(s):
            try:
                with open(s, "rb") as fh:
                    return fh.read(8) == MAGIC
            except OSError:
                return False
    return False


def _has_zstd() -> bool:
    try:
        from compression import zstd as _  # noqa: F401
        return True
    except Exception:
        pass
    try:
        import zstandard as _  # noqa: F401
        return True
    except Exception:
        return False


def _strict_int(val: Any, label: str) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise PbxError(f"PBX field {label} must be an integer, got {type(val).__name__}")
    return int(val)


def _decompress(data: bytes, codec: int, raw_size: int) -> bytes:
    raw_size = _strict_int(raw_size, "raw_size")
    if raw_size < 0:
        raise PbxError(f"Negative PBX raw_size: {raw_size}")
    if codec == CODEC_NONE:
        if len(data) != raw_size:
            raise PbxError(f"Unpacked block length {len(data)} != directory size {raw_size}")
        return bytes(data)
    if codec == CODEC_DEFLATE:
        # RFC-1951 maximum deflate expansion is 1032x; reject impossible declared sizes before inflating.
        if raw_size > max(4096, len(data) * 1032 + 1032):
            raise PbxError(f"Declared deflate raw_size {raw_size} exceeds RFC-1951 bound for {len(data)} bytes")
        try:
            d = zlib.decompressobj(-15)
            out = d.decompress(data, raw_size + 1)
            if len(out) <= raw_size:
                out += d.flush()
            if len(out) > raw_size or d.unconsumed_tail or not d.eof:
                raise PbxError(f"Deflate stream overflow or incomplete stream (expected {raw_size} bytes)")
        except zlib.error as exc:
            raise PbxError(f"Corrupt deflate stream: {exc}") from exc
    elif codec == CODEC_ZSTD:
        out = None
        try:
            from compression import zstd as _py_zstd
            d = _py_zstd.ZstdDecompressor()
            out = d.decompress(data, max_length=raw_size + 1)
            if len(out) > raw_size or not d.eof:
                raise PbxError(f"Zstd stream overflow or incomplete stream (expected {raw_size} bytes)")
        except PbxError:
            raise
        except ImportError:
            pass
        except Exception as exc:
            raise PbxError(f"Corrupt zstd stream: {exc}") from exc
        if out is None:
            try:
                import zstandard
            except ImportError as exc:
                raise PbxError(
                    "Reading Zstandard-compressed .pbx cell chunks directly requires `zstandard` "
                    "(or Python 3.14 `compression.zstd`); install `zstandard` or use `read_counts()` "
                    "which falls back automatically to deflate-raw gene shards."
                ) from exc
            try:
                out = zstandard.ZstdDecompressor().decompress(data, max_output_size=raw_size)
            except Exception as exc:
                raise PbxError(f"Corrupt zstd stream: {exc}") from exc
    else:
        raise PbxError(f"Unsupported .pbx codec {codec}")
    if len(out) != raw_size:
        raise PbxError(f"Unpacked block length {len(out)} != directory size {raw_size}")
    return out


def _unshuffle(buf: np.ndarray, dtype: np.dtype) -> np.ndarray:
    w = dtype.itemsize
    if w == 1:
        return buf.view(dtype)
    n = buf.size // w
    if w == 2:
        return buf[:n].astype(np.uint16).__ior__(buf[n:].astype(np.uint16) << np.uint16(8)).view(dtype)
    return np.ascontiguousarray(buf.reshape(w, n).T).reshape(-1).view(dtype)


def _decode_array(raw: bytes, spec: dict[str, Any]) -> Any:
    at, size = int(spec["at"]), int(spec["bytes"])
    if at < 0 or size < 0 or at + size > len(raw):
        raise PbxError(f"{spec.get('name', '?')}: array slice [{at}:{at + size}] out of bounds for {len(raw)} bytes")
    if spec["dtype"] == "utf8":
        n = int(spec["shape"][0])
        if n < 0:
            raise PbxError(f"{spec['name']}: negative string count {n}")
        out = raw[at : at + size].decode("utf-8").split("\n") if n else []
        if len(out) != n:
            raise PbxError(f"{spec['name']}: decoded {len(out)} strings, expected {n}")
        return out
    if spec["dtype"] not in DTYPES:
        raise PbxError(f"{spec.get('name', '?')}: unsupported dtype {spec['dtype']!r}")
    dt = np.dtype(DTYPES[spec["dtype"]])
    shape = [int(d) for d in spec["shape"]]
    if any(d < 0 for d in shape):
        raise PbxError(f"{spec.get('name', '?')}: negative dimension in shape {shape}")
    expected = dt.itemsize * math.prod(shape)
    if size != expected:
        raise PbxError(f"{spec.get('name', '?')}: byte size {size} != expected {expected} for shape {shape}")
    buf = np.frombuffer(raw, np.uint8, size, at)
    arr = _unshuffle(buf, dt) if spec.get("filter") == "shuffle" else buf.view(dt)
    return arr.reshape(shape).copy()


def _decode_shard(
    raw: bytes, rows: int, nnz: int, width: int, lut: np.ndarray, max_index: int | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if rows < 0 or nnz < 0 or width not in (2, 4):
        raise PbxError(f"Invalid PBX shard dimensions: rows={rows}, nnz={nnz}, width={width}")
    b = np.frombuffer(raw, np.uint8)
    p = 4 * rows
    q = p + width * nnz
    if q + nnz > b.size:
        raise PbxError(f"Truncated PBX count shard: need >= {q + nnz} bytes, got {b.size}")
    sizes = _unshuffle(b[:p], np.dtype("<u4"))
    if int(np.sum(sizes, dtype=np.uint64)) != nnz:
        raise PbxError(f"PBX shard row-size sum {int(np.sum(sizes, dtype=np.uint64))} != nnz {nnz}")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    gaps = _unshuffle(b[p:q], dt)
    # PBX v1 stores unsigned modular delta gaps across rows; decode in exact width then validate decoded indices
    index = np.cumsum(gaps, dtype=dt)
    if max_index is not None and index.size and int(index.max()) >= max_index:
        raise PbxError(f"PBX shard index {int(index.max())} >= axis size {max_index}")
    codes = b[q : q + nnz]
    values = lut[codes].copy()
    esc_mask = codes == ESCAPE
    n_esc = int(np.count_nonzero(esc_mask))
    rem = b.size - (q + nnz)
    if rem != 4 * n_esc:
        raise PbxError(f"PBX shard escape payload size {rem} != expected {4 * n_esc}")
    if n_esc:
        values[esc_mask] = _unshuffle(b[q + nnz :], np.dtype("<f4"))
    return sizes, index, values


class _FileSource:
    def __init__(self, path: str | os.PathLike[str]):
        self.path = os.fspath(path)
        self._fh = open(self.path, "rb")
        self.actual_size = int(os.fstat(self._fh.fileno()).st_size)

    def read(self, offset: int, length: int) -> bytes:
        self._fh.seek(offset)
        return self._fh.read(length)

    def close(self) -> None:
        if not self._fh.closed:
            self._fh.close()


class _HttpRangeSource:
    def __init__(self, url: str, timeout: float = 60.0):
        self.url = url
        self.timeout = timeout

    def read(self, offset: int, length: int) -> bytes:
        if length <= 0:
            return b""
        req = urllib.request.Request(
            self.url,
            headers={"Range": f"bytes={offset}-{offset + length - 1}"},
        )
        with urllib.request.urlopen(req, timeout=self.timeout) as resp:
            return resp.read()

    def close(self) -> None:
        pass


class PbxReader:
    """Lightweight reader for PBX v1 (.pbx) files and HTTP(S) Range URLs."""

    def __init__(self, source: str | os.PathLike[str]):
        s = os.fspath(source)
        self.path = s
        self._source = _HttpRangeSource(s) if s.lower().startswith(("http://", "https://")) else _FileSource(s)
        try:
            self._front = self._source.read(0, FRONT_READ)
            if len(self._front) < HEADER_LENGTH or self._front[:8] != MAGIC:
                raise PbxError(f"Not a PBX v1 file: {s}")
            h = HEADER.unpack(self._front[:HEADER_LENGTH])
            if (zlib.crc32(self._front[: HEADER_LENGTH - 4]) & 0xFFFFFFFF) != h[13]:
                raise PbxError("PBX header CRC-32 mismatch")
            self.version, self.flags, self.n_cells, self.n_genes = int(h[1]), int(h[3]), int(h[4]), int(h[5])
            if self.version != VERSION:
                raise PbxError(f"Unsupported PBX version {self.version} (expected {VERSION})")
            dir_offset, dir_length, dir_raw, dir_crc = int(h[6]), int(h[7]), int(h[8]), int(h[9])
            self.data_offset, self.file_length, self.front_length = int(h[10]), int(h[11]), int(h[12])
            if self.n_cells < 0 or self.n_genes < 0 or self.n_cells > 0x7FFFFFFF or self.n_genes > 0x7FFFFFFF:
                raise PbxError(f"Hostile PBX dimensions: n_cells={self.n_cells}, n_genes={self.n_genes}")
            if self.file_length < HEADER_LENGTH or self.data_offset < HEADER_LENGTH or self.data_offset > self.file_length:
                raise PbxError(f"Invalid PBX offsets: data_offset={self.data_offset}, file_length={self.file_length}")
            if isinstance(self._source, _FileSource) and self.file_length > self._source.actual_size:
                raise PbxError(f"Declared PBX file_length {self.file_length} exceeds actual file size {self._source.actual_size}")
            if dir_offset < HEADER_LENGTH or dir_length < 0 or dir_offset + dir_length > self.file_length:
                raise PbxError(f"Invalid PBX directory bounds: [{dir_offset}:{dir_offset + dir_length}]")
            packed = self._fetch(dir_offset, dir_length)
            if (zlib.crc32(packed) & 0xFFFFFFFF) != dir_crc:
                raise PbxError("PBX directory CRC-32 mismatch")
            try:
                raw_dir = _decompress(packed, CODEC_DEFLATE, dir_raw)
                parsed = json.loads(raw_dir.decode("utf-8"))
            except PbxError:
                raise
            except (UnicodeDecodeError, json.JSONDecodeError, ValueError, TypeError) as exc:
                raise PbxError(f"Malformed PBX directory JSON: {exc}") from exc
            if not isinstance(parsed, dict):
                raise PbxError("PBX directory JSON must be an object")
            self.directory: dict[str, Any] = parsed
            raw_meta = self.directory.get("meta", {})
            if not isinstance(raw_meta, dict):
                raise PbxError("PBX directory meta must be an object")
            self.meta: dict[str, Any] = dict(raw_meta)
            for k_drop in _EXCLUDED_BASE_NAMES:
                self.meta.pop(k_drop, None)
            if isinstance(self.meta.get("tools"), dict):
                self.meta["tools"] = {
                    tk: tv for tk, tv in self.meta["tools"].items()
                    if str(tk).lower() not in _EXCLUDED_BASE_NAMES
                }
            raw_blocks = self.directory.get("blocks", [])
            if not isinstance(raw_blocks, list):
                raise PbxError("PBX directory blocks must be a list")
            self.blocks: dict[str, dict[str, Any]] = {}
            for b in raw_blocks:
                if not isinstance(b, dict) or not isinstance(b.get("name"), str):
                    raise PbxError("Malformed PBX block entry")
                if b["name"] not in _EXCLUDED_CELL_BLOCKS:
                    self.blocks[b["name"]] = b
            self._lut = np.zeros(256, np.float32)
            c = self.directory.get("counts")
            if c is not None:
                if not isinstance(c, dict):
                    raise PbxError("PBX counts entry must be an object")
                if c:
                    if "dictionary" not in c or not isinstance(c["dictionary"], str):
                        raise PbxError("PBX counts dictionary missing or not a string")
                    try:
                        dict_bytes = base64.b64decode(c["dictionary"], validate=True)
                    except Exception as exc:
                        raise PbxError(f"Malformed PBX counts dictionary base64: {exc}") from exc
                    if len(dict_bytes) % 4 != 0 or (len(dict_bytes) // 4) > 256:
                        raise PbxError(f"Invalid PBX counts dictionary byte length {len(dict_bytes)}")
                    d = np.frombuffer(dict_bytes, "<f4")
                    self._lut[: d.size] = d
        except PbxError:
            self.close()
            raise
        except (struct.error, KeyError, TypeError, ValueError, OverflowError) as exc:
            self.close()
            raise PbxError(f"Malformed PBX file: {exc}") from exc
        except Exception:
            self.close()
            raise

    def close(self) -> None:
        self._source.close()

    def __enter__(self) -> "PbxReader":
        return self

    def __exit__(self, *_: Any) -> None:
        self.close()

    def _fetch(self, offset: int, size: int) -> bytes:
        if offset < 0 or size < 0 or offset + size > self.file_length:
            raise PbxError(f"PBX read [{offset}:{offset + size}] out of bounds for file_length {self.file_length}")
        if offset + size <= len(self._front):
            return self._front[offset : offset + size]
        out = self._source.read(offset, size)
        if len(out) != size:
            raise PbxError(f"Truncated PBX read at {offset}: wanted {size} bytes, got {len(out)}")
        return out

    def _read_block(self, name: str) -> dict[str, Any]:
        b = self.blocks[name]
        packed = self._fetch(self.data_offset + int(b["offset"]), int(b["size"]))
        if (zlib.crc32(packed) & 0xFFFFFFFF) != int(b["crc"]):
            raise PbxError(f"CRC-32 mismatch on block {name!r}")
        raw = _decompress(packed, int(b["codec"]), int(b["raw"]))
        return {a["name"]: _decode_array(raw, a) for a in b["arrays"]}

    @property
    def cell_columns(self) -> list[str]:
        return [n[5:] for n in self.blocks if n.startswith("cell/")]

    @property
    def gene_columns(self) -> list[str]:
        return [n[5:] for n in self.blocks if n.startswith("gene/")]

    def gene_column(self, name: str) -> Any:
        b = self.blocks[f"gene/{name}"]
        arr = next(iter(self._read_block(b["name"]).values()))
        n_rows = len(arr) if isinstance(arr, list) else int(arr.shape[0])
        if n_rows != self.n_genes:
            raise PbxError(f"gene/{name}: length {n_rows} != n_genes {self.n_genes}")
        if "categories" in b:
            cats = np.asarray(b["categories"], dtype=object)
            if isinstance(arr, np.ndarray) and arr.size and (int(arr.min()) < 0 or int(arr.max()) >= cats.size):
                raise PbxError(f"gene/{name}: category code out of bounds for {cats.size} categories")
            return cats[arr]
        return arr

    def gene_names(self) -> list[str]:
        if "gene/name" in self.blocks:
            return list(next(iter(self._read_block("gene/name").values())))
        return [f"gene_{i}" for i in range(self.n_genes)]

    def gene_ids(self) -> list[str]:
        if "gene/id" in self.blocks:
            return list(next(iter(self._read_block("gene/id").values())))
        return self.gene_names()

    def barcodes(self) -> list[str]:
        if "cell/barcode" in self.blocks:
            return list(next(iter(self._read_block("cell/barcode").values())))
        return [str(i) for i in range(self.n_cells)]

    def xy(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/xy").values())) if "cell/xy" in self.blocks else None

    def spatial(self) -> np.ndarray | None:
        return next(iter(self._read_block("cell/spatial").values())) if "cell/spatial" in self.blocks else None

    def latent(self) -> np.ndarray | None:
        return next(iter(self._read_block("latent").values())) if "latent" in self.blocks else None

    def cell_column(self, name: str) -> Any:
        b = self.blocks[f"cell/{name}"]
        arr = next(iter(self._read_block(b["name"]).values()))
        n_rows = len(arr) if isinstance(arr, list) else int(arr.shape[0])
        if n_rows != self.n_cells:
            raise PbxError(f"cell/{name}: length {n_rows} != n_cells {self.n_cells}")
        if "categories" in b:
            cats = np.asarray(b["categories"], dtype=object)
            if isinstance(arr, np.ndarray) and arr.size and (int(arr.min()) < 0 or int(arr.max()) >= cats.size):
                raise PbxError(f"cell/{name}: category code out of bounds for {cats.size} categories")
            return cats[arr]
        return arr

    def iter_cell_chunks(self) -> Iterator[tuple[int, int, np.ndarray, np.ndarray, np.ndarray]]:
        """Yield `(row_start, row_end, indptr, indices, data)` CSR chunks over cells."""
        c = self.directory.get("counts")
        if not c or "cells" not in c:
            return
        t = c["cells"]
        starts = t["start"]
        width = int(t["index_width"])
        codec = int(t["codec"])
        for i in range(len(starts) - 1):
            a, b = int(starts[i]), int(starts[i + 1])
            packed = self._fetch(self.data_offset + int(t["offset"][i]), int(t["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on cell chunk {i}")
            raw = _decompress(packed, codec, int(t["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t["values"][i]), width, self._lut, max_index=self.n_genes)
            indptr = np.empty(b - a + 1, dtype=np.int64)
            indptr[0] = 0
            np.cumsum(sizes, dtype=np.int64, out=indptr[1:])
            yield a, b, indptr, idx.astype(np.int32, copy=False), vals

    def read_counts_csr(self, *, force_gene_fallback: bool = False):
        """Return full `(n_cells, n_genes)` float32 `scipy.sparse.csr_matrix`."""
        from scipy import sparse

        c = self.directory.get("counts")
        if not c:
            return sparse.csr_matrix((self.n_cells, self.n_genes), dtype=np.float32)

        if not isinstance(c, dict):
            raise PbxError("PBX counts directory entry must be an object")
        t_cells = c.get("cells")
        if t_cells is not None and not isinstance(t_cells, dict):
            raise PbxError("PBX cells table must be an object")
        cells_codec = _strict_int(t_cells["codec"], "cells.codec") if (isinstance(t_cells, dict) and "codec" in t_cells) else None
        can_use_cells = (
            not force_gene_fallback
            and isinstance(t_cells, dict)
            and cells_codec is not None
            and (cells_codec != CODEC_ZSTD or _has_zstd())
        )
        def _validate_shards(tbl: Any, axis_len: int, other_len: int, label: str) -> tuple[list[int], int, int, int]:
            if not isinstance(tbl, dict):
                raise PbxError(f"PBX {label} table must be an object")
            for req in ("start", "offset", "size", "raw", "values", "crc", "index_width", "codec"):
                if req not in tbl:
                    raise PbxError(f"PBX {label} table missing key {req!r}")
            starts_raw = tbl["start"]
            if not isinstance(starts_raw, list) or len(starts_raw) < 2:
                raise PbxError(f"PBX {label} starts must be a list of length >= 2")
            n_sh = len(starts_raw) - 1
            for arr_k in ("offset", "size", "raw", "values", "crc"):
                arr = tbl[arr_k]
                if not isinstance(arr, list) or len(arr) != n_sh:
                    raise PbxError(f"PBX {label}[{arr_k!r}] length mismatch (expected {n_sh})")
            starts_i = [_strict_int(s, f"{label}.start") for s in starts_raw]
            if starts_i[0] != 0 or starts_i[-1] != axis_len:
                raise PbxError(f"PBX {label} starts [{starts_i[0]}..{starts_i[-1]}] != [0..{axis_len}]")
            width_i = _strict_int(tbl["index_width"], f"{label}.index_width")
            codec_i = _strict_int(tbl["codec"], f"{label}.codec")
            if width_i not in (2, 4):
                raise PbxError(f"Unsupported PBX {label} index_width {width_i}")
            if codec_i not in (CODEC_NONE, CODEC_DEFLATE, CODEC_ZSTD):
                raise PbxError(f"Unsupported PBX {label} codec {codec_i}")
            max_entries = axis_len * other_len
            tot_nnz = 0
            for i in range(n_sh):
                a, b = starts_i[i], starts_i[i + 1]
                if b < a:
                    raise PbxError(f"Non-monotonic PBX {label} starts at shard {i}: {a} > {b}")
                off_i = _strict_int(tbl["offset"][i], f"{label}.offset[{i}]")
                sz_i  = _strict_int(tbl["size"][i],   f"{label}.size[{i}]")
                raw_i = _strict_int(tbl["raw"][i],    f"{label}.raw[{i}]")
                nnz_i = _strict_int(tbl["values"][i], f"{label}.values[{i}]")
                _strict_int(tbl["crc"][i], f"{label}.crc[{i}]")
                if off_i < 0 or sz_i < 0 or raw_i < 0 or nnz_i < 0:
                    raise PbxError(f"Negative metadata in PBX {label} shard {i}")
                if self.data_offset + off_i + sz_i > self.file_length:
                    raise PbxError(f"PBX {label} shard {i} out of file bounds")
                if nnz_i > (b - a) * other_len:
                    raise PbxError(f"PBX {label} shard {i} nnz {nnz_i} exceeds shard capacity {(b - a) * other_len}")
                min_raw = 4 * (b - a) + (width_i + 1) * nnz_i
                if raw_i < min_raw:
                    raise PbxError(f"PBX {label} shard {i} raw size {raw_i} < minimum {min_raw} for nnz={nnz_i}")
                if codec_i == CODEC_NONE and sz_i != raw_i:
                    raise PbxError(f"PBX {label} uncompressed shard {i} size {sz_i} != raw {raw_i}")
                if codec_i == CODEC_DEFLATE and raw_i > max(4096, sz_i * 1032 + 1032):
                    raise PbxError(f"PBX {label} shard {i} raw size {raw_i} exceeds RFC-1951 bound for {sz_i} compressed bytes")
                tot_nnz += nnz_i
            if tot_nnz > max_entries:
                raise PbxError(f"PBX {label} total_nnz {tot_nnz} exceeds matrix size {max_entries}")
            return starts_i, width_i, codec_i, tot_nnz

        if can_use_cells:
            starts, _, _, total_nnz = _validate_shards(t_cells, self.n_cells, self.n_genes, "cells")
            indptr = np.zeros(self.n_cells + 1, dtype=np.int64)
            indices = np.empty(total_nnz, dtype=np.int32)
            data = np.empty(total_nnz, dtype=np.float32)
            pos = 0
            for a, b, sub_ptr, sub_idx, sub_val in self.iter_cell_chunks():
                nnz = sub_val.size
                if pos + nnz > total_nnz:
                    raise PbxError(f"Decoded cell chunk nnz overflow ({pos + nnz} > {total_nnz})")
                indptr[a + 1 : b + 1] = pos + sub_ptr[1:]
                indices[pos : pos + nnz] = sub_idx
                data[pos : pos + nnz] = sub_val
                pos += nnz
            if pos != total_nnz:
                raise PbxError(f"Decoded cell chunks nnz {pos} != declared {total_nnz}")
            return sparse.csr_matrix((data, indices, indptr), shape=(self.n_cells, self.n_genes))

        # Pure-stdlib fallback via deflate-raw gene shards (zero external dependencies)
        if "genes" not in c:
            raise PbxError("PBX counts table missing 'genes' fallback shards")
        t_genes = c["genes"]
        starts, width, codec, total_nnz = _validate_shards(t_genes, self.n_genes, self.n_cells, "genes")
        g_indptr = np.zeros(self.n_genes + 1, dtype=np.int64)
        g_indices = np.empty(total_nnz, dtype=np.int32)
        g_data = np.empty(total_nnz, dtype=np.float32)
        pos = 0
        for i in range(len(starts) - 1):
            a, b = starts[i], starts[i + 1]
            packed = self._fetch(self.data_offset + int(t_genes["offset"][i]), int(t_genes["size"][i]))
            if (zlib.crc32(packed) & 0xFFFFFFFF) != int(t_genes["crc"][i]):
                raise PbxError(f"CRC-32 mismatch on gene shard {i}")
            raw = _decompress(packed, codec, int(t_genes["raw"][i]))
            sizes, idx, vals = _decode_shard(raw, b - a, int(t_genes["values"][i]), width, self._lut, max_index=self.n_cells)
            nnz = vals.size
            if pos + nnz > total_nnz:
                raise PbxError(f"Decoded gene shard nnz overflow ({pos + nnz} > {total_nnz})")
            np.cumsum(sizes, dtype=np.int64, out=g_indptr[a + 1 : b + 1])
            g_indptr[a + 1 : b + 1] += pos
            g_indices[pos : pos + nnz] = idx.astype(np.int32, copy=False)
            g_data[pos : pos + nnz] = vals
            pos += nnz
        if pos != total_nnz:
            raise PbxError(f"Decoded gene shards nnz {pos} != declared {total_nnz}")
        return sparse.csc_matrix((g_data, g_indices, g_indptr), shape=(self.n_cells, self.n_genes)).tocsr()

    def to_dict(self, *, load_counts: bool = True) -> dict[str, Any]:
        """Return a plain dict `{X, obs, var, obsm, uns}` usable without `anndata` or `pandas`."""
        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                obs[col] = np.asarray(b["categories"], dtype=object)[arr]
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        var: dict[str, Any] = {"gene_name": self.gene_names(), "gene_id": self.gene_ids()}
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            var["svg_category"] = np.asarray(cats, dtype=object)[svg["category"]] if cats else svg["category"]
        return {
            "X": self.read_counts_csr() if load_counts else None,
            "barcodes": self.barcodes(),
            "obs": obs,
            "var": var,
            "obsm": obsm,
            "uns": {"pbx": dict(self.meta)},
            "shape": (self.n_cells, self.n_genes),
        }

    def to_anndata(self, *, load_counts: bool = True):
        """Materialize the PBX v1 file as an `anndata.AnnData` object."""
        import anndata as ad
        import pandas as pd

        obs: dict[str, Any] = {}
        obsm: dict[str, np.ndarray] = {}
        for col in self.cell_columns:
            if col == "barcode":
                continue
            b = self.blocks[f"cell/{col}"]
            arr = next(iter(self._read_block(b["name"]).values()))
            if "categories" in b:
                obs[col] = pd.Categorical.from_codes(arr, b["categories"])
            elif isinstance(arr, np.ndarray) and arr.ndim > 1:
                obsm["spatial" if col == "spatial" else f"X_{col}"] = arr
            else:
                obs[col] = arr
        lat = self.latent()
        if lat is not None:
            obsm["X_latent"] = lat
        X = self.read_counts_csr() if load_counts else None
        a = ad.AnnData(
            X=X,
            obs=pd.DataFrame(obs, index=pd.Index(self.barcodes(), name="barcode")),
            var=pd.DataFrame({"gene_name": self.gene_names()}, index=pd.Index(self.gene_ids(), name="gene_id")),
            obsm=obsm,
        )
        if "gene/svg" in self.blocks:
            b_svg = self.blocks["gene/svg"]
            svg = self._read_block("gene/svg")
            a.var["svg_qval"] = svg["qval"]
            cats = b_svg.get("categories")
            a.var["svg_category"] = (
                pd.Categorical.from_codes(svg["category"], cats) if cats else pd.Categorical(svg["category"])
            )
        a.uns["pbx"] = {k: v for k, v in self.meta.items() if isinstance(v, (str, int, float))}
        return a


def read_pbx(source: str | os.PathLike[str], *, as_anndata: bool = False, load_counts: bool = True) -> Any:
    """Open a `.pbx` file or URL and return an `AnnData` (if `as_anndata=True`) or plain dict."""
    with PbxReader(source) as r:
        return r.to_anndata(load_counts=load_counts) if as_anndata else r.to_dict(load_counts=load_counts)
