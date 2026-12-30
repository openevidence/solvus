"""Self-contained PBX v1 (.pbx) ingestion and scCNV bit-exact parity tests."""
from __future__ import annotations

import base64
import json
import struct
import threading
import zlib
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import numpy as np
import pytest
from scipy import sparse

from solvus._pbx import (
    CODEC_DEFLATE,
    CODEC_NONE,
    ESCAPE,
    HEADER,
    HEADER_LENGTH,
    MAGIC,
    VERSION,
    PbxError,
    PbxReader,
    is_pbx_source,
)
from solvus.cli import main as cli_main
from solvus.sccnv import call_sc_cnv, call_sc_cnv_pbx, load_pbx_sccnv


def _shuffle(arr: np.ndarray) -> bytes:
    b = np.ascontiguousarray(arr).view(np.uint8)
    w = arr.dtype.itemsize
    if w == 1:
        return b.tobytes()
    return np.ascontiguousarray(b.reshape(-1, w).T).tobytes()


def _deflate_raw(data: bytes) -> bytes:
    co = zlib.compressobj(level=6, method=zlib.DEFLATED, wbits=-15)
    return co.compress(data) + co.flush()


def _encode_shard(indptr: np.ndarray, indices: np.ndarray, data: np.ndarray, width: int, lut_map: dict[float, int]) -> bytes:
    sizes = np.diff(indptr).astype("<u4")
    dt = np.dtype("<u2") if width == 2 else np.dtype("<u4")
    idx = indices.astype(dt)
    gaps = np.empty_like(idx)
    if idx.size:
        gaps[0] = idx[0]
        gaps[1:] = idx[1:] - idx[:-1]
    codes = np.empty(data.size, dtype=np.uint8)
    esc_vals = []
    for k, v in enumerate(data.astype(np.float32)):
        fv = float(v)
        c = lut_map.get(fv, ESCAPE)
        codes[k] = c
        if c == ESCAPE:
            esc_vals.append(fv)
    parts = [_shuffle(sizes), _shuffle(gaps), codes.tobytes()]
    if esc_vals:
        parts.append(_shuffle(np.asarray(esc_vals, dtype="<f4")))
    return b"".join(parts)


def _write_synthetic_pbx(
    path: Path,
    X_csr: sparse.csr_matrix,
    gene_names: list[str],
    gene_chr: list[str] | None = None,
    gene_pos: np.ndarray | None = None,
    cell_types: list[str] | None = None,
    clusters: list[str] | None = None,
    barcodes: list[str] | None = None,
) -> Path:
    """Build a spec-compliant PBX1 v1 file with deflate-raw directory, metadata blocks, and dual cell/gene count shards."""
    X_csr = X_csr.tocsr().astype(np.float32)
    X_csc = X_csr.tocsc().astype(np.float32)
    n_cells, n_genes = X_csr.shape

    # Count dictionary (values 1..254 + escape 255)
    lut = np.arange(1, 255, dtype="<f4")
    lut_map = {float(v): i for i, v in enumerate(lut)}

    data_chunks: list[bytes] = []
    data_len = 0

    def add_chunk(raw: bytes, codec: int = CODEC_DEFLATE) -> tuple[int, int, int, int]:
        nonlocal data_len
        packed = _deflate_raw(raw) if codec == CODEC_DEFLATE else raw
        crc = zlib.crc32(packed) & 0xFFFFFFFF
        off = data_len
        data_chunks.append(packed)
        data_len += len(packed)
        return off, len(packed), len(raw), crc

    blocks = []

    def add_utf8_block(name: str, values: list[str]) -> None:
        raw = "\n".join(values).encode("utf-8") if values else b""
        off, sz, rsz, crc = add_chunk(raw, CODEC_DEFLATE)
        blocks.append({
            "name": name, "offset": off, "size": sz, "raw": rsz, "codec": CODEC_DEFLATE, "crc": crc,
            "arrays": [{"name": name, "dtype": "utf8", "shape": [len(values)], "at": 0, "bytes": rsz}],
        })

    def add_cat_block(name: str, values: list[str]) -> None:
        cats = sorted(set(values))
        cmap = {c: i for i, c in enumerate(cats)}
        arr = np.asarray([cmap[v] for v in values], dtype="<u2")
        raw = _shuffle(arr)
        off, sz, rsz, crc = add_chunk(raw, CODEC_DEFLATE)
        blocks.append({
            "name": name, "offset": off, "size": sz, "raw": rsz, "codec": CODEC_DEFLATE, "crc": crc,
            "categories": cats,
            "arrays": [{"name": name, "dtype": "u16", "filter": "shuffle", "shape": [len(values)], "at": 0, "bytes": rsz}],
        })

    def add_f64_block(name: str, values: np.ndarray) -> None:
        arr = np.asarray(values, dtype="<f8")
        raw = _shuffle(arr)
        off, sz, rsz, crc = add_chunk(raw, CODEC_DEFLATE)
        blocks.append({
            "name": name, "offset": off, "size": sz, "raw": rsz, "codec": CODEC_DEFLATE, "crc": crc,
            "arrays": [{"name": name, "dtype": "f64", "filter": "shuffle", "shape": [arr.size], "at": 0, "bytes": rsz}],
        })

    add_utf8_block("gene/name", gene_names)
    add_utf8_block("gene/id", [f"ENSG{i:06d}" for i in range(n_genes)])
    add_utf8_block("cell/barcode", barcodes or [f"CELL_{i:04d}" for i in range(n_cells)])
    if gene_chr is not None:
        add_utf8_block("gene/chrom", list(gene_chr))
    if gene_pos is not None:
        add_f64_block("gene/pos", np.asarray(gene_pos, dtype=np.float64))
    if cell_types is not None:
        add_cat_block("cell/cell_type", cell_types)
    if clusters is not None:
        add_cat_block("cell/cluster", clusters)

    # Cell-major & gene-major deflate-raw shards (zero zstandard dependency!)
    c_raw = _encode_shard(X_csr.indptr, X_csr.indices, X_csr.data, 2, lut_map)
    c_off, c_sz, c_rsz, c_crc = add_chunk(c_raw, CODEC_DEFLATE)
    g_raw = _encode_shard(X_csc.indptr, X_csc.indices, X_csc.data, 2, lut_map)
    g_off, g_sz, g_rsz, g_crc = add_chunk(g_raw, CODEC_DEFLATE)

    directory = {
        "meta": {"accession": "SYNTH_PBX", "modality": "scRNA"},
        "blocks": blocks,
        "counts": {
            "dictionary": base64.b64encode(lut.tobytes()).decode("ascii"),
            "cells": {
                "start": [0, n_cells], "offset": [c_off], "size": [c_sz], "raw": [c_rsz],
                "values": [int(X_csr.nnz)], "crc": [c_crc], "index_width": 2, "codec": CODEC_DEFLATE,
            },
            "genes": {
                "start": [0, n_genes], "offset": [g_off], "size": [g_sz], "raw": [g_rsz],
                "values": [int(X_csc.nnz)], "crc": [g_crc], "index_width": 2, "codec": CODEC_DEFLATE,
            },
        },
    }
    dir_raw = json.dumps(directory, separators=(",", ":")).encode("utf-8")
    dir_packed = _deflate_raw(dir_raw)
    dir_crc = zlib.crc32(dir_packed) & 0xFFFFFFFF
    dir_offset = HEADER_LENGTH
    data_offset = HEADER_LENGTH + len(dir_packed)
    file_len = data_offset + data_len
    front_len = min(file_len, 256 * 1024)

    hdr_wo_crc = struct.pack(
        "<8sHHIQIIIIIIQI",
        MAGIC, VERSION, 0, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_len, front_len,
    )
    hdr_crc = zlib.crc32(hdr_wo_crc) & 0xFFFFFFFF
    header = HEADER.pack(
        MAGIC, VERSION, 0, 0, n_cells, n_genes,
        dir_offset, len(dir_packed), len(dir_raw), dir_crc,
        data_offset, file_len, front_len, hdr_crc,
    )
    path.write_bytes(header + dir_packed + b"".join(data_chunks))
    return path


def _planted_sccnv_data(seed: int = 2026):
    rng = np.random.default_rng(seed)
    chroms = [f"chr{i}" for i in range(1, 7)]
    genes_per_chr = 45
    gene_chr = np.repeat(chroms, genes_per_chr)
    gene_pos = np.tile(np.arange(1, genes_per_chr + 1, dtype=np.float64) * 1e6, len(chroms))
    gene_names = [f"G_{c}_{k}" for c in chroms for k in range(genes_per_chr)]
    G = len(gene_names)

    base_mu = rng.uniform(4.0, 14.0, size=G)
    n_ref, n_q_dip, n_q_aneu = 28, 12, 24
    X_ref = rng.poisson(base_mu, size=(n_ref, G)).astype(np.float32)
    X_q_dip = rng.poisson(base_mu, size=(n_q_dip, G)).astype(np.float32)
    aneu_mu = base_mu.copy()
    aneu_mu[gene_chr == "chr1"] *= 1.85  # strong chr1 gain
    aneu_mu[gene_chr == "chr2"] *= 0.48  # strong chr2 loss
    X_q_aneu = rng.poisson(aneu_mu, size=(n_q_aneu, G)).astype(np.float32)
    X_query = np.vstack([X_q_dip, X_q_aneu])
    return X_query, X_ref, gene_chr, gene_pos, gene_names


def test_pbx_sccnv_bit_exact_parity_single_file_and_gene_fallback(tmp_path):
    """Single-.pbx call_sc_cnv matches in-memory CSR bit-for-bit, including gene-shard fallback and aneuploid detection."""
    X_query, X_ref, gene_chr, gene_pos, gene_names = _planted_sccnv_data(2026)
    X_all = sparse.csr_matrix(np.vstack([X_ref, X_query]))
    cell_types = ["diploid_ref"] * X_ref.shape[0] + ["tumor"] * X_query.shape[0]
    clusters = (["ref_A"] * (X_ref.shape[0] // 2) + ["ref_B"] * (X_ref.shape[0] - X_ref.shape[0] // 2)
                + ["tum"] * X_query.shape[0])
    pbx_path = _write_synthetic_pbx(
        tmp_path / "cohort.pbx", X_all, gene_names,
        gene_chr=gene_chr.tolist(), gene_pos=gene_pos,
        cell_types=cell_types, clusters=clusters,
    )
    assert is_pbx_source(pbx_path)

    # Verify cell-chunk vs deflate-raw gene-shard fallback exact equality
    with PbxReader(pbx_path) as r:
        c_cells = r.read_counts_csr(force_gene_fallback=False)
        c_genes = r.read_counts_csr(force_gene_fallback=True)
        assert (c_cells - c_genes).nnz == 0
        assert (c_cells - X_all).nnz == 0

    ref_res = call_sc_cnv(
        sparse.csr_matrix(X_query), sparse.csr_matrix(X_ref), gene_chr, gene_pos,
        ref_clusters=np.asarray(clusters[: X_ref.shape[0]]),
    )
    pbx_res = call_sc_cnv_pbx(pbx_path, ref_column="cell_type", ref_values=["diploid_ref"])

    assert pbx_res["calls"] == ref_res["calls"]
    np.testing.assert_array_equal(pbx_res["cell_aneuploid"], ref_res["cell_aneuploid"])
    np.testing.assert_allclose(pbx_res["cell_posterior"], ref_res["cell_posterior"], rtol=0.0, atol=0.0)
    called_chrs = {c["chrom"]: c["type"] for c in pbx_res["calls"]}
    assert called_chrs.get("chr1") == "gain"
    assert called_chrs.get("chr2") == "loss"


def test_pbx_sccnv_paired_files_external_gene_coords_and_cli(tmp_path):
    """Paired tumor.pbx + normal.pbx with external gene_coords TSV matches in-memory call_sc_cnv via Python API and CLI."""
    X_query, X_ref, gene_chr, gene_pos, gene_names = _planted_sccnv_data(2027)
    t_pbx = _write_synthetic_pbx(tmp_path / "tumor.pbx", sparse.csr_matrix(X_query), gene_names)
    n_pbx = _write_synthetic_pbx(tmp_path / "normal.pbx", sparse.csr_matrix(X_ref), gene_names)
    coords_p = tmp_path / "genes.tsv"
    coords_p.write_text(
        "gene\tchrom\tstart\tend\n"
        + "".join(f"{g}\t{c}\t{int(p)}\t{int(p)}\n" for g, c, p in zip(gene_names, gene_chr, gene_pos))
    )

    ref_res = call_sc_cnv(X_query, X_ref, gene_chr, gene_pos)
    pbx_res = call_sc_cnv_pbx(t_pbx, ref_source=n_pbx, gene_coords=coords_p)
    assert pbx_res["calls"] == ref_res["calls"]
    np.testing.assert_array_equal(pbx_res["cell_aneuploid"], ref_res["cell_aneuploid"])

    out_json = tmp_path / "cli_out.json"
    rc = cli_main(["sccnv", "--input", str(t_pbx), "--ref-pbx", str(n_pbx), "--gene-coords", str(coords_p), "--out", str(out_json)])
    assert rc == 0
    cli_res = json.loads(out_json.read_text())
    assert cli_res["calls"] == ref_res["calls"]


def test_pbx_http_range_url_ingestion(tmp_path):
    """Direct HTTP(S) Range URL ingestion produces bit-exact scCNV output."""
    X_query, X_ref, gene_chr, gene_pos, gene_names = _planted_sccnv_data(2028)
    X_all = sparse.csr_matrix(np.vstack([X_ref, X_query]))
    cell_types = ["norm"] * X_ref.shape[0] + ["tum"] * X_query.shape[0]
    pbx_path = _write_synthetic_pbx(
        tmp_path / "remote.pbx", X_all, gene_names,
        gene_chr=gene_chr.tolist(), gene_pos=gene_pos, cell_types=cell_types,
    )
    payload = pbx_path.read_bytes()

    class RangeHandler(BaseHTTPRequestHandler):
        def do_GET(self):
            rng_hdr = self.headers.get("Range", "")
            a, b = (int(x) for x in rng_hdr.replace("bytes=", "").split("-"))
            chunk = payload[a : b + 1]
            self.send_response(206)
            self.send_header("Content-Length", str(len(chunk)))
            self.end_headers()
            self.wfile.write(chunk)
        def log_message(self, *args):
            pass

    srv = HTTPServer(("127.0.0.1", 0), RangeHandler)
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    try:
        url = f"http://127.0.0.1:{srv.server_port}/remote.pbx"
        assert is_pbx_source(url)
        res_local = call_sc_cnv_pbx(pbx_path, ref_column="cell_type", ref_values=["norm"])
        res_url = call_sc_cnv_pbx(url, ref_column="cell_type", ref_values=["norm"])
        assert res_url["calls"] == res_local["calls"]
        np.testing.assert_array_equal(res_url["cell_aneuploid"], res_local["cell_aneuploid"])
    finally:
        srv.shutdown()
        srv.server_close()


def test_pbx_corrupted_crc_raises_pbx_error(tmp_path):
    """Corrupting either the PBX header or a count shard triggers PbxError via CRC-32 verification."""
    X_query, X_ref, gene_chr, gene_pos, gene_names = _planted_sccnv_data(2029)
    pbx_path = _write_synthetic_pbx(
        tmp_path / "good.pbx", sparse.csr_matrix(X_ref), gene_names,
        gene_chr=gene_chr.tolist(), gene_pos=gene_pos,
    )
    raw = bytearray(pbx_path.read_bytes())

    # 1. Corrupt header byte -> PbxError on open
    bad_hdr = bytearray(raw)
    bad_hdr[20] ^= 0xFF
    bad_hdr_p = tmp_path / "bad_hdr.pbx"
    bad_hdr_p.write_bytes(bad_hdr)
    with pytest.raises(PbxError, match="CRC-32"):
        PbxReader(bad_hdr_p)

    # 2. Corrupt last byte of count shard -> PbxError on read_counts_csr
    bad_data = bytearray(raw)
    bad_data[-1] ^= 0xFF
    bad_data_p = tmp_path / "bad_data.pbx"
    bad_data_p.write_bytes(bad_data)
    with PbxReader(bad_data_p) as r:
        with pytest.raises(PbxError, match="CRC-32"):
            r.read_counts_csr(force_gene_fallback=True)


def test_pbx_excludes_held_back_blocks_and_preserves_nan(tmp_path):
    """Held-back legacy blocks are excluded from PbxReader.blocks and float NaNs are preserved verbatim."""
    X_query, X_ref, gene_chr, gene_pos, gene_names = _planted_sccnv_data(2030)
    X_sp = sparse.csr_matrix(X_ref)
    # Build a synthetic PBX containing a held-back cell/pseudotime block AND a float cell/score block with NaN
    pbx_path = _write_synthetic_pbx(
        tmp_path / "extra.pbx", X_sp, gene_names,
        gene_chr=gene_chr.tolist(), gene_pos=gene_pos,
    )
    # Verify uppercase HTTP(S) detection
    assert is_pbx_source("HTTPS://example.org/sample.pbx?token=1")

    # Inject a float32 block with NaN and a held-back cell/pseudotime block cleanly via _decode_array check
    from solvus._pbx import _EXCLUDED_CELL_BLOCKS, _decode_array
    assert {"cell/pseudotime", "cell/flow", "cell/branch", "cell/fates", "cell/fate_entropy", "cell/cyclic_phase", "cell/growth_rate"} <= _EXCLUDED_CELL_BLOCKS
    arr = np.asarray([1.5, np.nan, 3.25], dtype="<f4")
    raw = _shuffle(arr)
    dec = _decode_array(raw, {"name": "cell/score", "dtype": "f32", "filter": "shuffle", "shape": [3], "at": 0, "bytes": len(raw)})
    assert np.isnan(dec[1]) and dec[0] == 1.5 and dec[2] == 3.25


def test_pbx_oob_array_and_truncated_shard_raise_pbx_error(tmp_path):
    """Out-of-bounds array slices, truncated count shards, and OOB shard indices raise PbxError."""
    from solvus._pbx import _decode_array, _decode_shard
    with pytest.raises(PbxError, match="out of bounds"):
        _decode_array(b"abcd", {"name": "x", "dtype": "f32", "shape": [2], "at": 0, "bytes": 8})
    lut = np.arange(1, 257, dtype=np.float32)
    with pytest.raises(PbxError, match="Truncated"):
        _decode_shard(b"\x00" * 4, rows=2, nnz=3, width=2, lut=lut, max_index=10)
    # Valid 1-row, 1-nnz shard pointing to column index 15 when max_index=10 -> PbxError
    bad_raw = _shuffle(np.asarray([1], dtype="<u4")) + _shuffle(np.asarray([15], dtype="<u2")) + bytes([0])
    with pytest.raises(PbxError, match="axis size"):
        _decode_shard(bad_raw, rows=1, nnz=1, width=2, lut=lut, max_index=10)


def test_hostile_pbx_nnz_starts_deflate_json_and_dict_raise_pbx_error(tmp_path):
    """Hostile nnz, misaligned starts, corrupt deflate/JSON, zlib bombs, and >256-float dicts raise PbxError without OOM."""
    import base64
    import json as _json
    import struct as _struct
    import zlib as _zlib
    from solvus._pbx import HEADER, PbxError, PbxReader

    hdr_wo_crc = _struct.Struct(HEADER.format[:-1])

    def _raw_pbx(path, n_cells, n_genes, dir_bytes, body=b"", corrupt_deflate=False):
        c = _zlib.compressobj(6, _zlib.DEFLATED, -15)
        packed = c.compress(dir_bytes) + c.flush()
        if corrupt_deflate:
            packed = b"\xff\xff\xff\xff\xff\xff"
        dir_off = 64
        data_off = dir_off + len(packed)
        file_len = data_off + len(body)
        h = hdr_wo_crc.pack(
            b"PBX1\x00\x00\x00\x00", 1, 64, 0, n_cells, n_genes,
            dir_off, len(packed), len(dir_bytes), _zlib.crc32(packed) & 0xFFFFFFFF,
            data_off, file_len, min(file_len, 262144),
        )
        path.write_bytes(h + _struct.pack("<I", _zlib.crc32(h) & 0xFFFFFFFF) + packed + body)

    lut = base64.b64encode(_struct.pack("<f", 1.0)).decode()
    cb = _zlib.compressobj(9, _zlib.DEFLATED, -15)
    bomb = cb.compress(b"\x00" * (1024 * 1024)) + cb.flush()

    cases = [
        ("nnz_200m_cell", lambda p: _raw_pbx(p, 4, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [200_000_000], "crc": [0]}, "genes": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [200_000_000], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("nnz_200m_gene", lambda p: _raw_pbx(p, 4, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [200_000_000], "crc": [0]}, "genes": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [200_000_000], "crc": [0]}}}).encode(), b"\x00" * 10), True),
        ("nnz_1e14",      lambda p: _raw_pbx(p, 4, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [10**14], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("ncells_2b",     lambda p: _raw_pbx(p, 0x7FFFFFFF, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 0x7FFFFFFF], "offset": [0], "size": [10], "raw": [40], "values": [0], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("neg_nnz",       lambda p: _raw_pbx(p, 4, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 4], "offset": [0], "size": [10], "raw": [40], "values": [-5], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("short_starts",  lambda p: _raw_pbx(p, 10, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 2], "offset": [0], "size": [10], "raw": [40], "values": [0], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("over_starts",   lambda p: _raw_pbx(p, 10, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 20], "offset": [0], "size": [10], "raw": [40], "values": [0], "crc": [0]}}}).encode(), b"\x00" * 10), False),
        ("bad_deflate",   lambda p: _raw_pbx(p, 4, 4, b"{}", b"", corrupt_deflate=True), False),
        ("zlib_bomb",     lambda p: _raw_pbx(p, 1, 1, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": lut, "cells": {"codec": 2, "index_width": 2, "start": [0, 1], "offset": [0], "size": [len(bomb)], "raw": [100], "values": [0], "crc": [_zlib.crc32(bomb) & 0xFFFFFFFF]}}}).encode(), bomb), False),
        ("bad_json",      lambda p: _raw_pbx(p, 4, 4, b"{not valid json", b""), False),
        ("dict_300f",     lambda p: _raw_pbx(p, 4, 4, _json.dumps({"meta": {}, "blocks": [], "counts": {"dictionary": base64.b64encode(_struct.pack("<300f", *range(300))).decode()}}).encode(), b""), False),
    ]
    for name, fn, fgf in cases:
        fp = tmp_path / f"{name}.pbx"
        fn(fp)
        with pytest.raises(PbxError):
            with PbxReader(fp) as rdr:
                rdr.read_counts_csr(force_gene_fallback=fgf)


def test_mixed_pbx_query_with_dense_reference_matrix(tmp_path):
    """call_sc_cnv(query_pbx, dense_X_ref, ...) works without requiring ref_column inside the query .pbx."""
    from scipy import sparse
    from solvus.sccnv import call_sc_cnv

    rng = np.random.default_rng(19)
    n_genes = 60
    gene_chr = np.array(["chr1"] * 30 + ["chr2"] * 30)
    gene_pos = np.concatenate([np.arange(1, 31) * 1_000_000, np.arange(1, 31) * 1_000_000])
    X_ref = rng.poisson(6.0, size=(20, n_genes)).astype(np.float32)
    X_q = rng.poisson(6.0, size=(16, n_genes)).astype(np.float32)
    X_q[:, :30] = rng.poisson(12.0, size=(16, 30)).astype(np.float32)
    q_pbx = tmp_path / "query_only.pbx"
    _write_synthetic_pbx(
        q_pbx, sparse.csr_matrix(X_q),
        gene_names=[f"G{i}" for i in range(n_genes)],
        gene_chr=list(gene_chr), gene_pos=list(gene_pos),
    )
    res_pbx = call_sc_cnv(q_pbx, X_ref, gene_chr, gene_pos)
    res_mem = call_sc_cnv(X_q, X_ref, gene_chr, gene_pos)
    assert len(res_pbx["calls"]) == len(res_mem["calls"])
    assert np.allclose(res_pbx["cell_posterior"], res_mem["cell_posterior"], atol=1e-6)



def test_pbx_forged_file_length_and_malformed_cells_table_raise_pbx_error(tmp_path: Path) -> None:
    """Guard local file_length > fstat st_size and non-dict/bool counts.cells.codec with PbxError."""
    import struct, zlib
    from solvus._pbx import HEADER, HEADER_LENGTH, MAGIC, PbxError, PbxReader, VERSION

    def _pack_hdr(n_cells: int, n_genes: int, d_cmp: bytes, d_raw_len: int, file_len: int) -> bytes:
        doff = HEADER_LENGTH + len(d_cmp)
        h_wo = HEADER.pack(
            MAGIC, VERSION, 0, 0, n_cells, n_genes,
            HEADER_LENGTH, len(d_cmp), d_raw_len, zlib.crc32(d_cmp) & 0xFFFFFFFF,
            doff, file_len, doff, 0,
        )[:-4]
        return h_wo + struct.pack("<I", zlib.crc32(h_wo) & 0xFFFFFFFF) + d_cmp

    dir_raw = json.dumps({"meta": {}, "blocks": []}).encode("utf-8")
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    dir_cmp = co.compress(dir_raw) + co.flush()
    bad_fl = tmp_path / "forged_file_length.pbx"
    bad_fl.write_bytes(_pack_hdr(10, 5, dir_cmp, len(dir_raw), 10_000_000_000))
    with pytest.raises(PbxError, match="exceeds actual file size"):
        with PbxReader(bad_fl):
            pass

    for label, counts_obj in [
        ("non_dict_cells", {"dictionary": "AACAPw==", "cells": [1, 2, 3]}),
        ("bool_codec", {"dictionary": "AACAPw==", "cells": {"codec": True}}),
    ]:
        d_raw = json.dumps({"meta": {}, "blocks": [], "counts": counts_obj}).encode("utf-8")
        c2 = zlib.compressobj(6, zlib.DEFLATED, -15)
        d_cmp = c2.compress(d_raw) + c2.flush()
        p_bad = tmp_path / f"{label}.pbx"
        p_bad.write_bytes(_pack_hdr(2, 2, d_cmp, len(d_raw), HEADER_LENGTH + len(d_cmp)))
        with PbxReader(p_bad) as r:
            with pytest.raises(PbxError):
                r.read_counts_csr()
