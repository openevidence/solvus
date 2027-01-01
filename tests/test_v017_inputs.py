"""Inputs as they come: RefSeq contig names, headers that disagree on order, broken-off files, and thread limits."""
from __future__ import annotations

import gzip
import importlib.util
import os
import random
import runpy
import shutil
import subprocess
import sys
from pathlib import Path
from types import ModuleType, SimpleNamespace

import numpy as np
import pysam
import pytest

import solvus
from solvus._io import CorruptInputError, require_shared_contigs

READ = 150
NAMES = ["NC_000001.11", "NC_000002.12"]


def _sequence(length: int, seed: int) -> str:
    rng = random.Random(seed)
    out = [rng.choice("ACGT") for _ in range(length)]
    for i in range(3, length):
        if out[i] == out[i - 1] == out[i - 2]:
            out[i] = "ACGT"[("ACGT".index(out[i]) + 1) % 4]
    return "".join(out)


def _write(path: Path, names: list[str], refs: dict[str, str], reads: list[tuple]) -> None:
    hdr = pysam.AlignmentHeader.from_references(names, [len(refs[n]) for n in names])
    out = []
    for name, contig, pos, seq, cigar, reverse, extra, sa in reads:
        a = pysam.AlignedSegment(hdr)
        a.query_name, a.query_sequence, a.flag = name, seq, (16 if reverse else 0) | (0x800 if extra else 0)
        a.reference_id, a.reference_start, a.mapping_quality, a.cigartuples = names.index(contig), pos, 60, cigar
        a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
        if sa:
            a.set_tag("SA", sa)
        out.append(a)
    out.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as f:
        for a in out:
            f.write(a)
    pysam.index(str(path))


def _join(name: str, refs: dict[str, str], a: str, a_end: int, b: str, b_from: int, n: int) -> list[tuple]:
    """Molecules that run from a[..a_end) on into b[b_from..)."""
    reads = []
    for k in range(n):
        left = 62 + 5 * (k % 6)
        right, reverse, strand = READ - left, k % 2 == 1, "-" if k % 2 else "+"
        seq = refs[a][a_end - left : a_end] + refs[b][b_from : b_from + right]
        reads.append((f"{name}{k}", a, a_end - left, seq, [(0, left), (4, right)], reverse, False, f"{b},{b_from + 1},{strand},{left}S{right}M,60,0;"))
        reads.append((f"{name}{k}", b, b_from, seq, [(4, left), (0, right)], reverse, True, f"{a},{a_end - left + 1},{strand},{left}M{right}S,60,0;"))
    return reads


@pytest.fixture(scope="module")
def pair(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    d = tmp_path_factory.mktemp("refseq")
    refs = {NAMES[0]: _sequence(90_000, 1), NAMES[1]: _sequence(70_000, 2)}
    fa = d / "ref.fa"
    fa.write_text("".join(f">{n}\n{refs[n]}\n" for n in NAMES))
    pysam.faidx(str(fa))
    reads: list[list[tuple]] = [[], []]
    for lib in (0, 1):
        for n in NAMES:
            for i, pos in enumerate(range(0, len(refs[n]) - READ, 5)):
                reads[lib].append((f"b{lib}{n}{i}", n, pos, refs[n][pos : pos + READ], [(0, READ)], (i + lib) % 2 == 1, False, None))
        reads[lib] += _join("inherited", refs, NAMES[0], 60_000, NAMES[1], 50_000, 14)
        reads[lib] += _join("inherited_gap", refs, NAMES[0], 70_000, NAMES[0], 76_000, 14)
    reads[0] += _join("new", refs, NAMES[0], 30_000, NAMES[1], 20_000, 14)
    reads[0] += _join("new_gap", refs, NAMES[0], 40_000, NAMES[0], 46_000, 14)
    _write(d / "t.bam", NAMES, refs, reads[0])
    _write(d / "n.bam", NAMES[::-1], refs, reads[1])
    return {"fa": fa, "t": d / "t.bam", "n": d / "n.bam"}


def _passed(out: Path) -> list[list[str]]:
    with gzip.open(out / "somatic.vcf.gz", "rt") as f:
        return [c for c in (ln.rstrip("\n").split("\t") for ln in f if ln[0] != "#") if c[6] == "PASS"]


def test_junctions_do_not_depend_on_contig_names_or_header_order(pair: dict[str, Path], tmp_path: Path) -> None:
    solvus.call_somatic(str(pair["t"]), str(pair["fa"]), str(tmp_path / "o"), normal_bam=str(pair["n"]), threads=2)
    found = _passed(tmp_path / "o")
    assert sorted((c[0], int(c[1])) for c in found if "SVTYPE=BND" in c[7]) == [(NAMES[0], 30_000), (NAMES[1], 20_001)]
    assert [(c[0], int(c[1]), c[4]) for c in found if "SVTYPE=DEL" in c[7]] == [(NAMES[0], 40_000, "<DEL>")]


def test_broken_off_inputs_are_refused_before_anything_is_written(pair: dict[str, Path], tmp_path: Path) -> None:
    def cut(src: Path, name: str, drop: int) -> str:
        dst = tmp_path / name
        dst.write_bytes(src.read_bytes()[:-drop])
        return str(dst)

    plain = tmp_path / "r.txt"
    plain.write_text("".join(f"{NAMES[0]}\t{i * 100}\t{i * 100 + 50}\n" for i in range(400)))
    bed = tmp_path / "r.bed.gz"
    pysam.tabix_compress(str(plain), str(bed), force=True)
    vcf_plain = tmp_path / "g.vcf"
    vcf_plain.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(f"{NAMES[0]}\t{i * 90 + 1}\t.\tA\tC\t.\t.\tAF=0.5\n" for i in range(400)))
    vcf = tmp_path / "g.vcf.gz"
    pysam.tabix_compress(str(vcf_plain), str(vcf), force=True)
    whole_gz = tmp_path / "w.bed.gz"
    whole_gz.write_bytes(gzip.compress(plain.read_bytes()))
    base = {"tumor_bam": str(pair["t"]), "ref_fasta": str(pair["fa"]), "normal_bam": str(pair["n"])}
    broken_bam = cut(pair["t"], "t.bam", 28)
    (tmp_path / "t.bam.bai").write_bytes(Path(str(pair["t"]) + ".bai").read_bytes())
    for i, change in enumerate([
        {"tumor_bam": broken_bam},
        {"regions_bed": cut(bed, "a.bed.gz", 28)},
        {"regions_bed": cut(whole_gz, "b.bed.gz", 40)},
        {"normal_bam": None, "germline_vcf": cut(vcf, "g2.vcf.gz", 28)},
        {"normal_bam": None, "pon_vcf": cut(vcf, "g3.vcf.gz", 28)},
    ]):
        out = tmp_path / f"o{i}"
        with pytest.raises(CorruptInputError, match="[Tt]runcated"):
            solvus.call_somatic(out_dir=str(out), **{**base, **change})
        assert not (out / "somatic.vcf.gz").exists()
    p = subprocess.run([sys.executable, "-m", "solvus.cli", "call", "--tumor", broken_bam, "--normal", base["normal_bam"], "--ref", base["ref_fasta"], "--out", str(tmp_path / "cli")], capture_output=True, text=True)
    assert p.returncode == 3 and "Truncated" in p.stderr


def test_omp_thread_limit_holds(pair: dict[str, Path], tmp_path: Path) -> None:
    code = (
        "import sys, threading, time, os, solvus\n"
        "most = [0]\n"
        "def watch():\n"
        "    while True:\n"
        "        most[0] = max(most[0], len(os.listdir('/proc/self/task'))); time.sleep(.001)\n"
        "threading.Thread(target=watch, daemon=True).start()\n"
        "before = len(os.listdir('/proc/self/task'))\n"
        "solvus.call_somatic(sys.argv[1], sys.argv[2], sys.argv[3], normal_bam=sys.argv[4], threads=8)\n"
        "print(most[0] - before)\n"
    )
    if not os.path.isdir("/proc/self/task"):
        pytest.skip("counts threads through /proc")
    env = {**os.environ, "OMP_THREAD_LIMIT": "2", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "8"}
    p = subprocess.run([sys.executable, "-c", code, str(pair["t"]), str(pair["fa"]), str(tmp_path / "o"), str(pair["n"])], env=env, capture_output=True, text=True, check=True)
    assert int(p.stdout.split()[-1]) <= 4  # one more that works, and three that pack the output and wait


def test_sv_ccf_missing_when_purity_zero(pair: dict[str, Path], tmp_path: Path) -> None:
    summary = solvus.call_somatic(str(pair["t"]), str(pair["fa"]), str(tmp_path / "o"), normal_bam=str(pair["n"]), threads=2)
    assert summary["purity"] == 0.0
    passed = [r for r in pysam.VariantFile(str(tmp_path / "o" / "somatic.vcf.gz")) if "PASS" in r.filter]
    assert {r.info["SVTYPE"] for r in passed if "SVTYPE" in r.info} >= {"BND", "DEL"}
    assert all(r.info["CCF"] is None and r.info["MULT"] is None for r in passed)
    assert all("CCF=.;MULT=.;" in c[7] for c in _passed(tmp_path / "o"))


class _Extension(SimpleNamespace):
    def __init__(self, name: str, sources: list[str], **more: object) -> None:
        super().__init__(name=name, sources=sources, include_dirs=[], define_macros=[], library_dirs=[], libraries=[], extra_link_args=[], **more)


class _BuildExt:
    def __init__(self, distribution: object) -> None:
        self.distribution = distribution

    def build_extensions(self) -> None:
        pass


def run_setup_py(monkeypatch: pytest.MonkeyPatch) -> tuple[dict, dict]:
    """The names that setup.py defines, and what it hands to setuptools.

    setuptools and pybind11 are needed to build SOLVUS, not to use it. Where they are missing, plain stand-ins take their place."""
    if importlib.util.find_spec("setuptools") is None:
        stand_ins = {name: ModuleType(name) for name in ("setuptools", "setuptools.command", "setuptools.command.build_ext")}
        top, command, build_ext = stand_ins.values()
        top.Distribution, top.Extension, top.find_packages, top.command = SimpleNamespace, _Extension, lambda where: ["solvus"], command
        top.setup, command.build_ext, build_ext.build_ext = None, build_ext, _BuildExt
        for name, module in stand_ins.items():
            monkeypatch.setitem(sys.modules, name, module)
    if importlib.util.find_spec("pybind11") is None:
        pybind11 = ModuleType("pybind11")
        pybind11.get_include = lambda: "/pybind11/include"
        monkeypatch.setitem(sys.modules, "pybind11", pybind11)
    root = Path(__file__).resolve().parents[1]
    asked: dict = {}
    monkeypatch.setattr("setuptools.setup", lambda **kw: asked.update(kw))
    monkeypatch.chdir(root)
    return runpy.run_path(str(root / "setup.py")), asked


def test_macos_link_command_leaves_python_symbols_open(monkeypatch: pytest.MonkeyPatch) -> None:
    ns, asked = run_setup_py(monkeypatch)
    build = ns["SolvusBuildExt"](sys.modules["setuptools"].Distribution())
    build.extensions = asked["ext_modules"]
    build.compiler = SimpleNamespace(compiler_type="unix", linker_so=["clang", "-bundle", "-undefined", "dynamic_lookup"], linker_so_cxx=["clang++", "-bundle", "-undefined", "dynamic_lookup"])
    build.compiler.set_executable = lambda name, command: setattr(build.compiler, name, command)
    calls = ns["SolvusBuildExt"].build_extensions.__globals__
    monkeypatch.setitem(calls, "_find_cxx", lambda: "g++")
    monkeypatch.setitem(calls, "probe_htslib", lambda cxx: (True, "/hts/include", "/hts/lib", ["hts", "z"]))
    monkeypatch.setattr("setuptools.command.build_ext.build_ext.build_extensions", lambda self: None)
    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setenv("SOLVUS_HTSLIB_DIR", "/hts")
    build.build_extensions()
    for command in (build.compiler.linker_so, build.compiler.linker_so_cxx):
        whole = [*command, *build.extensions[0].extra_link_args]
        assert command[0] == "g++" and "-bundle" in whole and "-shared" not in whole and "-Wl,-x" in whole
        assert ("-undefined", "dynamic_lookup") in zip(whole, whole[1:])


HEADER = "##fileformat=VCFv4.3\n{}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _vcf(path: Path, records: list[str], declared: tuple[str, ...] = (), index: bool = False) -> str:
    text = HEADER.format("".join(f"##contig=<ID={c}>\n" for c in declared)) + "".join(f"{c}\t{100 * (i + 1)}\t.\tA\tG\t.\tPASS\t.\n" for i, c in enumerate(records))
    path.write_text(text)
    return pysam.tabix_index(str(path), preset="vcf", force=True) if index else str(path)


@pytest.mark.parametrize("index", [False, True])
def test_germline_list_may_start_on_a_contig_that_the_alignments_lack(tmp_path: Path, index: bool) -> None:
    """A list of the whole genome beside a BAM of one chromosome is fine, with or without ##contig lines or an index."""
    lists = {"later": ["chr1", "chr1", "chr20"], "first": ["chr20", "chr21"]}
    for name, records in lists.items():
        require_shared_contigs(_vcf(tmp_path / f"{name}.vcf", records, index=index), "germline_vcf", ["chr20"])
    require_shared_contigs(_vcf(tmp_path / "declared.vcf", ["chr1"], ("chr1", "chr20"), index), "germline_vcf", ["chr20"])
    require_shared_contigs(_vcf(tmp_path / "empty.vcf", []), "germline_vcf", ["chr20"])
    refused = {"bare": (["1", "20"], ()), "bare_declared": (["20"], ("20", "chr20")), "other": (["chr1", "chr2"], ())}
    for name, (records, declared) in refused.items():
        with pytest.raises(CorruptInputError, match="No contig of germline_vcf"):
            require_shared_contigs(_vcf(tmp_path / f"{name}.vcf", records, declared, index), "germline_vcf", ["chr20"])


FIRST_PART = r"""
#include <iostream>
#include "solvus_core/noise_reads.hpp"

int main(int argc, char** argv) {
    using namespace solvus::noise;
    if (argc != 5) return 1;
    bool first = true;
    collect(argv[1], argv[2], argv[3], {Interval{"long", 0, 48000000}}, std::stoi(argv[4]), 1.0, [&](Collected& c) {
        if (first) std::cout << c.evidence.sites.size();
        first = false;
    });
}
"""


def test_the_model_learns_from_the_same_places_with_any_number_of_threads(tmp_path: Path) -> None:
    """Of a genome with more evidence than it takes to learn from, as much is taken with 2 threads as with 12."""
    cxx, pkg = shutil.which("g++"), shutil.which("pkg-config")
    if not cxx or not pkg or subprocess.run([pkg, "--exists", "htslib"]).returncode:
        pytest.skip("requires g++ and htslib development files")
    size, step = 48_000_000, 4_000_000  # twelve stretches; eight suffice
    dna = np.frombuffer(b"ACGT", dtype=np.uint8)[np.random.default_rng(3).integers(0, 4, size)].tobytes().decode()
    (tmp_path / "r.fa").write_text(">long\n" + dna + "\n")
    pysam.faidx(str(tmp_path / "r.fa"))
    header = pysam.AlignmentHeader.from_references(["long"], [size])
    for name in ("t", "n"):
        with pysam.AlignmentFile(str(tmp_path / f"{name}.bam"), "wb", header=header) as f:
            for start in range(step // 2, size, step):
                for k in range(24):
                    a = pysam.AlignedSegment(header)
                    seq = list(dna[start + k : start + k + 150])
                    if name == "t" and k % 2:
                        seq[75 - k] = "ACGT"[("ACGT".index(seq[75 - k]) + 1) % 4]
                    a.query_name, a.query_sequence, a.flag = f"{start}_{k}", "".join(seq), 16 * (k // 2 % 2)
                    a.reference_id, a.reference_start, a.mapping_quality, a.cigartuples = 0, start + k, 60, [(0, 150)]
                    a.query_qualities = pysam.qualitystring_to_array("I" * 150)
                    f.write(a)
        pysam.index(str(tmp_path / f"{name}.bam"))
    (tmp_path / "first.cpp").write_text(FIRST_PART)
    flags = subprocess.check_output([pkg, "--cflags", "--libs", "htslib"], text=True).split()
    src = Path(__file__).resolve().parents[1] / "src"
    subprocess.run([cxx, "-std=c++20", "-O1", "-fopenmp", "-I", str(src), str(tmp_path / "first.cpp"), *flags, "-o", str(tmp_path / "first")], check=True)
    seen = [int(subprocess.check_output([str(tmp_path / "first"), *(str(tmp_path / x) for x in ("t.bam", "n.bam", "r.fa")), n], text=True)) for n in ("2", "12")]
    assert seen[0] == seen[1] == 8

