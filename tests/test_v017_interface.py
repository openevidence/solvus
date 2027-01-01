"""What a user meets: lists of known variants, genotypes in the output, the command line, and refusals before any work."""
from __future__ import annotations

import gzip
import importlib
import json
import os
import runpy
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest
from test_v017_inputs import run_setup_py

import solvus
from solvus._io import CorruptInputError, InputMissingError, build_vcf_v43

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def data(tmp_path_factory: pytest.TempPathFactory) -> dict:
    made = runpy.run_path(str(ROOT / "benchmarks" / "reproduce.py"))["_build_synthetic_pair"](tmp_path_factory.mktemp("pair"))
    made["ref"] = pysam.FastaFile(made["ref_fasta"]).fetch("chr1")
    return made


def _solvus(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-m", "solvus.cli", *args], capture_output=True, text=True)


def _call(data: dict, out: Path, *more: str) -> list[str]:
    return ["call", "--tumor", data["tumor_bam"], "--normal", data["normal_a"], "--ref", data["ref_fasta"], "-o", str(out), *more]


def test_listed_alleles_are_judged_by_their_frequency(data: dict, tmp_path: Path) -> None:
    """AC and AN give the frequency where AF is absent; an allele listed without either is not taken for a common one."""
    ref = data["ref"]
    alt = {p: "ACGT"[("ACGT".index(ref[p]) + 2) % 4] for p in (12_000, 24_000, 36_000, 48_000, 60_000)}
    other = "ACGT"[("ACGT".index(ref[48_000]) + 1) % 4]
    listed = [(12_000, alt[12_000], "AC=1;AN=1000000"), (24_000, alt[24_000], "AF=."), (36_000, alt[36_000], "AF=0.25"),
              (48_000, f"{other},{alt[48_000]}", "AC=500,1;AN=100000"), (60_000, alt[60_000], "AC=400;AN=1000")]
    vcf = tmp_path / "known.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(f"chr1\t{p + 1}\t.\t{ref[p]}\t{a}\t.\t.\t{i}\n" for p, a, i in listed))
    solvus.call_somatic(data["tumor_bam"], data["ref_fasta"], str(tmp_path / "o"), normal_bam=data["normal_a"], germline_vcf=str(vcf), threads=2)
    told = {r.pos - 1: list(r.filter)[0] for r in pysam.VariantFile(str(tmp_path / "o" / "somatic.vcf.gz")) if r.pos - 1 in alt}
    assert told == {12_000: "PASS", 24_000: "PASS", 36_000: "GERMLINE", 48_000: "PASS", 60_000: "GERMLINE"}


@pytest.mark.parametrize("which", ["--germline-vcf", "--pon-vcf", "--phased-vcf"])
def test_a_list_that_is_no_vcf_is_refused_before_the_alignments_are_read(data: dict, tmp_path: Path, which: str) -> None:
    title = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    whole = gzip.compress((title + "".join(f"chr1\t{i}\t.\tA\tC\t.\t.\tAF=0.1\n" for i in range(1, 5000))).encode())
    broken = {"words.vcf": b"hello, this is not a VCF\njust text\n", "headless.vcf": b"chr1\t100\t.\tA\tC\t.\t.\tAF=0.5\n",
              "malformed.vcf": (title + "chr1 100 . A C\n").encode(), "cut.vcf.gz": whole[: len(whole) // 2], "empty.vcf": b""}
    for name, content in broken.items():
        (tmp_path / name).write_bytes(content)
        p = _solvus(*_call(data, tmp_path / "o", which, str(tmp_path / name)))
        assert p.returncode == 2 and p.stderr.startswith("solvus: ") and not (tmp_path / "o").exists(), (name, p.stderr)


def test_genotypes_agree_with_the_counts_beside_them() -> None:
    base = {"chrom": "chr1", "pos1": 10, "ref": "A", "alt": "G", "log_bf": 9.0, "post": 0.99, "ccf": None, "mult": None,
            "f1r2": 1, "f2r1": 1, "fwd": 1, "rev": 1, "duplex": 0}
    rows = [("PASS", 30, 10, 0.25, 40, 0, "0/1", "0/0"), ("PASS", 0, 60, 1.0, 50, 0, "1/1", "0/0"), ("GERMLINE", 0, 60, 1.0, 60, 60, "1/1", "1/1"),
            ("GERMLINE", 30, 30, 0.5, 60, 28, "0/1", "0/1"), ("ARTIFACT_ORIENT", 50, 10, 0.17, 40, 1, "0/0", "0/0"), ("PASS", 30, 10, 0.25, 0, 0, "0/1", "./.")]
    made = [{**base, "filter": f, "t_ref": r, "t_alt": a, "dp": r + a, "vaf": v, "ndp": nd, "nad": na} for f, r, a, v, nd, na, _, _ in rows]
    lines = [x.split("\t") for x in build_vcf_v43([("chr1", 100)], made, tumor_sample="T", normal_sample="N").splitlines() if x[0] != "#"]
    assert [(x[9].split(":")[0], x[10].split(":")[0]) for x in lines] == [(t, n) for *_, t, n in rows]


def test_command_line_refuses_what_cannot_work_before_it_starts(data: dict, tmp_path: Path) -> None:
    (tmp_path / "file").write_text("keep")
    for more in (["--threads", "0"], ["--threads", "-5"], ["--region", "chr1:abc-def"], ["--region", "chr1:-10-100"], ["-o", str(tmp_path / "file")], ["-o", "-"]):
        p = subprocess.run([sys.executable, "-m", "solvus.cli", *_call(data, tmp_path / "o"), *more], capture_output=True, text=True, cwd=tmp_path)
        assert p.returncode == 2 and "Traceback" not in p.stderr and "invalid literal" not in p.stderr, (more, p.stderr)
    assert (tmp_path / "file").read_text() == "keep" and not (tmp_path / "-").exists() and not (tmp_path / "o").exists()
    (tmp_path / "s").mkdir()
    os.symlink(tmp_path / "file", tmp_path / "s" / "somatic.vcf.gz.csi")
    assert _solvus(*_call(data, tmp_path / "s")).returncode == 4


def test_command_line_tells_its_version_and_every_option() -> None:
    p = _solvus("--version")
    assert p.returncode == 0 and solvus.__version__ in p.stdout
    parser = importlib.import_module("solvus.cli")._parser()
    commands = next(a for a in parser._actions if a.dest == "cmd").choices
    assert all(a.help for c in commands.values() for a in c._actions) and all("-o" in c._option_string_actions for c in commands.values())


def _panel() -> dict[str, np.ndarray]:
    seg = np.repeat(np.arange(4, dtype=np.int32), 50)
    return {"seg_lrr": np.zeros(4), "seg_weights": np.ones(4), "snp_seg": seg, "snp_dp_t": np.full(seg.size, 40, np.int32), "snp_alt_t": np.full(seg.size, 20, np.int32)}


def test_json_goes_to_standard_output_when_asked(tmp_path: Path) -> None:
    np.savez(tmp_path / "p.npz", **_panel())
    p = subprocess.run([sys.executable, "-m", "solvus.cli", "ploidy", "--input", "p.npz", "-o", "-"], capture_output=True, text=True, cwd=tmp_path)
    assert p.returncode == 0 and json.loads(p.stdout)["ploidy"] == 2.0 and not (tmp_path / "-").exists()


@pytest.mark.parametrize("name,value", [("snp_dp_t", -10), ("snp_alt_t", -1), ("snp_alt_t", 50), ("snp_seg", 4), ("snp_seg", -1)])
def test_impossible_counts_and_segments_are_refused(name: str, value: int) -> None:
    panel = _panel()
    panel[name] = panel[name].copy()
    panel[name][7] = value
    with pytest.raises(ValueError, match="snp_"):
        solvus.infer_cnv_ploidy(**panel)


@pytest.mark.parametrize("absent", [".fai", ".gzi"])
def test_compressed_reference_needs_both_indexes_and_none_is_written(data: dict, tmp_path: Path, absent: str) -> None:
    fa = tmp_path / "r.fa.gz"
    pysam.tabix_compress(data["ref_fasta"], str(fa), force=True)
    pysam.faidx(str(fa))
    os.unlink(str(fa) + absent)
    with pytest.raises(InputMissingError, match="samtools faidx"):
        solvus.call_somatic(data["tumor_bam"], str(fa), str(tmp_path / "o"), normal_bam=data["normal_a"], threads=1)
    assert not os.path.exists(str(fa) + absent)


def test_refused_lists_stay_corrupt_inputs_in_python(data: dict, tmp_path: Path) -> None:
    (tmp_path / "x.vcf").write_text("not a list\n")
    with pytest.raises(CorruptInputError, match="Not a VCF"):
        solvus.call_somatic(data["tumor_bam"], data["ref_fasta"], str(tmp_path / "o"), normal_bam=data["normal_a"], pon_vcf=str(tmp_path / "x.vcf"), threads=1)


def test_a_build_without_openmp_says_so_once(data: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture) -> None:
    monkeypatch.setattr(solvus._core, "HAVE_OPENMP", False)
    said = solvus.call_somatic(data["tumor_bam"], data["ref_fasta"], str(tmp_path / "o"), normal_bam=data["normal_a"], region="chr1:1-20000", threads=2)
    assert capsys.readouterr().err.count("no OpenMP") == 1 and any("no OpenMP" in w for w in said["diagnostics"]["warnings"])


def test_macos_builds_use_libomp(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    made, _ = run_setup_py(monkeypatch)
    (tmp_path / "include").mkdir()
    (tmp_path / "include" / "omp.h").touch()
    monkeypatch.setattr(sys, "platform", "darwin")
    monkeypatch.setenv("SOLVUS_LIBOMP_DIR", str(tmp_path))
    flags = made["openmp_flags"]
    monkeypatch.setitem(flags.__globals__, "_try_compile_and_link", lambda cxx, code, given: "-Xpreprocessor" in given)  # as Apple's clang
    compile_with, link_with = flags("clang++")
    assert compile_with == ["-Xpreprocessor", "-fopenmp", f"-I{tmp_path}/include"] and "-lomp" in link_with and f"-L{tmp_path}/lib" in link_with
    monkeypatch.setenv("SOLVUS_LIBOMP_DIR", str(tmp_path / "none"))
    monkeypatch.setitem(flags.__globals__, "_try_compile_and_link", lambda cxx, code, given: False)
    assert flags("clang++") is None
