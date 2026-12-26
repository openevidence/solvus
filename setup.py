from __future__ import annotations

import glob
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from setuptools import Extension, find_packages, setup
from setuptools.command.build_ext import build_ext


def _find_cxx() -> str:
    env_cxx = os.environ.get("CXX")
    if env_cxx:
        tok = env_cxx.split()[0]
        if shutil.which(tok):
            return tok
    prefix_bin = Path(sys.prefix) / "bin"
    for cand in (
        "g++",
        "clang++",
        "x86_64-conda-linux-gnu-g++",
        "aarch64-conda-linux-gnu-g++",
        "arm64-apple-darwin20.0.0-clang++",
    ):
        p = prefix_bin / cand
        if p.is_file() and os.access(p, os.X_OK):
            return str(p)
        w = shutil.which(cand)
        if w:
            return w
    return "c++"


def _try_compile_and_link(cxx: str, code: str, extra_flags: list[str]) -> bool:
    with tempfile.TemporaryDirectory(prefix="solvus_probe_") as td:
        src = Path(td) / "probe.cpp"
        exe = Path(td) / "probe"
        src.write_text(code, encoding="utf-8")
        cmd = [cxx, "-std=c++20", "-O2", str(src), "-o", str(exe), *extra_flags]
        try:
            r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=30)
            return r.returncode == 0
        except Exception:
            return False


def has_openmp(cxx: str) -> bool:
    if sys.platform == "darwin" or os.environ.get("SOLVUS_DISABLE_OPENMP") == "1":
        return False
    code = "#include <omp.h>\nint main() { return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    return _try_compile_and_link(cxx, code, ["-fopenmp"])


def probe_htslib(cxx: str) -> tuple[bool, str | None, str | None, list[str]]:
    if os.environ.get("SOLVUS_DISABLE_HTSLIB") == "1":
        return False, None, None, []
    prefixes: list[str] = []
    for p in (os.environ.get("CONDA_PREFIX"), sys.prefix, "/usr/local", "/usr", "/opt/homebrew"):
        if p and p not in prefixes and os.path.isdir(p):
            prefixes.append(p)
    code = (
        "#include <htslib/sam.h>\n"
        "#include <htslib/faidx.h>\n"
        "int main() { const char* v = hts_version(); return v ? 0 : 1; }\n"
    )
    for pref in prefixes:
        inc = os.path.join(pref, "include")
        lib = os.path.join(pref, "lib")
        if not (os.path.isfile(os.path.join(inc, "htslib", "sam.h")) and os.path.isfile(os.path.join(inc, "htslib", "faidx.h"))):
            continue
        for libs in (["hts", "z", "m", "pthread"], ["hts", "m", "pthread"]):
            flags = [f"-I{inc}", f"-L{lib}"] + [f"-l{x}" for x in libs]
            if sys.platform.startswith("linux"):
                flags.append(f"-Wl,-rpath,{lib}")
            if _try_compile_and_link(cxx, code, flags):
                return True, inc, lib, libs
    return False, None, None, []


class SolvusBuildExt(build_ext):
    def build_extensions(self) -> None:
        import pybind11

        cxx = _find_cxx()
        # Ensure compiler respects our discovered C++20 compiler when default g++ is absent.
        if self.compiler.compiler_type == "unix":
            # Ensure setuptools 84+ uses the exact same discovered C++ compiler for probes, compile, and link.
            for attr, default_cmd in (
                ("compiler_cxx", [cxx]),
                ("compiler_so", [cxx, "-fPIC"]),
                ("compiler_so_cxx", [cxx, "-fPIC"]),
                ("linker_so", [cxx, "-shared"]),
                ("linker_so_cxx", [cxx, "-shared"]),
            ):
                if hasattr(self.compiler, attr):
                    cur = getattr(self.compiler, attr, None)
                    cur0 = cur[0] if isinstance(cur, list) and cur else None
                    if not cur0 or not shutil.which(cur0) or os.path.basename(cur0) != os.path.basename(cxx):
                        try:
                            self.compiler.set_executable(attr, list(default_cmd))
                        except Exception:
                            setattr(self.compiler, attr, list(default_cmd))
            # Strip C-only or GCC-only flags that fail under Clang/macOS.
            for attr in ("compiler_so", "compiler_so_cxx", "compiler_cxx"):
                vals = getattr(self.compiler, attr, None)
                if isinstance(vals, list):
                    setattr(self.compiler, attr, [v for v in vals if v not in ("-Wstrict-prototypes", "-fno-merge-constants")])

        omp_ok = has_openmp(cxx)
        hts_ok, hts_inc, hts_lib, hts_libs = probe_htslib(cxx)
        print(f"[solvus build] cxx={cxx} openmp={omp_ok} htslib={hts_ok} (inc={hts_inc}, lib={hts_lib})")

        for ext in self.extensions:
            ext.include_dirs.append(pybind11.get_include())
            ext.include_dirs.append(str(Path(__file__).resolve().parent / "src"))
            compile_args = ["-std=c++20", "-O3", "-ffp-contract=off", "-fno-math-errno", "-fno-trapping-math", "-Wall", "-Wextra", "-Werror", "-fvisibility=hidden"]
            link_args: list[str] = []
            if sys.platform == "darwin":
                compile_args.extend(["-stdlib=libc++", "-mmacosx-version-min=11.0"])
                link_args.extend(["-stdlib=libc++", "-mmacosx-version-min=11.0"])
            if omp_ok:
                compile_args.append("-fopenmp")
                link_args.append("-fopenmp")
                pref_lib = os.path.join(sys.prefix, "lib")
                if sys.platform.startswith("linux") and os.path.isdir(pref_lib):
                    link_args.append(f"-Wl,-rpath,{pref_lib}")
            if hts_ok and hts_inc and hts_lib:
                ext.define_macros.append(("SOLVUS_HAVE_HTSLIB", "1"))
                ext.include_dirs.append(hts_inc)
                ext.library_dirs.append(hts_lib)
                ext.libraries.extend(hts_libs)
                if sys.platform.startswith("linux"):
                    link_args.append(f"-Wl,-rpath,{hts_lib}")
            ext.extra_compile_args = compile_args
            ext.extra_link_args = link_args

        super().build_extensions()


ext_modules = [
    Extension(
        "solvus._core",
        sources=["src/solvus_core/bindings.cpp", "src/solvus_core/ploidy_hmm.cpp", "src/solvus_core/snv_caller.cpp", "src/solvus_core/indel_caller.cpp"],
        depends=sorted(glob.glob("src/solvus_core/*.hpp")),
        language="c++",
    )
]

setup(
    packages=find_packages(where="python"),
    package_dir={"": "python"},
    ext_modules=ext_modules,
    cmdclass={"build_ext": SolvusBuildExt},
    zip_safe=False,
)
