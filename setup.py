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


def openmp_flags(cxx: str) -> tuple[list[str], list[str]] | None:
    """Flags to compile and to link with OpenMP, or None where there is none.

    Apple's clang has no OpenMP runtime of its own; it uses LLVM's libomp, as Homebrew installs it."""
    if os.environ.get("SOLVUS_DISABLE_OPENMP") == "1":
        return None
    ways = [(["-fopenmp"], ["-fopenmp"])]
    if sys.platform == "darwin":
        folders = [os.environ.get("SOLVUS_LIBOMP_DIR"), sys.prefix, "/opt/homebrew/opt/libomp", "/usr/local/opt/libomp"]
        if shutil.which("brew"):
            r = subprocess.run(["brew", "--prefix", "libomp"], capture_output=True, text=True)
            folders.insert(1, r.stdout.strip() if r.returncode == 0 else None)
        for d in folders:
            if d and os.path.isfile(os.path.join(d, "include", "omp.h")):
                ways.append((["-Xpreprocessor", "-fopenmp", f"-I{d}/include"], [f"-L{d}/lib", f"-Wl,-rpath,{d}/lib", "-lomp"]))
    code = "#include <omp.h>\nint main() { return omp_get_max_threads() > 0 ? 0 : 1; }\n"
    return next((w for w in ways if _try_compile_and_link(cxx, code, w[0] + w[1])), None)


def probe_htslib(cxx: str) -> tuple[bool, str | None, str | None, list[str]]:
    if os.environ.get("SOLVUS_DISABLE_HTSLIB") == "1":
        return False, None, None, []
    static = os.environ.get("SOLVUS_HTSLIB_DIR")
    if static:  # made by scripts/build_htslib.sh, for wheels
        libs = Path(static, "htslib_libs.txt").read_text(encoding="utf-8").split()
        return True, os.path.join(static, "include"), os.path.join(static, "lib"), libs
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
    # Fallback: try pkg-config --cflags/--libs htslib, then pysam bundled htslib headers + libchtslib
    if shutil.which("pkg-config"):
        try:
            cf = subprocess.check_output(["pkg-config", "--cflags", "htslib"], text=True, stderr=subprocess.DEVNULL).split()
            lf = subprocess.check_output(["pkg-config", "--libs", "htslib"], text=True, stderr=subprocess.DEVNULL).split()
            if _try_compile_and_link(cxx, code, cf + lf + ["-lm", "-lpthread"]):
                inc_d = next((x[2:] for x in cf if x.startswith("-I")), "/usr/include")
                lib_d = next((x[2:] for x in lf if x.startswith("-L")), "/usr/lib")
                libs_l = [x[2:] for x in lf if x.startswith("-l")] or ["hts", "z", "m", "pthread"]
                return True, inc_d, lib_d, libs_l
        except Exception:
            pass
    try:
        import pysam
        p_incs = [d for d in pysam.get_include() if os.path.isfile(os.path.join(d, "htslib", "sam.h")) and os.path.isfile(os.path.join(d, "htslib", "faidx.h"))]
        all_plibs = pysam.get_libraries()
        p_libs = [x for x in all_plibs if "chtslib" in os.path.basename(x)] or all_plibs
        if p_incs and p_libs:
            p_inc = p_incs[0]
            p_lib_path = p_libs[0]
            p_lib_dir = os.path.dirname(p_lib_path)
            p_lib_file = os.path.basename(p_lib_path)
            sh_code = (
                "#include <htslib/sam.h>\n"
                "#include <htslib/faidx.h>\n"
                "extern \"C\" const char* solvus_hts_probe() { return hts_version(); }\n"
            )
            flags = ["-shared", "-fPIC", f"-I{p_inc}", p_lib_path, "-lz", "-lm", "-lpthread"]
            if sys.platform.startswith("linux"):
                flags.extend(["-Wl,--allow-shlib-undefined", f"-Wl,-rpath,{p_lib_dir}"])
            elif sys.platform == "darwin":
                flags.extend(["-undefined", "dynamic_lookup", f"-Wl,-rpath,{p_lib_dir}"])
            if _try_compile_and_link(cxx, sh_code, flags):
                return True, p_inc, p_lib_dir, [f":{p_lib_file}", "z", "m", "pthread"]
    except Exception:
        pass
    return False, None, None, []


class SolvusBuildExt(build_ext):
    def build_extensions(self) -> None:
        import pybind11

        cxx = _find_cxx()
        # On macOS an extension leaves Python's own symbols to be found when it is loaded
        shared = ["-bundle", "-undefined", "dynamic_lookup"] if sys.platform == "darwin" else ["-shared"]
        # Ensure compiler respects our discovered C++20 compiler when default g++ is absent.
        if self.compiler.compiler_type == "unix":
            # Ensure setuptools 84+ uses the exact same discovered C++ compiler for probes, compile, and link.
            for attr, default_cmd in (
                ("compiler_cxx", [cxx]),
                ("compiler_so", [cxx, "-fPIC"]),
                ("compiler_so_cxx", [cxx, "-fPIC"]),
                ("linker_so", [cxx, *shared]),
                ("linker_so_cxx", [cxx, *shared]),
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

        openmp = openmp_flags(cxx)
        if openmp is None:
            print("[solvus build] warning: no OpenMP found, so SOLVUS will use one thread" + (" (brew install libomp)" if sys.platform == "darwin" else ""))
        hts_ok, hts_inc, hts_lib, hts_libs = probe_htslib(cxx)
        print(f"[solvus build] cxx={cxx} openmp={openmp is not None} htslib={hts_ok} (inc={hts_inc}, lib={hts_lib})")
        if not hts_ok and os.environ.get("SOLVUS_ALLOW_NO_HTSLIB") != "1":
            raise RuntimeError(
                "SOLVUS requires htslib development headers and library (libhts) to build the C++20 "
                "somatic SNV/indel/CNV/SV engine. Install htslib first:\n"
                "  Debian/Ubuntu: sudo apt-get install libhts-dev\n"
                "  macOS:         brew install htslib\n"
                "  Conda:         conda install -c bioconda htslib\n"
                "Refusing to silently build a degraded fallback without htslib."
            )

        for ext in self.extensions:
            ext.include_dirs.append(pybind11.get_include())
            ext.include_dirs.append(str(Path(__file__).resolve().parent / "src"))
            compile_args = ["-std=c++20", "-O3", "-ffp-contract=off", "-fno-math-errno", "-fno-trapping-math", "-Wall", "-Wextra", "-fvisibility=hidden"]
            if os.environ.get("SOLVUS_WERROR") == "1":  # for our own checks: a newer compiler may warn of more
                compile_args.append("-Werror")
            link_args: list[str] = []
            if sys.platform == "darwin":
                oldest = "-mmacosx-version-min=" + os.environ.get("MACOSX_DEPLOYMENT_TARGET", "11.0")
                compile_args.extend(["-stdlib=libc++", oldest])
                link_args.extend(["-stdlib=libc++", oldest, "-undefined", "dynamic_lookup"])
            if openmp is not None:
                compile_args.extend(openmp[0])
                link_args.extend(openmp[1])
                pref_lib = os.path.join(sys.prefix, "lib")
                if sys.platform.startswith("linux") and os.path.isdir(pref_lib):
                    link_args.append(f"-Wl,-rpath,{pref_lib}")
            if hts_ok and hts_inc and hts_lib:
                ext.define_macros.append(("SOLVUS_HAVE_HTSLIB", "1"))
                ext.include_dirs.append(hts_inc)
                ext.library_dirs.append(hts_lib)
                for lb in hts_libs:
                    if lb.startswith(":"):
                        link_args.append(os.path.join(hts_lib, lb[1:]))
                        if "chtslib" in lb:
                            if sys.platform.startswith("linux"):
                                link_args.append("-Wl,--allow-shlib-undefined")
                    else:
                        ext.libraries.append(lb)
                if not os.environ.get("SOLVUS_HTSLIB_DIR"):
                    link_args.append(f"-Wl,-rpath,{hts_lib}")
            link_args.append("-Wl,-x" if sys.platform == "darwin" else "-Wl,-s")
            ext.extra_compile_args = compile_args
            ext.extra_link_args = link_args

        super().build_extensions()


ext_modules = [
    Extension(
        "solvus._core",
        sources=["src/solvus_core/bindings.cpp", "src/solvus_core/karyotype.cpp", "src/solvus_core/ploidy_hmm.cpp", "src/solvus_core/snv_caller.cpp", "src/solvus_core/snv_mixture.cpp", "src/solvus_core/indel_caller.cpp"],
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
