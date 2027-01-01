#!/usr/bin/env bash
# Builds static libdeflate and htslib into $SOLVUS_HTSLIB_DIR, for wheels that bring htslib along.
# On Linux, auditwheel then copies the system's libbz2, liblzma and libgomp into the wheel; on macOS liblzma is linked statically.
set -euo pipefail

PREFIX="${SOLVUS_HTSLIB_DIR:?set SOLVUS_HTSLIB_DIR to the folder to install into}"
if [ -f "${PREFIX}/lib/libhts.a" ] && [ -f "${PREFIX}/htslib_libs.txt" ]; then
    echo "Using the static htslib in ${PREFIX}"
    exit 0
fi

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/htslib-build.XXXXXX")"
trap 'rm -rf "${WORK_DIR}"' EXIT
JOBS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"

fetch() {  # url, sha256, file
    curl -fsSL --retry 3 -o "$3" "$1"
    local actual
    if command -v sha256sum >/dev/null 2>&1; then actual="$(sha256sum "$3")"; else actual="$(shasum -a 256 "$3")"; fi
    if [ "${actual%% *}" != "$2" ]; then
        echo "ERROR: $1: expected SHA-256 $2, got ${actual%% *}" >&2
        exit 1
    fi
}

cd "${WORK_DIR}"
fetch https://github.com/ebiggers/libdeflate/releases/download/v1.22/libdeflate-1.22.tar.gz 7834d9adbc9a809e0fb0d7b486060a9ae5f7819eb7f55bb8c22b10d7b3bed8da deflate.tar.gz
fetch https://github.com/samtools/htslib/releases/download/1.21/htslib-1.21.tar.bz2 84b510e735f4963641f26fd88c8abdee81ff4cb62168310ae716636aac0f1823 htslib.tar.bz2
tar -xzf deflate.tar.gz
tar -xjf htslib.tar.bz2

cmake -S libdeflate-1.22 -B deflate-build -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DCMAKE_INSTALL_PREFIX="${PREFIX}" \
    -DCMAKE_INSTALL_LIBDIR=lib -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
cmake --build deflate-build -j "${JOBS}"
cmake --install deflate-build

cd htslib-1.21
CPPFLAGS="-I${PREFIX}/include ${CPPFLAGS:-}"
LDFLAGS="-L${PREFIX}/lib ${LDFLAGS:-}"
if [ "$(uname -s)" = "Darwin" ] && command -v brew >/dev/null 2>&1 && XZ="$(brew --prefix xz 2>/dev/null)"; then
    CPPFLAGS="${CPPFLAGS} -I${XZ}/include"
    LDFLAGS="${LDFLAGS} -L${XZ}/lib"
fi
./configure --prefix="${PREFIX}" --disable-libcurl --disable-gcs --disable-s3 --disable-plugins --with-libdeflate \
    CFLAGS="-O3 -fPIC" CPPFLAGS="${CPPFLAGS}" LDFLAGS="${LDFLAGS}"
make -j "${JOBS}" lib-static
mkdir -p "${PREFIX}/lib" "${PREFIX}/include/htslib"
cp libhts.a "${PREFIX}/lib/"
if [ -n "${XZ:-}" ]; then cp "${XZ}/lib/liblzma.a" "${PREFIX}/lib/"; fi
cp htslib/*.h "${PREFIX}/include/htslib/"
echo "hts deflate bz2 lzma z m pthread" > "${PREFIX}/htslib_libs.txt"
echo "Installed static htslib 1.21 into ${PREFIX}"
