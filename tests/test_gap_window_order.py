"""Distinct hypotheses at the same interval keep the order within their tile."""
from pathlib import Path
import shutil
import subprocess

import pytest

pysam = pytest.importorskip('pysam')


MEASURE = r"""
#include <iostream>
#include "solvus_core/gap_reads.hpp"

int main(int argc, char** argv) {
    if (argc != 5) return 1;
    using namespace solvus::gap;
    const Known empty;
    Reader reader(argv[1], argv[2], argv[3], {{{"example", 0, std::stoll(argv[4])}}}, empty, empty, 1);
    for (const auto& w : reader.sample()) {
        if (!w.long_gap) continue;
        if (w.text.size() != 2 || !w.text[0].empty()) return 2;
        std::cout << w.from << ' ' << w.to << ' ' << w.text[1].size() << '\n';
    }
}
"""


def test_several_insertions_at_one_breakpoint(tmp_path):
    cxx, pkg = shutil.which('g++'), shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    root = Path(__file__).resolve().parents[1]
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    source, exe = tmp_path / 'sample.cpp', tmp_path / 'sample'
    source.write_text(MEASURE)
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags,
                    '-o', str(exe)], check=True)

    # All insertions have exactly the same anchor and no shared bases with the reference.
    # Equal coordinates within the tile are ordered by their inserted strings, not read order.
    sizes = (61, 103, 159)
    sites = list(range(200, 5000, 200))
    length = sites[-1] + 200
    ref = tmp_path / 'seq.fa'
    ref.write_text('>example\n' + 'A' * length + '\n')
    pysam.faidx(str(ref))
    header = {'HD': {'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': length}]}
    paths = [tmp_path / 't.bam', tmp_path / 'n.bam']
    for path, forms in zip(paths, [sizes[::-1], (0,)]):
        with pysam.AlignmentFile(path, 'wb', header=header) as bam:
            for site in sites:
                for extra in forms:
                    for i in range(6):
                        a = pysam.AlignedSegment(bam.header)
                        a.query_name = f'{path.stem}_{site}_{extra}_{i}'
                        a.reference_id = 0
                        a.reference_start = site - 50
                        a.mapping_quality = 60
                        a.cigarstring = f'50M{extra}I50M' if extra else '100M'
                        a.query_sequence = 'A' * 50 + 'C' * extra + 'A' * 50
                        a.query_qualities = [36] * (100 + extra)
                        bam.write(a)
        pysam.index(str(path))
    actual = subprocess.check_output([exe, *paths, ref, str(length)], text=True)
    rows = [tuple(map(int, line.split())) for line in actual.splitlines()]
    expected = [(site, site, n) for site in sites for n in sizes]
    assert sorted(rows) == expected
    assert rows == expected
