"""A worker's window boundary is a function of overlapping alignments."""
from pathlib import Path
import shutil
import subprocess

import pytest

pysam = pytest.importorskip('pysam')


MEASURE = r"""
#include <iostream>
#include "solvus_core/noise_reads.hpp"

using namespace solvus::noise;

template<class W> void release(W& w) {
    if constexpr (requires { w.live; })
        for (int l = 0; l < 2; ++l) w.stream[l].restore_buffer(w.reads[l]);
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    Alignments files[2] = {Alignments(argv[1], argv[3]), Alignments(argv[2], argv[3])};
    Worker w(argv[1], argv[2], argv[3], files);
    for (auto& s : w.stream) s.seek("example", 0, 220);
    int64_t low, high;
    while (std::cin >> low >> high) {
        while (low < high) {
            int64_t end = high;
            for (auto& s : w.stream) end = s.read_until(low, end, low + 1, 12);
            if (end <= low || end > high) return 2;
            const Interval part{"example", low, end};
            w.ref.fetch(w.fasta.get(), part.chrom, low - kMargin, end + kMargin);
            for (int l = 0; l < 2; ++l) w.stream[l].take(part, w.ref, w.reads[l], true);
            std::cout << low << ' ' << end << ' ' << w.reads[0].reads.size()
                      << ' ' << w.reads[1].reads.size() << '\n';
            release(w);
            for (int l = 0; l < 2; ++l) w.stream[l].give_back(w.reads[l], true, 12);
            low = end;
        }
    }
}
"""


@pytest.fixture(scope='module')
def measure(tmp_path_factory):
    cxx, pkg = shutil.which('g++'), shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    root = Path(__file__).resolve().parents[1]
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    folder = tmp_path_factory.mktemp('reader')
    source, exe = folder / 'read.cpp', folder / 'observe'
    source.write_text(MEASURE)
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags,
                    '-o', str(exe)], check=True)
    ref = folder / 'seq.fa'
    ref.write_text('>example\n' + 'A' * 220 + '\n')
    pysam.faidx(str(ref))

    def run(reads, windows, partner=()):
        header = {'HD': {'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': 220}]}
        paths = [folder / 'first.bam', folder / 'second.bam']
        for path, library in zip(paths, (reads, partner)):
            with pysam.AlignmentFile(path, 'wb', header=header) as bam:
                for i, (p, n) in enumerate(library):
                    a = pysam.AlignedSegment(bam.header)
                    a.query_name = f'{path.stem}_{p}_{i}'
                    a.reference_id = 0
                    a.reference_start = p
                    a.mapping_quality = 60
                    a.cigarstring = f'{n}M'
                    a.query_sequence = 'A' * n
                    a.query_qualities = [36] * n
                    bam.write(a)
            pysam.index(str(path))
        query = ''.join(f'{a} {b}\n' for a, b in windows)
        answer = subprocess.check_output([exe, *paths, ref], text=True, input=query)
        return [tuple(map(int, row.split())) for row in answer.splitlines()]

    return run


def test_last_start_can_use_its_longest_alignment_last(measure):
    # The final alignment may exceed the budget, but a start cannot be split.
    for a, b in [(3, 31), (31, 3)]:
        rows = measure([(25, a), (25, b), (66, 9)], [(0, 220)])
        assert rows == [(0, 66, 2, 0), (66, 220, 1, 0)]
    # The partner cuts earlier. The rejected start stays pending.
    rows = measure([(50, 15), (50, 21), (95, 3)], [(0, 220)], [(10, 15), (20, 1)])
    assert rows == [(0, 20, 0, 1), (20, 50, 0, 2), (50, 95, 2, 0), (95, 220, 1, 0)]


def test_gap_discards_expired_footprint(measure):
    # The read crossing the first end has expired by the next interval.
    rows = measure([(5, 40), (105, 11), (138, 9), (177, 8)], [(0, 20), (70, 220)])
    assert rows == [(0, 20, 1, 0), (70, 177, 2, 0), (177, 220, 1, 0)]
