"""Gap evidence must count every independent template even when many look alike."""
from pathlib import Path
import random
import shutil
import subprocess

import pytest

pysam = pytest.importorskip("pysam")


READER = r"""
#include <iostream>
#include "solvus_core/gap_reads.hpp"
int main(int argc, char** argv) {
    using namespace solvus::gap;
    if (argc != 4) return 1;
    Known known;
    Reader input(argv[1], argv[2], argv[3], {{{"example", 0, 180}}}, known, known, 1);
    input.read_again([&](size_t, const std::vector<Window>& windows) {
        for (const Window& w: windows) {
            int count[2][2] = {};
            std::vector<bool> seen(w.text.size(), false);
            for (const Molecule& m: w.molecule) {
                seen.at(m.text) = true;
                count[m.library][m.text != 0] += m.n;
            }
            std::cout << count[0][0] << ' ' << count[0][1] << ' ' << count[1][0] << ' ' << count[1][1] << ' '
                      << std::count(seen.begin(), seen.end(), true) << '\n';
        }
    });
}
"""


def compile_reader(root, folder):
    cxx = shutil.which('g++')
    pkg = shutil.which('pkg-config')
    if not cxx or not pkg or subprocess.run([pkg, '--exists', 'htslib']).returncode:
        pytest.skip('requires g++ and htslib development files')
    flags = subprocess.check_output([pkg, '--cflags', '--libs', 'htslib'], text=True).split()
    source = folder / 'depth.cpp'
    source.write_text(READER)
    tool = folder / 'depth'
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags, '-o', str(tool)], check=True)
    return tool


def specimen(folder, name, ref_count, alt_count, diverse=False):
    dna = ''.join(random.Random(505).choices('ACGT', k=180))
    middle = 90
    insert = next(c for c in 'ACGT' if c not in dna[middle-1:middle+1])
    ref = folder / 'ref.fa'
    if not ref.exists():
        ref.write_text('>example\n' + dna + '\n')
        pysam.faidx(str(ref))
    path = folder / f'{name}.bam'
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': len(dna)}]}
    with pysam.AlignmentFile(str(path), 'wb', header=header) as bam:
        for alt, count in enumerate((ref_count, alt_count)):
            read = pysam.AlignedSegment(bam.header)
            read.reference_id = 0
            read.reference_start = 0
            read.mapping_quality = 60
            read.flag = 0
            read.query_sequence = dna[:middle] + insert * alt + dna[middle:]
            read.query_qualities = [40] * (len(dna) + alt)
            read.cigarstring = '90M1I90M' if alt else '180M'
            for i in range(count):
                if alt and diverse:
                    letters = ''.join('ACGT'[(i >> (2 * j)) & 3] for j in range(8))
                    read.query_sequence = dna[:middle] + letters + dna[middle:]
                    read.query_qualities = [40] * len(read.query_sequence)
                    read.cigarstring = '90M8I90M'
                read.query_name = f'{name}_{alt}_{i}'
                bam.write(read)
    pysam.index(str(path))
    return path, ref


def totals(tool, tumour, normal, ref):
    result = subprocess.check_output([str(tool), str(tumour), str(normal), str(ref)], text=True)
    return [list(map(int, line.split())) for line in result.splitlines()]


def test_independent_templates_survive_gap_aggregation(tmp_path):
    program = compile_reader(Path(__file__).resolve().parents[1], tmp_path)
    n = 1 << 16
    normal, ref = specimen(tmp_path, 'normal', n, 0)
    tumour, _ = specimen(tmp_path, 'tumour', 23, n + 1)
    assert totals(program, tumour, normal, ref) == [[23, n + 1, n, 0, 2]]
    assert totals(program, normal, tumour, ref) == [[n, 0, 23, n + 1, 2]]


def test_distinct_insertions_retain_their_molecules(tmp_path):
    program = compile_reader(Path(__file__).resolve().parents[1], tmp_path)
    normal, ref = specimen(tmp_path, 'normal', 180, 0)
    for n in (4**8 - 2, 4**8):
        tumour, _ = specimen(tmp_path, 'tumour', 23, n, diverse=True)
        assert totals(program, tumour, normal, ref) == [[23, n, 180, 0, n + 1]]
        assert totals(program, normal, tumour, ref) == [[180, 0, 23, n, n + 1]]
