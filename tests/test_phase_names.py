"""Template names are local to one sample, including for haplotype votes."""
from pathlib import Path
import random
import shutil
import subprocess

import pytest

pysam = pytest.importorskip("pysam")


MEASURE = r"""
#include <iostream>
#include "solvus_core/gap_reads.hpp"
int main(int argc, char** argv) {
    if (argc != 4) return 1;
    using namespace solvus::gap;
    Known known;
    Known doubtful; Reader input(argv[1], argv[2], argv[3], {{{"example", 0, 180}}}, known, doubtful, 1);
    input.read_again([&](size_t, const std::vector<Window>& windows) {
        for (const Window& w : windows)
            for (const Molecule& m : w.molecule)
                std::cout << int(m.library) << ' ' << (m.text != 0) << ' ' << int(m.copy) << ' ' << int(m.votes)
                          << ' ' << m.n << '\n';
    });
}
"""


def build(root, work):
    import os
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        pytest.skip("requires C++20 compiler")
    flags = None
    pkg = shutil.which("pkg-config")
    if pkg and subprocess.run([pkg, "--exists", "htslib"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0:
        flags = subprocess.check_output([pkg, "--cflags", "--libs", "htslib"], text=True).split()
    else:
        for pref in (os.environ.get("CONDA_PREFIX"), "/usr/local", "/usr", "/opt/homebrew"):
            if pref and os.path.isfile(os.path.join(pref, "include", "htslib", "sam.h")):
                flags = [f"-I{pref}/include", f"-L{pref}/lib", "-lhts", "-lz", "-lm", "-lpthread"]
                break
    if not flags:
        pytest.skip("requires htslib development files")
    source = work / 'phase.cpp'
    source.write_text(MEASURE)
    result = work / 'phase'
    subprocess.run([cxx, '-std=c++20', '-O2', '-I', str(root / 'src'), str(source), *flags, '-o', str(result)], check=True)
    return result


def inputs(folder):
    dna = ''.join(random.Random(505).choices('ACGT', k=180))
    alt = next(x for x in 'ACGT' if x != dna[30])
    insert = next(x for x in 'ACGT' if x not in dna[89:91])
    ref = folder / 'genome.fa'
    ref.write_text('>example\n' + dna + '\n')
    pysam.faidx(str(ref))
    paths = {}
    for name, prefix, reverse in (('tumour', 't', False), ('separate', 'n', False), ('same', 't', False), ('opposite', 't', True)):
        path = folder / (name + '.bam')
        header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'example', 'LN': len(dna)}]}
        with pysam.AlignmentFile(str(path), 'wb', header=header) as bam:
            for i in range(48):
                marker = i % 2
                gap = bool(marker and name == 'tumour')
                read = pysam.AlignedSegment(bam.header)
                read.reference_id = 0
                read.reference_start = 0
                read.mapping_quality = 60
                read.flag = 16 if (i // 2) % 2 else 0
                text = dna[:30] + alt + dna[31:] if marker else dna
                read.query_sequence = text[:90] + insert + text[90:] if gap else text
                read.query_qualities = [40] * (len(text) + gap)
                read.cigarstring = '90M1I90M' if gap else '180M'
                read.query_name = f'{prefix}{i ^ reverse:02d}'
                bam.write(read)
        pysam.index(str(path))
        paths[name] = path
    return ref, paths


def counts(program, ref, tumour, normal):
    output = subprocess.check_output([str(program), str(tumour), str(normal), str(ref)], text=True)
    totals = {}
    for line in output.splitlines():
        lib, gap, copy, votes, n = map(int, line.split())
        key = (lib, gap, copy, votes)
        totals[key] = totals.get(key, 0) + n
    return totals


def test_phase_votes_belong_to_their_sample(tmp_path):
    program = build(Path(__file__).resolve().parents[1], tmp_path)
    ref, paths = inputs(tmp_path)
    # Only one inherited marker, hence exactly one vote per molecule.
    expected = {(0, 0, 2, 0): 24, (0, 1, 1, 0): 24, (1, 0, 2, 0): 24, (1, 0, 1, 0): 24}
    for key in ('separate', 'opposite', 'same'):
        assert counts(program, ref, paths['tumour'], paths[key]) == expected
        assert counts(program, ref, paths[key], paths['tumour']) == {(1 - lib, g, c, v): n for (lib, g, c, v), n in expected.items()}
