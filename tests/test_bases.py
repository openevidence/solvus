"""Changed bases told by one model: how often a molecule is misread, and as what."""
from __future__ import annotations

import pytest

from sequencer import sample
from test_v090 import calls, passed


@pytest.mark.parametrize("damaged", [(0.02, 0.0), (0.0, 0.02)])
def test_what_is_misread_is_the_base_that_the_person_has(tmp_path, damaged):
    """The same person twice; in one library cytosines are read as thymines, as after formalin. Where the reference has another
    base than both copies of the person, these are thymines at a place of an adenine, and as common as anywhere"""
    s = sample(61, size=400_000, depth=(100, 100), repeats=0, het=4e-3, damaged=damaged)
    assert not passed(calls(s, tmp_path))


def test_new_bases_are_found_among_damaged_ones(tmp_path):
    s = sample(62, size=400_000, depth=(100, 100), repeats=0, het=4e-3, snvs=100, share=0.3, damaged=(0.02, 0.0))
    found = passed(calls(s, tmp_path))
    assert found <= s.truth
    assert len(found) >= 0.9 * len(s.truth)

def test_uniform_q30_tumor_against_q37_normal_calls_snvs_with_zero_null_fps(tmp_path):
    """A tumor library with uniform Q30 (or missing QUAL='*') paired against a higher-Phred Q37 normal must calibrate base-quality preferences within each library rather than treating all tumor bases as low-BQ artifacts."""
    import gzip
    import numpy as np
    import pysam
    import solvus

    rng = np.random.default_rng(1301)
    L = 200_000
    bases = np.frombuffer(b"ACGT", np.uint8)
    ref = bases[rng.integers(0, 4, L)]
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(ref.tobytes().decode()[i : i + 80] for i in range(0, L, 80)) + "\n")
    pysam.faidx(str(fa))

    sites = np.arange(3000, L - 3000, 3200)[:50]
    alt_hap = ref.copy()
    truth = {}
    for p in sites:
        choices = [b for b in bases if b != ref[p]]
        alt_hap[p] = rng.choice(choices)
        truth[int(p) + 1] = chr(alt_hap[p])

    hdr = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": L}], "RG": [{"ID": "1", "SM": "S"}]}
    def write_lib(path, haps, weights, depth, phred):
        u = str(path) + ".u.bam"
        qs = pysam.qualitystring_to_array(chr(33 + phred) * 150) if phred is not None else None
        with pysam.AlignmentFile(u, "wb", header=hdr) as f:
            n = int(depth * L / 300)
            hi = rng.choice(len(haps), n, p=np.array(weights) / sum(weights))
            st = rng.integers(0, L - 360, n)
            for i in range(n):
                H = haps[hi[i]]
                s0 = int(st[i])
                e0 = s0 + 320
                for z, p0 in enumerate((s0, e0 - 150)):
                    q = H[p0 : p0 + 150].copy()
                    err = np.flatnonzero(rng.random(150) < 1e-3)
                    if len(err):
                        q[err] = bases[rng.integers(0, 4, len(err))]
                    a = pysam.AlignedSegment(f.header)
                    a.query_name = f"r_{i}"
                    a.flag = 1 | 2 | (64 if z == 0 else 128) | (32 if z == 0 else 16)
                    a.reference_id = 0
                    a.reference_start = p0
                    a.mapping_quality = 60
                    a.cigartuples = [(0, 150)]
                    a.query_sequence = q.tobytes().decode()
                    if qs is not None:
                        a.query_qualities = qs
                    a.next_reference_id = 0
                    a.next_reference_start = (e0 - 150) if z == 0 else s0
                    a.template_length = 320 if z == 0 else -320
                    a.set_tag("RG", "1")
                    f.write(a)
        pysam.sort("-@", "2", "-o", str(path), u)
        pysam.index(str(path))

    tb_q30, tb_null, nb_q37 = tmp_path / "t_q30.bam", tmp_path / "t_null.bam", tmp_path / "n_q37.bam"
    write_lib(tb_q30, [alt_hap, ref], [0.35, 0.65], 70, 30)
    write_lib(tb_null, [ref], [1.0], 70, None)
    write_lib(nb_q37, [ref], [1.0], 50, 37)

    solvus.call_somatic(str(tb_q30), str(fa), str(tmp_path / "out_t"), normal_bam=str(nb_q37), threads=4)
    passed_t = [l.strip().split("\t") for l in gzip.open(tmp_path / "out_t" / "somatic.vcf.gz", "rt") if not l.startswith("#") and l.split("\t")[6] == "PASS"]
    tp = sum(1 for r in passed_t if int(r[1]) in truth and truth[int(r[1])] == r[4])
    fp = len(passed_t) - tp
    assert tp >= 42 and fp <= 1, f"Expected >=42/50 TP and <=1 FP on Q30 tumor vs Q37 normal, got TP={tp}, FP={fp}"

    solvus.call_somatic(str(tb_null), str(fa), str(tmp_path / "out_null"), normal_bam=str(nb_q37), threads=4)
    passed_n = [l for l in gzip.open(tmp_path / "out_null" / "somatic.vcf.gz", "rt") if not l.startswith("#") and l.split("\t")[6] == "PASS"]
    assert passed_n == [], f"Expected 0 FPs on QUAL='*' null vs Q37 normal, got {len(passed_n)}"

