"""A small sequencer for tests: molecules of a person with two copies of a genome, stuttering repeats and a tumour, written
as an aligner writes them. The same molecules can be written in another order, under other names or from the other strand."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def turned(s: str) -> str:
    return s.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Edit:  # reference bases [at, at + out) are replaced by `into`; a gap stands at its left-most place
    at: int
    out: int
    into: str

    @property
    def gap(self) -> bool:
        return self.out != len(self.into)


def left_most(ref: str, e: Edit) -> Edit:
    at, out, into = int(e.at), int(e.out), e.into
    if out and into:
        return e
    while at > 0 and ref[at - 1] == (ref[at + out - 1] if out else into[-1]):
        at -= 1
        if into:
            into = into[-1] + into[:-1]
    return Edit(at, out, into)


@dataclass
class Molecule:
    library: int
    start: int  # on the reference
    parts: list  # of (first base, bases) in the molecule, one for each read
    edits: list  # what differs from the reference, in order
    errors: list  # (place in the molecule, shift of the base)
    size: int


@dataclass
class Sample:
    ref: str
    molecules: list
    truth: set = field(default_factory=set)  # (position from 1, reference, alternative)
    inherited: set = field(default_factory=set)
    repeats: list = field(default_factory=list)  # (from, unit, copies)


def vcf(ref: str, e: Edit) -> tuple[int, str, str]:
    if not e.gap:
        return e.at + 1, ref[e.at : e.at + e.out], e.into
    return e.at, ref[e.at - 1 : e.at + e.out], ref[e.at - 1] + e.into


def person(rng, size, repeats, het=1e-3, gaps=1e-4):
    """a reference, its repeats and the edits of both inherited copies, at least 12 bases apart"""
    base = rng.integers(0, 4, size)
    where, taken = [], np.zeros(size + 200, bool)
    for at in np.linspace(600, size - 700, repeats).astype(int) if repeats else []:
        unit = int(rng.choice([1, 1, 1, 2, 2, 3, 4]))
        copies = int(rng.integers(8, 22)) if unit == 1 else int(rng.integers(5, 16)) if unit == 2 else int(rng.integers(4, 10))
        word = rng.integers(0, 4, unit)
        while unit > 1 and len(set(word.tolist())) == 1:
            word = rng.integers(0, 4, unit)
        n = unit * copies
        base[at : at + n] = np.tile(word, copies)
        base[at - 1] = (word[-1] + 1) % 4
        base[at + n] = (word[0] + 1) % 4
        where.append((int(at), unit, copies))
        taken[at - 14 : at + n + 14] = True
    ref = "".join("ACGT"[b] for b in base)
    edits = []
    for p in rng.permutation(np.flatnonzero(rng.random(size) < het + gaps)):
        p = int(p)
        if p < 700 or p > size - 700 or taken[p - 14 : p + 14].any():
            continue
        edits.append((left_most(ref, some_edit(rng, ref, p, rng.random() < gaps / (het + gaps))), int(rng.integers(0, 3))))
        taken[p - 14 : p + 14] = True
    return ref, where, edits, taken


def some_edit(rng, ref, p, gap):
    if not gap:
        return Edit(p, 1, "ACGT"[("ACGT".index(ref[p]) + int(rng.integers(1, 4))) % 4])
    n = int(min(12, rng.geometric(0.4)))
    return Edit(p, n, "") if rng.random() < 0.5 else Edit(p, 0, "".join("ACGT"[b] for b in rng.integers(0, 4, n)))


def sample(seed, size=200_000, depth=(40, 40), repeats=100, snvs=0, gaps=0, share=0.5, in_normal=0.0, read=150, insert=(380, 60), error=1e-3, stutter=0.12, extra=(), het=1e-3):
    """share: of the tumour's molecules, those with a planted variant; in_normal: of the normal's molecules, those of the tumour"""
    rng = np.random.default_rng(seed)
    ref, where, born, taken = person(rng, size, repeats, het)
    planted = [left_most(ref, e) for e in extra]
    for e in planted:
        taken[e.at - 14 : e.at + e.out + 14] = True
    for gap, n in ((False, snvs), (True, gaps)):
        while n:
            p = int(rng.integers(800, size - 800))
            if not taken[p - 14 : p + 14].any():
                planted.append(left_most(ref, some_edit(rng, ref, p, gap)))
                taken[p - 14 : p + 14] = True
                n -= 1
    out = Sample(ref, [], {vcf(ref, e) for e in planted}, {vcf(ref, e) for e, _ in born}, where)
    copies = [sorted([e for e, c in born if c in (k, 2)], key=lambda e: e.at) for k in (0, 1)]
    # how often a molecule shows another length: more with every unit, and every repeat has a level of its own
    fails = [min(0.6, stutter * (c * u ** 0.5 / 14) ** 3 * float(np.exp(rng.normal(0, 0.5)))) for _, u, c in where]
    starts = np.array([w[0] for w in where])
    for library in (0, 1):
        n = int(depth[library] * size / (2 * read))
        for at, long, copy, tumour in zip(np.sort(rng.integers(0, size - 700, n)).tolist(), np.clip(rng.normal(*insert, n), read + 10, 650).astype(int).tolist(), rng.integers(0, 2, n).tolist(), (rng.random(n) < (1.0 if library == 0 else in_normal)).tolist()):
            end = at + long
            edits = [e for e in copies[copy] if at < e.at and e.at + e.out < end]
            if tumour:  # the planted ones are on copy 0
                edits += [e for e in planted if at < e.at and e.at + e.out < end and copy == 0 and rng.random() < 2 * share]
            for k in range(int(np.searchsorted(starts, at)), int(np.searchsorted(starts, end))):
                f, u, c = where[k]
                if f + u * c < end and rng.random() < fails[k]:
                    up = rng.random() < 0.3
                    edits.append(Edit(f, 0, ref[f : f + u]) if up else Edit(f, u, ""))
            edits.sort(key=lambda e: e.at)
            size_ = long + sum(len(e.into) - e.out for e in edits)
            parts = [(0, min(read, size_)), (max(0, size_ - read), min(read, size_))]
            errors = [(int(p), int(rng.integers(1, 4))) for p in rng.integers(0, size_, rng.poisson(error * size_))]
            out.molecules.append(Molecule(library, at, parts, edits, errors, size_))
    return out


def written(s: Sample, m: Molecule, first: int, n: int, flank: int = 6):
    """One read as an aligner writes it: start, operations, bases. With fewer than `flank` bases beyond a gap the read is forced
    through; with fewer than the gap is long, these are clipped"""
    ref, pieces, at, q, text = s.ref, [], m.start, 0, []  # pieces of the molecule: from, reference from, bases
    for e in m.edits:
        text.append(ref[at : e.at])
        pieces.append((q, at, e.at - at))
        q += e.at - at
        text.append(e.into)
        if not e.gap:
            pieces.append((q, e.at, e.out))
        q += len(e.into)
        at = e.at + e.out
    text.append(ref[at : at + m.size - q])
    pieces.append((q, at, m.size - q))
    text = list("".join(text))
    for p, by in m.errors:
        text[p] = "ACGT"["ACGT".index(text[p]) + by - 4]
    last, joined = first + n, []
    for a, r, k in pieces:
        k = min(a + k, last) - max(a, first)
        if k <= 0:
            continue
        r, a = r + max(a, first) - a, max(a, first)
        if joined and joined[-1][0] + joined[-1][2] == a and joined[-1][1] + joined[-1][2] == r:
            joined[-1][2] += k
        else:
            joined.append([a, r, k])
    clip = [0, 0]
    if joined[0][0] > first:  # begins among inserted bases
        joined.insert(0, [first, joined[0][1], joined[0][0] - first])
    if joined[-1][0] + joined[-1][2] < last:
        a = joined[-1][0] + joined[-1][2]
        joined.append([a, joined[-1][1] + joined[-1][2], last - a])
    for side in (0, 1):
        while len(joined) > 1:
            end, near = (joined[0], joined[1]) if side == 0 else (joined[-1], joined[-2])
            left, right = (end, near) if side == 0 else (near, end)
            long = abs((right[1] - left[1]) - (right[0] - left[0]))
            if end[2] >= flank and end[2] >= long + 2:
                break
            joined.pop(0 if side == 0 else -1)
            beyond = near[0] - end[0] if side == 0 else end[0] + end[2] - near[0] - near[2]
            if end[2] >= flank:
                clip[side] += beyond
                break
            if side == 0:
                near[0], near[1] = near[0] - beyond, near[1] - beyond
            near[2] += beyond
    ops = [(4, clip[0])] if clip[0] else []
    for i, (a, r, k) in enumerate(joined):
        if i:
            pa, pr, pk = joined[i - 1]
            ops += [(o, k_) for o, k_ in ((2, r - pr - pk), (1, a - pa - pk)) if k_ > 0]
        if ops and ops[-1][0] == 0:
            ops[-1] = (0, ops[-1][1] + k)
        else:
            ops.append((0, k))
    ops += [(4, clip[1])] if clip[1] else []
    return joined[0][1], [(o, int(k)) for o, k in ops], "".join(text[first:last])


def mirrored(s: Sample) -> Sample:
    """the same molecules, read against the other strand"""
    n, ref = len(s.ref), turned(s.ref)

    def flip(e: Edit) -> Edit:
        return left_most(ref, Edit(n - e.at - e.out, e.out, turned(e.into)))

    out = Sample(ref, [])
    for m in s.molecules:
        end = m.start + m.size - sum(len(e.into) - e.out for e in m.edits)
        out.molecules.append(Molecule(m.library, n - end, [(m.size - a - k, k) for a, k in reversed(m.parts)], sorted((flip(e) for e in m.edits), key=lambda e: e.at), [(m.size - 1 - p, -by % 4) for p, by in m.errors], m.size))
    return out


def write(s: Sample, folder: Path, name="s", order=None, quality=37, mapping=60) -> tuple[str, str, str]:
    """tumour, normal, reference. order: seed for other names and another order of reads that start together"""
    import pysam

    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / f"{name}.fa"
    fasta.write_text(">chr1\n" + "\n".join(s.ref[i : i + 100] for i in range(0, len(s.ref), 100)) + "\n")
    pysam.faidx(str(fasta))
    names = np.arange(len(s.molecules)) if order is None else np.random.default_rng(order).permutation(len(s.molecules))
    paths = []
    for library, tag in enumerate(("tumor", "normal")):
        header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(s.ref)}], "RG": [{"ID": "a", "SM": tag}]})
        records = []
        for i, m in enumerate(s.molecules):
            if m.library != library:
                continue
            reads = [written(s, m, *p) for p in m.parts]
            for k, (start, ops, text) in enumerate(reads):
                a = pysam.AlignedSegment(header)
                a.query_name = f"m{names[i]}"
                forward_first = (i * 2654435761 >> 7) & 1  # which mate is read 1
                a.flag = 1 | 2 | (32 if k == 0 else 16) | (64 if (k == 0) == bool(forward_first) else 128)
                a.reference_id = a.next_reference_id = 0
                a.reference_start, a.cigartuples = start, ops
                a.next_reference_start = reads[1 - k][0]
                a.mapping_quality = mapping
                a.query_sequence = text
                a.query_qualities = pysam.qualitystring_to_array(chr(33 + quality) * len(text))
                a.template_length = (reads[1][0] + sum(n for o, n in reads[1][1] if o in (0, 2)) - reads[0][0]) * (1 if k == 0 else -1)
                a.set_tag("RG", "a")
                records.append((start, int(names[i]), k, a))
        records.sort(key=lambda r: r[:3])
        path = folder / f"{name}.{tag}.bam"
        with pysam.AlignmentFile(str(path), "wb", header=header) as f:
            for r in records:
                f.write(r[3])
        pysam.index(str(path))
        paths.append(str(path))
    return paths[0], paths[1], str(fasta)
