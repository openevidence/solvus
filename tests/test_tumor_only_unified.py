import gzip
from pathlib import Path
import numpy as np
import pysam
import pytest
import solvus


def _make_ref(tmp_path: Path, length: int = 320_000, seed: int = 77) -> tuple[Path, str]:
    rng = np.random.default_rng(seed)
    seq = "".join(rng.choice(list("ACGT"), size=length))
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fa))
    return fa, seq


def _alt_base(b: str) -> str:
    return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]


def _write_bam(tmp_path: Path, name: str, ref_seq: str, depth: int, sites: dict[int, tuple[str, float, int]], seed: int = 11) -> Path:
    rng = np.random.default_rng(seed)
    L = len(ref_seq)
    unsorted = tmp_path / f"{name}.u.bam"
    final = tmp_path / f"{name}.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}]}
    n_pairs = int((L * depth) / 200)
    starts = rng.integers(0, L - 260, size=n_pairs)
    site_pos = np.array(sorted(sites.keys()), dtype=np.int64)
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as out:
        q_arr = pysam.qualitystring_to_array("I" * 100)
        for idx, st in enumerate(starts):
            s1 = int(st)
            s2 = s1 + 150
            i_lo = int(np.searchsorted(site_pos, s1, side="left"))
            i_hi = int(np.searchsorted(site_pos, s2 + 100, side="left"))
            hit_sites = site_pos[i_lo:i_hi]
            mol_alt = {}
            for sp in hit_sites:
                ab, vf, _ = sites[int(sp)]
                if rng.random() < vf:
                    mol_alt[int(sp)] = ab
            for mate, rs in enumerate((s1, s2)):
                chars = list(ref_seq[rs : rs + 100])
                for sp, ab in mol_alt.items():
                    if rs <= sp < rs + 100:
                        chars[sp - rs] = ab
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"m_{idx}"
                a.flag = (99 if mate == 0 else 147) if (idx % 2 == 0) else (83 if mate == 0 else 163)
                a.reference_id = 0
                a.reference_start = rs
                a.mapping_quality = 60
                a.cigar = ((0, 100),)
                a.query_sequence = "".join(chars)
                a.query_qualities = q_arr
                out.write(a)
        for sp, (ab, vf, extra_dp) in sites.items():
            for k in range(extra_dp):
                rs = max(0, min(L - 100, int(sp) - 50 + (k % 11) - 5))
                chars = list(ref_seq[rs : rs + 100])
                if k < int(round(extra_dp * vf)):
                    chars[int(sp) - rs] = ab
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"stk_{sp}_{k}"
                a.flag = (99, 147, 83, 163)[k % 4]
                a.reference_id = 0
                a.reference_start = rs
                a.mapping_quality = 60
                a.cigar = ((0, 100),)
                a.query_sequence = "".join(chars)
                a.query_qualities = q_arr
                out.write(a)
    pysam.sort("-o", str(final), str(unsorted))
    pysam.index(str(final))
    unsorted.unlink()
    return final


def _read_vcf_filters(vcf_gz: Path) -> dict[int, str]:
    out = {}
    with gzip.open(vcf_gz, "rt", encoding="utf-8") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            c = ln.rstrip("\n").split("\t")
            out[int(c[1]) - 1] = c[6]
    return out


def test_tumor_only_diploid_null_subclonal_paralog_and_gvcf(tmp_path: Path) -> None:
    ref_fa, ref_seq = _make_ref(tmp_path, 320_000, seed=91)
    ghets = {p: (_alt_base(ref_seq[p]), 0.50, 0) for p in range(5_000, 315_000, 1_000)}
    ghoms = {p: (_alt_base(ref_seq[p]), 1.00, 0) for p in range(6_000, 315_000, 4_000)}
    paralog_stacks = {p: (_alt_base(ref_seq[p]), 0.22, 140) for p in (25_450, 125_450, 225_450)}

    # 1. Pure diploid normal BAM (including 3x collapsed paralog stacks) -> 0 PASS false calls
    nb = _write_bam(tmp_path, "norm_null", ref_seq, 60, {**ghets, **ghoms, **paralog_stacks}, seed=101)
    with pytest.warns(UserWarning, match="tumor-only"):
        res_null = solvus.call_somatic(str(nb), str(ref_fa), str(tmp_path / "o_null"), normal_bam=None, threads=2)
    assert res_null["n_snvs_pass"] == 0
    assert res_null["n_indels_pass"] == 0

    # 2. Impure (40% purity -> 20% VAF) tumor without --germline-vcf -> clonal somatic SNVs PASS, germline & paralogs rejected
    som20 = {p: (_alt_base(ref_seq[p]), 0.20, 0) for p in range(10_500, 300_000, 12_000)}
    tb_imp = _write_bam(tmp_path, "imp_tum", ref_seq, 75, {**ghets, **ghoms, **paralog_stacks, **som20}, seed=155)
    with pytest.warns(UserWarning, match="tumor-only"):
        res_imp = solvus.call_somatic(str(tb_imp), str(ref_fa), str(tmp_path / "o_imp"), normal_bam=None, threads=2)
    flts_imp = _read_vcf_filters(tmp_path / "o_imp" / "somatic.vcf.gz")
    tp_imp = sum(1 for p in som20 if flts_imp.get(p) == "PASS")
    assert tp_imp >= int(0.80 * len(som20)), (tp_imp, len(som20))
    assert sum(1 for p in ghets if flts_imp.get(p) == "PASS") == 0
    assert sum(1 for p in paralog_stacks if flts_imp.get(p) == "PASS") == 0
    assert res_imp["n_indels_pass"] == 0

    # 3. High-purity (70% purity -> 35% clonal + 20% subclonal) tumor with --germline-vcf & --pon-vcf
    som_cl = {p: (_alt_base(ref_seq[p]), 0.35, 0) for p in range(12_450, 295_000, 14_000)}
    som_sub = {p: (_alt_base(ref_seq[p]), 0.20, 0) for p in range(16_450, 295_000, 16_000)}
    pon_site = 150_450
    tb_gv = _write_bam(
        tmp_path, "gv_tum", ref_seq, 75,
        {**ghets, **ghoms, **som_cl, **som_sub, pon_site: (_alt_base(ref_seq[pon_site]), 0.25, 0)},
        seed=202,
    )
    gvcf = tmp_path / "pop.vcf"
    lines = [
        "##fileformat=VCFv4.2",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for p, (ab, _, _) in sorted({**ghets, **ghoms}.items()):
        lines.append(f"chr1\t{p + 1}\t.\t{ref_seq[p]}\t{ab}\t.\tPASS\tAF=0.15")
    gvcf.write_text("\n".join(lines) + "\n", encoding="utf-8")

    pvcf = tmp_path / "pon.vcf"
    pvcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"chr1\t{pon_site + 1}\t.\t{ref_seq[pon_site]}\t{_alt_base(ref_seq[pon_site])}\t.\tPASS\t.\n",
        encoding="utf-8",
    )

    with pytest.warns(UserWarning, match="tumor-only"):
        res_gv = solvus.call_somatic(
            str(tb_gv), str(ref_fa), str(tmp_path / "o_gv"),
            normal_bam=None, germline_vcf=str(gvcf), pon_vcf=str(pvcf), threads=2,
        )
    flts_gv = _read_vcf_filters(tmp_path / "o_gv" / "somatic.vcf.gz")
    tp_cl = sum(1 for p in som_cl if flts_gv.get(p) == "PASS")
    tp_sub = sum(1 for p in som_sub if flts_gv.get(p) == "PASS")
    assert tp_cl >= int(0.80 * len(som_cl)), (tp_cl, len(som_cl))
    assert tp_sub >= int(0.80 * len(som_sub)), (tp_sub, len(som_sub))
    assert flts_gv.get(pon_site) == "ARTIFACT_SHARED"
    assert sum(1 for p in ghets if flts_gv.get(p) == "PASS") == 0
    assert res_gv["n_indels_pass"] == 0


def test_tumor_only_germline_completeness_sweep_is_smooth_and_monotone(tmp_path):
    """Balanced-strand germline completeness sweep (0%..100%) must be strictly monotone with zero cliff."""
    import gzip
    import warnings
    import numpy as np
    import pysam
    import solvus

    rng = np.random.default_rng(20261231)
    L = 240_000
    bases = np.array(list("ACGT"))
    ref_arr = bases[rng.integers(0, 4, size=L)]
    for i in range(2, L):
        if ref_arr[i] == ref_arr[i - 1] and ref_arr[i] == ref_arr[i - 2]:
            ref_arr[i] = bases[(int(np.where(bases == ref_arr[i])[0][0]) + 1) % 4]
    ref_seq = "".join(ref_arr.tolist())
    fa = tmp_path / "mono_ref.fa"
    fa.write_text(f">chr1\n{ref_seq}\n")
    pysam.faidx(str(fa))

    hets = [(2_000 + i * 2_200, "ACGT"[("ACGT".index(ref_seq[2_000 + i * 2_200]) + 1) % 4]) for i in range(100)]
    het_map = dict(hets)
    clonal = {p: "ACGT"[("ACGT".index(ref_seq[p]) + 2) % 4] for p in (30_500, 80_500, 130_500, 180_500)}
    subclonal = {p: "ACGT"[("ACGT".index(ref_seq[p]) + 2) % 4] for p in (55_500, 155_500)}

    raw_bam = tmp_path / "t.uns.bam"
    t_bam = tmp_path / "t.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": L}], "RG": [{"ID": "r1", "SM": "MONO_T"}]}
    rlen = 150
    n_reads = (L * 60) // rlen
    starts = rng.integers(0, L - rlen, size=n_reads)
    with pysam.AlignmentFile(str(raw_bam), "wb", header=hdr) as ob:
        for qid, st_i in enumerate(starts):
            st = int(st_i)
            seq = list(ref_seq[st : st + rlen])
            if qid % 2 == 1:
                for hp in range(st, st + rlen):
                    if hp in het_map:
                        seq[hp - st] = het_map[hp]
            if (qid % 100) < 48:
                for sp, sa in clonal.items():
                    if st <= sp < st + rlen:
                        seq[sp - st] = sa
            if (qid % 100) < 24:
                for sp, sa in subclonal.items():
                    if st <= sp < st + rlen:
                        seq[sp - st] = sa
            if rng.random() < 0.08:
                ep = int(rng.integers(5, rlen - 5))
                seq[ep] = "ACGT"[("ACGT".index(seq[ep]) + 1) % 4]
            a = pysam.AlignedSegment(ob.header)
            a.query_name = f"m_{qid}"
            # Orthogonal 50/50 strand balance so germline hets & somatic SNVs have balanced fwd/rev support!
            a.flag = 0 if ((qid // 2) % 2 == 0) else 16
            a.reference_id = 0
            a.reference_start = st
            a.mapping_quality = 60
            a.cigar = ((0, rlen),)
            a.query_sequence = "".join(seq)
            a.query_qualities = pysam.qualitystring_to_array("?" * rlen)
            a.set_tag("RG", "r1")
            ob.write(a)
    pysam.sort("-o", str(t_bam), str(raw_bam))
    pysam.index(str(t_bam))
    raw_bam.unlink()

    cl_pos1 = {p + 1 for p in clonal}
    sub_pos1 = {p + 1 for p in subclonal}
    cl_min_posts, sub_min_posts = [], []
    cl_pass_100 = sub_pass_100 = 0
    for n_listed in (0, 75, 85, 88, 89, 90, 91, 95, 100):
        gv_raw = tmp_path / f"g_{n_listed}.vcf"
        gv_gz = tmp_path / f"g_{n_listed}.vcf.gz"
        with open(gv_raw, "w") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=240000>\n")
            f.write('##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for hp, ha in hets[:n_listed]:
                f.write(f"chr1\t{hp + 1}\t.\t{ref_seq[hp]}\t{ha}\t.\tPASS\tAF=0.20\n")
        pysam.tabix_compress(str(gv_raw), str(gv_gz), force=True)
        pysam.tabix_index(str(gv_gz), preset="vcf", force=True)
        od = tmp_path / f"out_{n_listed}"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solvus.call_somatic(str(t_bam), str(fa), str(od), normal_bam=None, region=f"chr1:1-{L}", germline_vcf=str(gv_gz), threads=2)
        c_posts, s_posts = {}, {}
        with gzip.open(od / "somatic.vcf.gz", "rt") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    continue
                c = ln.rstrip("\n").split("\t")
                p1 = int(c[1])
                pv = 0.0
                for kv in c[7].split(";"):
                    if kv.startswith("POST="):
                        pv = float(kv.split("=", 1)[1])
                if p1 in cl_pos1:
                    c_posts[p1] = pv
                    if n_listed == 100 and c[6] == "PASS":
                        cl_pass_100 += 1
                elif p1 in sub_pos1:
                    s_posts[p1] = pv
                    if n_listed == 100 and c[6] == "PASS":
                        sub_pass_100 += 1
        cl_min_posts.append((n_listed, min(c_posts.get(p, 0.0) for p in cl_pos1)))
        sub_min_posts.append((n_listed, min(s_posts.get(p, 0.0) for p in sub_pos1)))
    for i in range(1, len(cl_min_posts)):
        assert cl_min_posts[i][1] >= cl_min_posts[i - 1][1] - 1e-3, f"Non-monotone clonal posterior: {cl_min_posts}"
        assert sub_min_posts[i][1] >= sub_min_posts[i - 1][1] - 1e-3, f"Non-monotone subclonal posterior: {sub_min_posts}"
    assert cl_pass_100 == 4 and sub_pass_100 == 2, f"Expected 4/4 clonal & 2/2 subclonal PASS at 100%: {cl_pass_100}, {sub_pass_100}"
