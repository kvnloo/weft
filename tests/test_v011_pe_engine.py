"""Regression and invariant tests for the v0.11.0 paired-end de novo engine."""
from __future__ import annotations

import gzip
import os
import random
import tempfile

import pytest

import weft

_BASES = "ACGT"
_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _mut(rng: random.Random, s: str, err: float) -> str:
    if err <= 0:
        return s
    return "".join(rng.choice([b for b in _BASES if b != c]) if rng.random() < err else c for c in s)


def _write_pe_fq(td: str, tag: str, pairs: list[tuple[str, str]]) -> tuple[str, str]:
    p1, p2 = os.path.join(td, f"{tag}_1.fq"), os.path.join(td, f"{tag}_2.fq")
    with open(p1, "w") as f1, open(p2, "w") as f2:
        for i, (a, b) in enumerate(pairs):
            f1.write(f"@{i}\n{a}\n+\n{'I' * len(a)}\n")
            f2.write(f"@{i}\n{b}\n+\n{'I' * len(b)}\n")
    return p1, p2


def _read_fa(path: str) -> list[str]:
    out, cur = [], []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur:
                    out.append("".join(cur))
                    cur = []
            else:
                cur.append(ln.strip())
    if cur:
        out.append("".join(cur))
    return out


def _has_core(tx: str, contigs: list[str], margin: int = 25) -> bool:
    core = tx[margin:-margin]
    rc_core = _rc(core)
    return any(core in c or rc_core in c for c in contigs)


def test_v011_depth_wall_1000x_2000x_6000x():
    """Ultra-deep transcripts (1,000x-6,000x at 0.5% error) stay intact without collapsing into error tangles."""
    rng = random.Random(1101)
    bg = ["".join(rng.choices(_BASES, k=1200)) for _ in range(30)]
    deep = ["".join(rng.choices(_BASES, k=1200)) for _ in range(5)]
    ultra = "".join(rng.choices(_BASES, k=1200))
    pairs = []
    for t in bg:
        for _ in range(160):
            fl = rng.randint(180, 260)
            st = rng.randint(0, len(t) - fl)
            fr = t[st:st + fl]
            pairs.append((_mut(rng, fr[:120], 0.005), _mut(rng, _rc(fr[-120:]), 0.005)))
    for t in deep:
        for _ in range(2000 * 1200 // 220):
            fl = rng.randint(180, 260)
            st = rng.randint(0, len(t) - fl)
            fr = t[st:st + fl]
            pairs.append((_mut(rng, fr[:120], 0.005), _mut(rng, _rc(fr[-120:]), 0.005)))
    for _ in range(6000 * 1200 // 220):
        fl = rng.randint(180, 260)
        st = rng.randint(0, len(ultra) - fl)
        fr = ultra[st:st + fl]
        pairs.append((_mut(rng, fr[:120], 0.005), _mut(rng, _rc(fr[-120:]), 0.005)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "dw", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        cs = _read_fa(fa)
    assert all(_has_core(t, cs) for t in deep), "2,000x transcript lost to depth-wall error cloud"
    assert _has_core(ultra, cs), "6,000x transcript lost to depth-wall error cloud"


def test_v011_native_stranded_rf_separates_convergent_and_nested_antisense():
    """Directed stranded graph separates 20/20 convergent tail-to-tail overlaps and recovers nested antisense genes in sense orientation."""
    rng = random.Random(1102)
    pairs, conv, nest = [], [], []
    for _ in range(20):
        u1 = "".join(rng.choices(_BASES, k=900))
        ov = "".join(rng.choices(_BASES, k=200))
        u2 = "".join(rng.choices(_BASES, k=900))
        g1 = u1 + ov
        g2 = _rc(ov + u2)
        conv.append((g1, g2))
        for t, cov in ((g1, 30), (g2, 50)):
            for _ in range(cov * len(t) // 220):
                fl = rng.randint(180, 260)
                st = rng.randint(0, len(t) - fl)
                fr = t[st:st + fl]
                pairs.append((_mut(rng, _rc(fr[-120:]), 0.003), _mut(rng, fr[:120], 0.003)))
    for _ in range(10):
        host = "".join(rng.choices(_BASES, k=2000))
        anti = _rc(host[500:1300])
        nest.append((host, anti))
        for t, cov in ((host, 40), (anti, 30)):
            for _ in range(cov * len(t) // 220):
                fl = rng.randint(180, 260)
                st = rng.randint(0, len(t) - fl)
                fr = t[st:st + fl]
                pairs.append((_mut(rng, _rc(fr[-120:]), 0.003), _mut(rng, fr[:120], 0.003)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "rf", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="reverse")
        cs = _read_fa(fa)
    conv_sep = sum(
        1 for g1, g2 in conv
        if any(g1[60:-60] in c and len(c) < 1300 for c in cs)
        and any(g2[60:-60] in c and len(c) < 1300 for c in cs)
    )
    conv_fused = sum(1 for g1, g2 in conv if any(g1[30:500] in c and _rc(g2)[30:500] in c for c in cs))
    nest_got = sum(1 for _, a in nest if any(a[30:-30] in c for c in cs))
    assert conv_sep == 20 and conv_fused == 0, f"Convergent RF overlap failed: sep={conv_sep}, fused={conv_fused}"
    assert nest_got >= 8, f"Nested antisense genes lost: {nest_got}/10"


def test_v011_short_insert_fr_with_truseq_adapter_not_inverted():
    """Short-insert FR pairs (85-115 bp fragments in 2x150 bp reads) hitting TruSeq adapters must not invert to RF."""
    rng = random.Random(1103)
    ad1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC" * 3
    ad2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" * 3
    txs = ["".join(rng.choices(_BASES, k=800)) for _ in range(15)]
    pairs = []
    for t in txs:
        for _ in range(160):
            fl = rng.randint(85, 115)
            st = rng.randint(0, len(t) - fl)
            fr = t[st:st + fl]
            pairs.append((_mut(rng, (fr + ad1)[:150], 0.003), _mut(rng, (_rc(fr) + ad2)[:150], 0.003)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "si", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        cs = _read_fa(fa)
    got = sum(1 for t in txs if _has_core(t, cs))
    assert got == 15, f"Short-insert FR adapter library collapsed: {got}/15"


def test_v011_parser_fasta_wrapped_fastq_empty_and_corrupt_gzip():
    """Paired-end loader handles FASTA, wrapped FASTQ with blank lines, empty files, and rejects corrupted gzip."""
    rng = random.Random(1104)
    g = "".join(rng.choices(_BASES, k=1000))
    pairs = []
    for _ in range(250):
        fl = rng.randint(180, 260)
        st = rng.randint(0, len(g) - fl)
        fr = g[st:st + fl]
        pairs.append((fr[:120], _rc(fr[-120:])))
    with tempfile.TemporaryDirectory() as td:
        fa1, fa2, ofa = os.path.join(td, "a1.fa"), os.path.join(td, "a2.fa"), os.path.join(td, "oa.fa")
        with open(fa1, "w") as f1, open(fa2, "w") as f2:
            for i, (a, b) in enumerate(pairs):
                f1.write(f">{i}\n{a[:60]}\n{a[60:]}\n")
                f2.write(f">{i}\n{b[:60]}\n{b[60:]}\n")
        weft.assemble_denovo(fa1, ofa, r2_paths=fa2, threads=2)
        assert _has_core(g, _read_fa(ofa))

        wq1, wq2, owq = os.path.join(td, "w1.fq"), os.path.join(td, "w2.fq"), os.path.join(td, "ow.fa")
        with open(wq1, "w") as f1, open(wq2, "w") as f2:
            f1.write("\n")
            f2.write("\n")
            for i, (a, b) in enumerate(pairs):
                f1.write(f"@{i}\n{a[:60]}\n{a[60:]}\n+\n{'I'*60}\n{'I'*(len(a)-60)}\n")
                f2.write(f"@{i}\n{b[:60]}\n{b[60:]}\n+\n{'I'*60}\n{'I'*(len(b)-60)}\n")
        weft.assemble_denovo(wq1, owq, r2_paths=wq2, threads=2)
        assert _has_core(g, _read_fa(owq))

        e1, e2, oe = os.path.join(td, "e1.fq"), os.path.join(td, "e2.fq"), os.path.join(td, "oe.fa")
        open(e1, "w").close()
        open(e2, "w").close()
        res_e = weft.assemble_denovo(e1, oe, r2_paths=e2, threads=2)
        assert res_e.n_transcripts == 0

        bad1, bad2 = os.path.join(td, "bad1.fq.gz"), os.path.join(td, "bad2.fq.gz")
        raw = gzip.compress(b"@0\n" + b"ACGT" * 25 + b"\n+\n" + b"I" * 100 + b"\n")
        with open(bad1, "wb") as f1, open(bad2, "wb") as f2:
            f1.write(raw[:-8] + b"\xff\xff\xff")
            f2.write(raw[:-8] + b"\xff\xff\xff")
        with pytest.raises((ValueError, RuntimeError, OSError)):
            weft.assemble_denovo(bad1, os.path.join(td, "ob.fa"), r2_paths=bad2, threads=2)


def test_v011_nulls_str_and_shared_10pct_repeat_zero_fp():
    """Pure 8-unit corrupted tandem repeats and 10%-diverged shared repeats emit 0 false contigs."""
    rng = random.Random(1105)
    units = ["A", "CA", "CAG", "AATG", "TTAGGG", "GA", "CCG", "AAAAG"]
    ps_str = []
    for i in range(10000):
        u = _mut(rng, (units[i % 8] * 900)[i % 7:i % 7 + rng.randint(150, 350)], 0.005)
        ps_str.append((u[:120], _rc(u[-120:])))
    rep = "".join(rng.choices(_BASES, k=300))
    ps_rep = []
    for _ in range(10000):
        u = "".join(rng.choices(_BASES, k=400))
        v = u[:200] + _mut(rng, rep, 0.10) + u[200:]
        fl = rng.randint(150, 350)
        st = rng.randint(0, len(v) - fl)
        fr = v[st:st + fl]
        ps_rep.append((fr[:120], _rc(fr[-120:])))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "str", ps_str)
        r1 = weft.assemble_denovo(p1, os.path.join(td, "os.fa"), r2_paths=p2, threads=4)
        q1, q2 = _write_pe_fq(td, "rep", ps_rep)
        r2 = weft.assemble_denovo(q1, os.path.join(td, "or.fa"), r2_paths=q2, threads=4)
    assert r1.n_transcripts == 0, f"STR null leaked {r1.n_transcripts} contigs"
    assert r2.n_transcripts == 0, f"10%-diverged repeat null leaked {r2.n_transcripts} contigs"


def test_v011_pe_invariances_shuffle_mateswap_rc_threads():
    """Unstranded paired-end assembly is byte-identical under read shuffle, mate swap, all-RC, and thread count."""
    rng = random.Random(1106)
    txs = ["".join(rng.choices(_BASES, k=1100)) for _ in range(12)]
    pairs = []
    for t in txs:
        for _ in range(80):
            fl = rng.randint(180, 260)
            st = rng.randint(0, len(t) - fl)
            fr = t[st:st + fl]
            pairs.append((_mut(rng, fr[:120], 0.003), _mut(rng, _rc(fr[-120:]), 0.003)))
    with tempfile.TemporaryDirectory() as td:
        def run(ps, th=4):
            a, b = _write_pe_fq(td, f"inv_{th}_{rng.randint(0,99999)}", ps)
            of = os.path.join(td, f"o_{th}_{rng.randint(0,99999)}.fa")
            weft.assemble_denovo(a, of, r2_paths=b, threads=th, stranded="unstranded")
            return open(of, "rb").read()
        base = run(pairs, 4)
        assert len([l for l in base.decode().splitlines() if l.startswith(">")]) == 12
        shuf = list(pairs); rng.shuffle(shuf)
        assert run(shuf, 4) == base, "Shuffle changed output"
        assert run([(b, a) for a, b in pairs], 4) == base, "Mate swap changed output"
        assert run([(_rc(a), _rc(b)) for a, b in pairs], 4) == base, "All-RC changed output"
        assert run(pairs, 1) == base, "Thread count 1 vs 4 changed output"


def test_v011_high_at_85pct_transcripts_preserved():
    """Depth-invariant complexity threshold preserves 85%-AT transcripts cleanly."""
    rng = random.Random(1107)
    w_at = [0.425, 0.075, 0.075, 0.425]
    txs = ["".join(rng.choices(_BASES, weights=w_at, k=1000)) for _ in range(20)]
    pairs = []
    for t in txs:
        for _ in range(120):
            fl = rng.randint(180, 260)
            st = rng.randint(0, len(t) - fl)
            fr = t[st:st + fl]
            pairs.append((_mut(rng, fr[:120], 0.003), _mut(rng, _rc(fr[-120:]), 0.003)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "at85", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        cs = _read_fa(fa)
    got = sum(1 for t in txs if _has_core(t, cs))
    assert got >= 19, f"85%-AT transcripts lost: {got}/20"


def test_v011_nonoverlapping_deep_1pct_1p5pct_no_background():
    """Deep non-overlapping paired-end inputs at 1.0%-1.5% error with no low-depth background must not return empty."""
    for depth, err, sd in [(300, 0.01, 2), (1000, 0.015, 1), (100, 0.015, 3)]:
        rng = random.Random(sd * 1000 + depth + int(err * 10000))
        genes = ["".join(rng.choices(_BASES, k=1200)) for _ in range(10)]
        pairs = []
        n_per = (depth * 1200) // 200
        for g in genes:
            for _ in range(n_per):
                fl = rng.randint(300, 450)
                st = rng.randint(0, 1200 - fl)
                fr = g[st:st + fl]
                pairs.append((_mut(rng, fr[:100], err), _mut(rng, _rc(fr[-100:]), err)))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, "nov", pairs)
            fa = os.path.join(td, "o.fa")
            st_r = weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            cs = _read_fa(fa)
        got = sum(1 for g in genes if _has_core(g[80:-80], cs))
        assert got == 10, f"Non-overlapping d={depth} e={err} lost genes: {got}/10"
        assert st_r.n_loci > 0, "n_loci was not populated for paired-end assembly"


def test_v011_pure_tandem_repeats_and_diverged_shared_repeats():
    """Pure tandem repeats (TTAGGG, TTTAGGG, period 13/20) must emit 0 contigs and 1-10% diverged shared repeats stay suppressed."""
    for unit, npairs in [("TTAGGG", 20000), ("TTTAGGG", 20000), ("ACGTTGCATGCAT", 15000), ("ACGTACGTCCGGTTAACGTG", 15000)]:
        rng = random.Random(len(unit) * 97)
        rep = (unit * ((400 // len(unit)) + 2))[:360]
        pairs = []
        for _ in range(npairs):
            st = rng.randint(0, 100)
            fr = rep[st:st + 220]
            pairs.append((_mut(rng, fr[:120], 0.005), _mut(rng, _rc(fr[-120:]), 0.005)))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, "str", pairs)
            fa = os.path.join(td, "o.fa")
            weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            assert len(_read_fa(fa)) == 0, f"Pure tandem repeat {unit} emitted false contigs"

    for div in (0.01, 0.02, 0.05):
        rng = random.Random(int(div * 10000) + 10000)
        rep = "".join(rng.choices(_BASES, k=300))
        pairs = []
        for _ in range(10000):
            tx = "".join(rng.choices(_BASES, k=200)) + _mut(rng, rep, div) + "".join(rng.choices(_BASES, k=200))
            st = rng.randint(0, len(tx) - 240)
            fr = tx[st:st + 240]
            pairs.append((_mut(rng, fr[:120], 0.003), _mut(rng, _rc(fr[-120:]), 0.003)))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, "rep", pairs)
            fa = os.path.join(td, "o.fa")
            weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            n_out = len(_read_fa(fa))
            assert n_out <= 5, f"Diverged {div:.0%} shared repeat exploded: {n_out} contigs"


def test_v011_unequal_mates_with_truseq_adapters():
    """Unequal mate lengths (150+75, 75+150, 100+50) with untrimmed TruSeq adapters must trim cleanly without adapter bleed."""
    ad1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC" * 6
    ad2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT" * 6
    for l1, l2 in [(150, 75), (75, 150), (100, 50)]:
        rng = random.Random(l1 * 1000 + l2)
        genes = ["".join(rng.choices(_BASES, k=1000)) for _ in range(25)]
        pairs = []
        for g in genes:
            for _ in range(100):
                fl = max(55, int(rng.gauss(110, 12)))
                st = rng.randint(0, len(g) - fl)
                fr = g[st:st + fl]
                pairs.append((_mut(rng, (fr + ad1)[:l1], 0.003), _mut(rng, (_rc(fr) + ad2)[:l2], 0.003)))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, "ad", pairs)
            fa = os.path.join(td, "o.fa")
            weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            cs = _read_fa(fa)
        got = sum(1 for g in genes if _has_core(g[60:-60], cs))
        ad_hits = sum(1 for c in cs if ad1[:18] in c or _rc(ad1[:18]) in c or ad2[:18] in c or _rc(ad2[:18]) in c)
        assert got == 25 and len(cs) == 25 and ad_hits == 0, f"Unequal adapter {l1}+{l2} failed: got={got}, n={len(cs)}, ad={ad_hits}"


def test_v011_5p_cropped_fr_mixed_inserts_and_plus_one_pair():
    """5'-cropped FR libraries with an added ordinary pair or mixed 70-125 bp inserts must stay inward and join all genes."""
    for lo_ins, hi_ins, add_one in [(90, 90, True), (70, 125, False)]:
        rng = random.Random(4401)
        genes, pairs = [], []
        for _ in range(24):
            rep = "".join(rng.choices(_BASES, k=16))
            t = rep + "".join(rng.choices(_BASES, k=868)) + rep
            genes.append(t)
            for s in list(range(0, 380, 5)) + list(range(442, 830, 5)):
                fl = rng.randint(lo_ins, hi_ins)
                fr = t[s:s + fl]
                if len(fr) >= 60:
                    pairs.append((fr[10:min(len(fr), 90)], _rc(fr[:min(len(fr), 80)])))
            for j in range(320, 356, 2):
                pairs.append((t[j:j + 100], _rc(t[j + 150:j + 250])))
        if add_one:
            pairs.append((genes[0][100:220], _rc(genes[0][140:260])))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, "cr", pairs)
            fa = os.path.join(td, "o.fa")
            weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            cs = _read_fa(fa)
        joined = sum(1 for g in genes if _has_core(g[40:-40], cs))
        assert joined == 24 and len(cs) == 24, f"5'-cropped FR ({lo_ins}-{hi_ins}, +1={add_one}) failed: joined={joined}, n={len(cs)}"


def test_v011_tandem_repeats_periods_26_to_60_zero_fp():
    """Pure tandem arrays across periods 26-60 must emit 0 false contigs while tandem-domain genes with unique UTRs survive."""
    for p in (26, 30, 40, 50, 60):
        rng = random.Random(3000 + p)
        unit = "".join(rng.choices(_BASES, k=p))
        rep = (unit * ((600 // p) + 2))[:500]
        pairs = []
        for _ in range(12000):
            st = rng.randint(0, 200)
            fr = rep[st:st + 240]
            pairs.append((_mut(rng, fr[:120], 0.005), _mut(rng, _rc(fr[-120:]), 0.005)))
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = _write_pe_fq(td, f"p{p}", pairs)
            fa = os.path.join(td, "o.fa")
            weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
            assert len(_read_fa(fa)) == 0, f"Pure tandem repeat period {p} emitted false contigs"

    # Tandem-domain transcript with unique flanking UTRs (e.g. polyubiquitin-like) must still assemble
    rng = random.Random(3099)
    ub = "".join(rng.choices(_BASES, k=228))
    ubb = "".join(rng.choices(_BASES, k=160)) + ub * 3 + "".join(rng.choices(_BASES, k=160))
    pairs = []
    for _ in range(1200):
        fl = rng.randint(180, 260)
        st = rng.randint(0, len(ubb) - fl)
        fr = ubb[st:st + fl]
        pairs.append((_mut(rng, fr[:120], 0.003), _mut(rng, _rc(fr[-120:]), 0.003)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "ubb", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        assert len(_read_fa(fa)) >= 1, "Tandem-domain gene with unique UTRs was erroneously dropped"


def test_v011_amplicon_only_and_50pct_fixed_length_rna_not_overtrimmed():
    """Amplicon-only libraries (1-3 products) and 50%-share fixed-length RNAs must not trigger false adapter trimming."""
    rng = random.Random(4101)
    amps = ["".join(rng.choices(_BASES, k=240)) for _ in range(3)]
    pairs = []
    for a in amps:
        for _ in range(200):
            pairs.append((_mut(rng, a[:150], 0.002), _mut(rng, _rc(a[-150:]), 0.002)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "amp", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        cs = _read_fa(fa)
    got_amp = sum(1 for a in amps if _has_core(a[10:-10], cs))
    assert got_amp == 3, f"Amplicon-only 3-product library over-trimmed: {got_amp}/3"

    # 50%-share fixed-length 150-bp RNA alongside 40 ordinary 800-bp transcripts (100-bp reads)
    genes = ["".join(rng.choices(_BASES, k=800)) for _ in range(40)]
    spike = "".join(rng.choices(_BASES, k=150))
    pairs = []
    for g in genes:
        for _ in range(150):
            st = rng.randint(0, len(g) - 150)
            fr = g[st:st + 150]
            pairs.append((_mut(rng, fr[:100], 0.003), _mut(rng, _rc(fr[-100:]), 0.003)))
    for _ in range(len(pairs)):
        pairs.append((_mut(rng, spike[:100], 0.002), _mut(rng, _rc(spike[-100:]), 0.002)))
    with tempfile.TemporaryDirectory() as td:
        p1, p2 = _write_pe_fq(td, "f50", pairs)
        fa = os.path.join(td, "o.fa")
        weft.assemble_denovo(p1, fa, r2_paths=p2, threads=4, stranded="unstranded")
        cs = _read_fa(fa)
    got_g = sum(1 for g in genes if _has_core(g[50:-50], cs))
    assert got_g >= 38, f"50%-share fixed-length RNA triggered false adapter trim: {got_g}/40"


def test_v011_adversarial_multi_locus_rc_symmetry():
    """Unstranded paired-end assembly must be exact under full read reverse-complementation across 20 diverse multi-isoform fixtures."""
    for seed in range(20):
        rng = random.Random(5200 + seed)
        pairs = []
        for _ in range(6):
            g = "".join(rng.choices(_BASES, k=900))
            iso = g[:300] + g[450:]
            for tx in (g, iso):
                for _ in range(40):
                    fl = rng.randint(150, 280)
                    st = rng.randint(0, len(tx) - fl)
                    fr = tx[st:st + fl]
                    pairs.append((_mut(rng, fr[:min(120, fl)], 0.005), _mut(rng, _rc(fr[-min(120, fl):]), 0.005)))
        with tempfile.TemporaryDirectory() as td:
            p1a, p2a = _write_pe_fq(td, "a", pairs)
            p1b, p2b = _write_pe_fq(td, "b", [(_rc(a), _rc(b)) for a, b in pairs])
            fa, fb = os.path.join(td, "a.fa"), os.path.join(td, "b.fa")
            weft.assemble_denovo(p1a, fa, r2_paths=p2a, threads=4, stranded="unstranded")
            weft.assemble_denovo(p1b, fb, r2_paths=p2b, threads=4, stranded="unstranded")
            ca = sorted(min(s, _rc(s)) for s in _read_fa(fa))
            cb = sorted(min(s, _rc(s)) for s in _read_fa(fb))
            assert ca == cb, f"RC asymmetry on multi-isoform seed {seed}: {len(set(ca)^set(cb))} diffs"


def test_v011_random_per_pair_mate_swap_invariance():
    """Swapping R1 and R2 for an arbitrary random subset of pairs must produce identical unstranded assemblies."""
    rng = random.Random(6301)
    ad = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
    genes = ["".join(rng.choices(_BASES, k=700)) for _ in range(25)]
    pairs = []
    # Mix of normal inserts and short read-through inserts where R1 has a TruSeq adapter while R2 carries
    # 5 distinct 3' overhang tails (splitting per-mate eff_ov across 4.0 unless both mates are pooled!).
    alt_tails = ["".join(rng.choices(_BASES, k=30)) for _ in range(5)]
    for gi, g in enumerate(genes):
        for k in range(30):
            fl = rng.randint(150, 230)
            st = rng.randint(0, len(g) - fl)
            fr = g[st:st + fl]
            pairs.append((_mut(rng, fr[:110], 0.002), _mut(rng, _rc(fr[-110:]), 0.002)))
        for k in range(12):
            fl = rng.randint(75, 92)
            st = rng.randint(0, len(g) - fl)
            fr = g[st:st + fl]
            r1 = (fr + ad)[:110]
            tail2 = alt_tails[(gi + k) % 5]
            r2 = (_rc(fr) + tail2)[:110]
            pairs.append((r1, r2))
    swapped = [(b, a) if rng.random() < 0.5 else (a, b) for a, b in pairs]
    with tempfile.TemporaryDirectory() as td:
        p1a, p2a = _write_pe_fq(td, "orig", pairs)
        p1b, p2b = _write_pe_fq(td, "swap", swapped)
        fa, fb = os.path.join(td, "a.fa"), os.path.join(td, "b.fa")
        weft.assemble_denovo(p1a, fa, r2_paths=p2a, threads=4, stranded="unstranded")
        weft.assemble_denovo(p1b, fb, r2_paths=p2b, threads=4, stranded="unstranded")
        ca = sorted(min(s, _rc(s)) for s in _read_fa(fa))
        cb = sorted(min(s, _rc(s)) for s in _read_fa(fb))
        assert len(ca) >= 20, f"Too few contigs assembled: {len(ca)}"
        assert ca == cb, f"Random per-pair mate swap changed {len(set(ca) ^ set(cb))} contigs"
