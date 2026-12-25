"""Regression tests for WEFT v0.10.0 (long-read de novo layout engine, 5'-truncation/alt-TSS, and RG junction calibration)."""
import random
import subprocess
import sys
import time
from pathlib import Path

import pysam
import weft

REPO_CSRC = (
    (Path(__file__).resolve().parents[1] / "src" / "weft" / "csrc")
    if (Path(__file__).resolve().parents[1] / "src" / "weft" / "csrc").exists()
    else (Path(weft.__file__).resolve().parent / "csrc")
)
BASES = "ACGT"
RC_TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _rc(s: str) -> str:
    return s.translate(RC_TAB)[::-1]


def _rseq(rng: random.Random, n: int) -> str:
    return "".join(rng.choices(BASES, k=n))


def _mut(rng: random.Random, s: str, e: float) -> str:
    out = []
    for c in s:
        u = rng.random()
        if u < e * 0.4:
            out.append(rng.choice([b for b in BASES if b != c]))
        elif u < e * 0.7:
            continue
        elif u < e:
            out.append(c)
            out.append(rng.choice(BASES))
        else:
            out.append(c)
    return "".join(out)


def _write_fq(path: Path, reads: list[str]) -> None:
    with open(path, "w") as f:
        for i, s in enumerate(reads):
            f.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def _read_fa(path: Path) -> list[str]:
    seqs, cur = [], []
    with open(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(ln.strip())
    if cur:
        seqs.append("".join(cur))
    return seqs


def _kmer_hit(seq: str, truth: str, k: int = 15) -> float:
    ts = {truth[i:i + k] for i in range(0, max(0, len(truth) - k + 1), 3)}
    if not ts:
        return 0.0
    hits = sum(1 for i in range(max(0, len(seq) - k + 1)) if seq[i:i + k] in ts)
    return hits / max(1, len(ts))


def test_v010_openmp_guards_and_clean_filenames():
    """LR headers guard <omp.h> under #ifdef _OPENMP and use clean weft_lr_* filenames."""
    assert (REPO_CSRC / "weft_lr_aligner.hpp").exists()
    assert (REPO_CSRC / "weft_lr_consensus.hpp").exists()
    assert (REPO_CSRC / "weft_lr_layout.hpp").exists()
    assert not list(REPO_CSRC.glob("weft_h1_*.hpp"))
    aln_txt = (REPO_CSRC / "weft_lr_aligner.hpp").read_text()
    assert "#ifdef _OPENMP" in aln_txt
    assert "omp_get_thread_num()" in aln_txt
    assert "omp_set_num_threads(" in aln_txt


def test_v010_lr_denovo_stranded_antisense_separation(tmp_path):
    """Forward-stranded LR de novo keeps overlapping sense/antisense genes separated on the '+' strand."""
    rng = random.Random(42)
    truths, reads = [], []
    for _ in range(6):
        a, mid, b = _rseq(rng, 450), _rseq(rng, 800), _rseq(rng, 450)
        t_s = a + mid + b
        t_a = _rc(mid)
        truths.extend([t_s, t_a])
        for _ in range(40):
            reads.append(_mut(rng, t_s, 0.04))
            reads.append(_mut(rng, t_a, 0.04))
    fq = tmp_path / "anti.fq"
    fa = tmp_path / "anti.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
    contigs = _read_fa(fa)
    assert len(contigs) == len(truths)
    for t in truths:
        best_fwd = max((_kmer_hit(c, t) for c in contigs), default=0.0)
        assert best_fwd >= 0.70, f"Missing forward-strand antisense contig (best_fwd={best_fwd:.3f})"


def test_v010_lr_denovo_diverged_repeat_zero_chimeras(tmp_path):
    """Mixed random reads sharing a 300-bp 12%-diverged internal repeat + 5 real genes emit 0 false contigs."""
    rng = random.Random(101)
    rep = _rseq(rng, 300)
    reads = []
    for _ in range(600):
        reads.append(_rseq(rng, 450) + _mut(rng, rep, 0.12) + _rseq(rng, 450))
    truths = [_rseq(rng, 1400) for _ in range(5)]
    for t in truths:
        for _ in range(25):
            reads.append(_mut(rng, t, 0.04))
    fq = tmp_path / "rep_mix.fq"
    fa = tmp_path / "rep_mix.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
    contigs = _read_fa(fa)
    assert len(contigs) == 5, f"Expected exactly 5 real contigs (0 repeat chimeras), got {len(contigs)}"


def test_v010_pe_ref_spurious_2_3_read_gtag_null(tmp_path):
    """Planted varied-position 3-read spurious GT-AG junctions in real PE genes stay strictly calibrated."""
    rng = random.Random(2310)
    n_genes = 20
    chrom_chunks = [_rseq(rng, 500)]
    genes = []
    pos = 500
    for _ in range(n_genes):
        e1s, e1e = pos, pos + 500
        e2s, e2e = e1e + 400, e1e + 900
        e3s, e3e = e2e + 400, e2e + 900
        gseq = list(_rseq(rng, 2300))
        gseq[500:502] = list("GT"); gseq[898:900] = list("AG")
        gseq[1400:1402] = list("GT"); gseq[1798:1800] = list("AG")
        gseq[250:252] = list("GT"); gseq[1148:1150] = list("AG")
        gseq[1150:1152] = list("GT"); gseq[2048:2050] = list("AG")
        chrom_chunks.append("".join(gseq))
        chrom_chunks.append(_rseq(rng, 2000))
        genes.append((e1s, e1e, e2s, e2e, e3s, e3e))
        pos += 4300
    chrom_seq = "".join(chrom_chunks)
    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{chrom_seq}\n")
    pysam.faidx(str(fa))
    bam = tmp_path / "sp.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(chrom_seq)}]}
    recs = []
    ridx = 0

    def _add_pe(s1, c1, s2, c2, nm):
        a1 = pysam.AlignedSegment()
        a1.query_name = nm; a1.flag = 99; a1.reference_id = 0; a1.reference_start = s1
        a1.mapping_quality = 60; a1.cigar = c1
        q1 = sum(l for op, l in c1 if op == 0)
        a1.query_sequence = "A" * q1; a1.query_qualities = pysam.qualitystring_to_array("I" * q1)
        a1.next_reference_id = 0; a1.next_reference_start = s2; a1.template_length = (s2 + 100) - s1
        a1.set_tag("XS", "+")
        a2 = pysam.AlignedSegment()
        a2.query_name = nm; a2.flag = 147; a2.reference_id = 0; a2.reference_start = s2
        a2.mapping_quality = 60; a2.cigar = c2
        q2 = sum(l for op, l in c2 if op == 0)
        a2.query_sequence = "A" * q2; a2.query_qualities = pysam.qualitystring_to_array("I" * q2)
        a2.next_reference_id = 0; a2.next_reference_start = s1; a2.template_length = -a1.template_length
        a2.set_tag("XS", "+")
        recs.extend([a1, a2])

    def _mk(exons, tx_off, rlen=100):
        rem, need, cig, rs, pe = tx_off, rlen, [], None, 0
        for es, ee in exons:
            el = ee - es
            if rem >= el:
                rem -= el; continue
            tk = min(need, el - rem)
            if rs is None:
                rs = es + rem
            else:
                cig.append((3, es - pe))
            cig.append((0, tk))
            pe = es + rem + tk
            rem = 0; need -= tk
            if need == 0:
                break
        return rs, cig

    for e1s, e1e, e2s, e2e, e3s, e3e in genes:
        exons = [(e1s, e1e), (e2s, e2e), (e3s, e3e)]
        for _ in range(75):
            t1 = rng.randint(0, 1200)
            s1, c1 = _mk(exons, t1); s2, c2 = _mk(exons, t1 + 200)
            _add_pe(s1, c1, s2, c2, f"t{ridx}"); ridx += 1
        for j in range(3):
            ov1 = 35 + j * 10
            _add_pe(e1s + 250 - ov1, [(0, ov1), (3, 900), (0, 100 - ov1)], e2s + 280 + j * 15, [(0, 100)], f"s1_{ridx}"); ridx += 1
            _add_pe(e2s + 250 - ov1, [(0, ov1), (3, 900), (0, 100 - ov1)], e3s + 280 + j * 15, [(0, 100)], f"s2_{ridx}"); ridx += 1
    recs.sort(key=lambda r: (r.reference_start, r.query_name))
    with pysam.AlignmentFile(bam, "wb", header=hdr) as bf:
        for r in recs:
            bf.write(r)
    pysam.index(str(bam))
    gtf = tmp_path / "out.gtf"
    subprocess.run([sys.executable, "-m", "weft.cli", "assemble", "-t", "2", "--ref", str(fa), "-o", str(gtf), "--bam", str(bam)], check=True, capture_output=True)
    true_ics = {((e1e, e2s), (e2e, e3s)) for (e1s, e1e, e2s, e2e, e3s, e3e) in genes}
    tx_ex = {}
    for ln in gtf.read_text().splitlines():
        if ln.startswith("#"):
            continue
        p = ln.split("\t")
        if p[2] == "exon":
            tid = [x for x in p[8].split(";") if "transcript_id" in x][0].split('"')[1]
            tx_ex.setdefault(tid, []).append((int(p[3]) - 1, int(p[4])))
    false_iso = sum(
        1 for exs in tx_ex.values()
        if tuple((sorted(exs)[i][1], sorted(exs)[i + 1][0]) for i in range(len(exs) - 1)) not in true_ics
    )
    assert false_iso <= 4, f"Too many false isoforms from 3-read spurious GT-AG junctions: {false_iso}"


def test_v010_lr_denovo_5prime_truncation_and_contained_alt_tss(tmp_path):
    """Peak-sharpness degradation test suppresses 5'-truncation over-splitting while recovering contained alt-TSS at 0.5x and 1.0x."""
    rng = random.Random(7123)
    L = 2000
    truths = [_rseq(rng, L) for _ in range(20)]
    reads = []
    for t in truths:
        for _ in range(50):
            cut = int(rng.expovariate(3.0 / L))
            while cut > int(0.75 * L):
                cut = int(rng.expovariate(3.0 / L))
            reads.append(_mut(rng, t[cut:] + "A" * 25, 0.05))
    fq1 = tmp_path / "trunc.fq"
    fa1 = tmp_path / "trunc.fa"
    _write_fq(fq1, reads)
    weft.assemble_denovo(str(fq1), str(fa1), stranded="forward", threads=2)
    contigs1 = _read_fa(fa1)
    assert len(contigs1) <= 23, f"5'-truncation over-split 20 single-isoform genes into {len(contigs1)} contigs"
    assert sum(1 for c in contigs1 if len(c) >= 0.85 * L) >= 18

    for mult in (0.5, 1.0):
        rng2 = random.Random(int(9100 + mult * 100))
        r2, parents, children = [], [], []
        for _ in range(6):
            t = _rseq(rng2, 1500)
            c_seq = t[700:]
            parents.append(t); children.append(c_seq)
            for _ in range(40):
                r2.append(_mut(rng2, t + "A" * 25, 0.05))
            for _ in range(int(round(40 * mult))):
                r2.append(_mut(rng2, c_seq + "A" * 25, 0.05))
        fq2 = tmp_path / f"alt_{mult}.fq"
        fa2 = tmp_path / f"alt_{mult}.fa"
        _write_fq(fq2, r2)
        weft.assemble_denovo(str(fq2), str(fa2), stranded="forward", threads=2)
        c2 = _read_fa(fa2)
        hits = sum(
            1 for cs in children
            if any(abs(len(x) - 800) <= 90 and _kmer_hit(x, cs) >= 0.65 for x in c2)
        )
        assert hits >= 5, f"Lost true contained alt-TSS isoforms at {mult}x depth ({hits}/6)"


def test_v010_shared_3prime_linear_and_uniform_5pct_minor_isoform(tmp_path):
    """Shared-3' grouping scales near-linearly and uniform-depth 5% minor isoform is recovered at 1500x."""
    rng = random.Random(303)
    e1, e2, e3 = _rseq(rng, 550), _rseq(rng, 450), _rseq(rng, 550)
    t_maj = e1 + e2 + e3
    t_min = e1 + e3
    reads = [_mut(rng, t_maj, 0.03) for _ in range(1425)] + [_mut(rng, t_min, 0.03) for _ in range(75)]
    fq = tmp_path / "minor5.fq"
    fa = tmp_path / "minor5.fa"
    _write_fq(fq, reads)
    t0 = time.monotonic()
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
    dt = time.monotonic() - t0
    contigs = _read_fa(fa)
    assert len(contigs) == 2, f"Expected 2 isoforms (95%/5% uniform depth), got {len(contigs)}"
    assert dt < 45.0, f"Unexpectedly slow shared-3' locus ({dt:.2f}s)"


def test_v010_threads_zero_auto_determinism(tmp_path):
    """threads=0 auto-threading produces identical contigs to explicit threads=2."""
    rng = random.Random(515)
    reads = []
    for _ in range(4):
        t = _rseq(rng, 1200)
        for _ in range(20):
            reads.append(_mut(rng, t, 0.04))
    fq = tmp_path / "t0.fq"
    fa0 = tmp_path / "o0.fa"
    fa2 = tmp_path / "o2.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa0), stranded="forward", threads=0)
    weft.assemble_denovo(str(fq), str(fa2), stranded="forward", threads=2)
    assert _read_fa(fa0) == _read_fa(fa2)


def test_v010_small_panel_uneven_depth_exon_skip(tmp_path):
    """Small-panel uneven-depth genes (10 genes, 40x-355x) preserve 0.5x exon-skip isoforms."""
    rng = random.Random(111)
    reads, skips = [], []
    for g in range(10):
        e1, e2, e3 = _rseq(rng, 400), _rseq(rng, 250), _rseq(rng, 450)
        tmaj, tskp, talt = e1 + e2 + e3, e1 + e3, e2 + e3
        skips.append(tskp)
        d = 40 + g * 35
        for _ in range(d):
            reads.append(_mut(rng, tmaj + "A" * 20, 0.05))
        for _ in range(d // 2):
            reads.append(_mut(rng, tskp + "A" * 20, 0.05))
        for _ in range(d // 3):
            reads.append(_mut(rng, talt + "A" * 20, 0.05))
    fq = tmp_path / "sp10.fq"
    fa = tmp_path / "sp10.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
    contigs = _read_fa(fa)
    got = sum(1 for ts in skips if any(abs(len(c) - len(ts)) <= 80 and _kmer_hit(c, ts) >= 0.70 for c in contigs))
    assert got >= 9, f"Lost small-panel uneven-depth exon-skip isoforms ({got}/10)"


def test_v010_ligation_chimera_null(tmp_path):
    """Forward-stranded 40-gene ligation chimeras (5% rate at 5% and 10% error) produce <= 1 extra contig."""
    for err in (0.05, 0.10):
        rng = random.Random(int(3050 + err * 10000))
        truths = [_rseq(rng, rng.randint(900, 1800)) for _ in range(40)]
        reads = [_mut(rng, t + "A" * 20, err) for t in truths for _ in range(35)]
        for _ in range(int(round(len(reads) * 0.05))):
            a, b = rng.choice(truths), rng.choice(truths)
            reads.append(_mut(rng, a + "A" * 15 + b + "A" * 20, err))
        fq = tmp_path / f"chim_{int(err*100)}.fq"
        fa = tmp_path / f"chim_{int(err*100)}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
        contigs = _read_fa(fa)
        assert len(contigs) <= 41, f"Ligation chimeras at {int(err*100)}% error emitted {len(contigs) - 40} extra contigs"


def test_v010_249nt_noisy_router(tmp_path):
    """249-nt 10%-error reads route cleanly to the LR engine without a 250-nt cliff (recover >= 28/30)."""
    rng = random.Random(249)
    truths = [_rseq(rng, 249) for _ in range(30)]
    reads = [_mut(rng, t, 0.10) for t in truths for _ in range(30)]
    fq = tmp_path / "r249.fq"
    fa = tmp_path / "r249.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=2)
    contigs = _read_fa(fa)
    got = sum(1 for t in truths if any(_kmer_hit(c, t, k=11) >= 0.50 for c in contigs))
    assert got >= 28, f"249-nt 10%-error cliff dropped recovery to {got}/30"


def test_v010_high_depth_contained_alt_tss_200x(tmp_path):
    """Length-ineligible partners do not starve shorter contained isoforms at 200+200 reads."""
    rng = random.Random(2002)
    reads, shorts = [], []
    for _ in range(10):
        parent = _rseq(rng, 1500)
        child = parent[700:]
        shorts.append(child)
        for _ in range(200):
            reads.append(_mut(rng, parent + "A" * 25, 0.05))
        for _ in range(200):
            reads.append(_mut(rng, child + "A" * 25, 0.05))
    fq = tmp_path / "alt200.fq"
    fa = tmp_path / "alt200.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
    contigs = _read_fa(fa)
    got = sum(1 for ch in shorts if any(abs(len(c) - len(ch)) <= 90 and _kmer_hit(c, ch) >= 0.65 for c in contigs))
    assert got >= 9, f"High-depth contained alt-TSS (200+200) starved: {got}/10"


def test_v010_small_exon_42nt_at_10pct_error(tmp_path):
    """Duplicate collapse (< D) preserves accepted 42-nt exon-skip isoforms at 10% error."""
    rng = random.Random(4210)
    reads, pairs = [], []
    for _ in range(10):
        e1, e2, e3 = _rseq(rng, 550), _rseq(rng, 42), _rseq(rng, 550)
        t_long, t_short = e1 + e2 + e3, e1 + e3
        pairs.append((t_long, t_short))
        for _ in range(50):
            reads.append(_mut(rng, t_long + "A" * 20, 0.10))
        for _ in range(50):
            reads.append(_mut(rng, t_short + "A" * 20, 0.10))
    fq = tmp_path / "ex42.fq"
    fa = tmp_path / "ex42.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
    contigs = _read_fa(fa)
    both = 0
    for tl, ts in pairs:
        hits = [c for c in contigs if _kmer_hit(c, ts, k=13) >= 0.55]
        has_l = any(abs(len(c) - len(tl)) <= 16 for c in hits)
        has_s = any(abs(len(c) - len(ts)) <= 16 for c in hits)
        if has_l and has_s:
            both += 1
    assert both >= 8, f"42-nt exon-skip isoforms at 10% error merged away: {both}/10"


def test_v010_growth_table_no_minor_isoform_wipeout(tmp_path):
    """Low-count intron-retention bins never extrapolate upward to wipe out real 30%-usage minor isoforms."""
    import numpy as np
    A = np.frombuffer(b"ACGT", np.uint8)
    for seed, G, frac in [(21, 120, 0.2), (48, 120, 0.2), (59, 120, 0.2), (60, 240, 0.1), (64, 240, 0.1), (22, 120, 0.2)]:
        rng = np.random.default_rng(7000 + seed)
        rs = lambda n: rng.integers(0, 4, n).astype(np.uint8)
        def mut(s, e=0.05):
            u = rng.random(len(s))
            sub = u < 0.4 * e
            dl = (u >= 0.4 * e) & (u < 0.7 * e)
            ins = (u >= 0.7 * e) & (u < e)
            o = s.copy()
            o[sub] = (s[sub] + rng.integers(1, 4, int(sub.sum()))) % 4
            rep = np.ones(len(s), int)
            rep[dl] = 0
            rep[ins] = 2
            r = np.repeat(o, rep)
            r[(np.cumsum(rep) - 1)[ins]] = rng.integers(0, 4, int(ins.sum()))
            return r.astype(np.uint8)
        cat = lambda *x: np.concatenate(x + (np.zeros(20, np.uint8),))
        R, real = [], []
        for _ in range(G):
            a, x, b, iv = rs(400), rs(200), rs(400), rs(150)
            N = int(rng.integers(25, 140))
            lam = rng.uniform(0.02, 0.06)
            R += [mut(cat(a, x, b)) for _ in range(N)]
            R += [mut(cat(a, iv, x, b)) for _ in range(rng.poisson(lam * N))]
            if rng.random() < frac:
                z = rs(150)
                m = int(0.3 / 0.7 * N)
                real.append((A[z].tobytes().decode(), m))
                R += [mut(cat(a, x, z, b)) for _ in range(m)]
        fq = tmp_path / f"wipe_{seed}.fq"
        fa = tmp_path / f"wipe_{seed}.fa"
        with open(fq, "w") as f:
            for k, r in enumerate(R):
                f.write(f"@{k}\n{A[r].tobytes().decode()}\n+\n{'I' * len(r)}\n")
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        C = _read_fa(fa)
        got = sum(1 for z, _ in real if any(sum(z[j:j + 15] in c for j in range(0, 136, 5)) >= 14 for c in C))
        assert got == len(real), f"Seed {seed}: recovered {got}/{len(real)} real 30% minor isoforms"


def test_v010_error_floor_monotone_grid(tmp_path):
    """Closed-form error-calibrated Poisson floor Growth::preal(n, N) is strictly monotone in n and N across eps."""
    import shutil
    import subprocess
    cxx = shutil.which("g++") or shutil.which("clang++")
    if not cxx:
        return
    src = r"""
#include <cstdio>
#include "weft_lr_layout.hpp"
int main() {
    int inv_n = 0, inv_N = 0;
    for (double eps : {0.001, 0.005, 0.01, 0.03, 0.05, 0.08, 0.12, 0.18}) {
        wl::Growth gr;
        gr.eps_err = eps;
        for (int N : {1, 2, 5, 10, 25, 50, 100, 300, 1000, 5000}) {
            double prev = -1.0;
            for (int n = 1; n <= 120; ++n) {
                double p = gr.preal(n, N);
                if (p + 1e-12 < prev) { ++inv_n; break; }
                prev = p;
            }
        }
        for (int n = 1; n <= 80; ++n) {
            double prev = 2.0;
            for (int N : {1, 2, 5, 10, 25, 50, 100, 300, 1000, 5000}) {
                double p = gr.preal(n, N);
                if (p > prev + 1e-12) { ++inv_N; break; }
                prev = p;
            }
        }
    }
    printf("%d %d\n", inv_n, inv_N);
    return (inv_n == 0 && inv_N == 0) ? 0 : 1;
}
"""
    cpp = tmp_path / "check_mono.cpp"
    exe = tmp_path / "check_mono"
    cpp.write_text(src)
    subprocess.run([cxx, "-O2", "-std=c++20", f"-I{REPO_CSRC}", str(cpp), "-o", str(exe)], check=True)
    r = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
    assert r.stdout.strip() == "0 0", f"Growth::preal monotonicity inversions: {r.stdout.strip()}"


def test_v010_deep_alt_first_exon_200x(tmp_path):
    """Nearest-length-first seed scanning preserves alternative-first-exon isoforms at 200x depth."""
    import numpy as np
    rng = np.random.default_rng(1)
    A = np.frombuffer(b"ACGT", np.uint8)
    rs = lambda n: rng.integers(0, 4, n).astype(np.uint8)
    def mut(s, e=0.05):
        u = rng.random(len(s))
        sub = u < 0.4 * e
        dl = (u >= 0.4 * e) & (u < 0.7 * e)
        ins = (u >= 0.7 * e) & (u < e)
        o = s.copy()
        o[sub] = (s[sub] + rng.integers(1, 4, int(sub.sum()))) % 4
        rep = np.ones(len(s), int)
        rep[dl] = 0
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = rng.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)
    R, own = [], []
    for _ in range(10):
        a, f = rs(2400), rs(400)
        own.append(A[f].tobytes().decode())
        t = np.zeros(25, np.uint8)
        R += [mut(np.concatenate((a, t))) for _ in range(200)]
        R += [mut(np.concatenate((f, a[1200:], t))) for _ in range(200)]
    fq = tmp_path / "alt_exon_200.fq"
    fa = tmp_path / "alt_exon_200.fa"
    with open(fq, "w") as h:
        for k, r in enumerate(R):
            h.write(f"@{k}\n{A[r].tobytes().decode()}\n+\n{'I' * len(r)}\n")
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
    C = _read_fa(fa)
    got = sum(1 for z in own if any(sum(z[j:j + 15] in c for j in range(0, 386, 5)) >= 39 for c in C))
    assert got >= 9, f"Deep alternative-first-exon isoforms starved at 200x: {got}/10"


def test_v010_contained_alt_tss_preserved_with_third_isoform(tmp_path):
    """A third spliced isoform (skip outside C or extra exon inside C) must not delete a sharp contained alt-TSS."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)

    def _mut_np(rng, s, e=0.05):
        u = rng.random(len(s))
        sub = u < 0.4 * e
        dl = (u >= 0.4 * e) & (u < 0.7 * e)
        ins = (u >= 0.7 * e) & (u < e)
        o = s.copy()
        o[sub] = (s[sub] + rng.integers(1, 4, int(sub.sum()))) % 4
        rep = np.ones(len(s), int)
        rep[dl] = 0
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = rng.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    # Case 1: K skips an exon outside C (length ratio 0.65)
    rng1 = np.random.default_rng(1085)
    reads1, cs1 = [], []
    for _ in range(10):
        P = rng1.integers(0, 4, 1500).astype(np.uint8)
        C = P[525:]
        K = np.concatenate((P[:187], P[337:]))
        cs1.append(A[C].tobytes().decode())
        tail = np.zeros(25, np.uint8)
        reads1 += [A[_mut_np(rng1, np.concatenate((P, tail)))].tobytes().decode() for _ in range(100)]
        reads1 += [A[_mut_np(rng1, np.concatenate((C, tail)))].tobytes().decode() for _ in range(100)]
        reads1 += [A[_mut_np(rng1, np.concatenate((K, tail)))].tobytes().decode() for _ in range(20)]
    fq1, fa1 = tmp_path / "tri1.fq", tmp_path / "tri1.fa"
    _write_fq(fq1, reads1)
    weft.assemble_denovo(str(fq1), str(fa1), stranded="forward", threads=4)
    out1 = _read_fa(fa1)
    got1 = sum(1 for ch in cs1 if any(abs(len(c) - len(ch)) <= 80 and _kmer_hit(c, ch) >= 0.70 for c in out1))
    assert got1 >= 9, f"Expected >= 9/10 contained alt-TSS with external exon-skip K, got {got1}/10"

    # Case 2: K inserts an extra 150-nt exon inside C (P and C share the same skip chain)
    rng2 = np.random.default_rng(2001)
    reads2, cs2 = [], []
    for _ in range(10):
        P = rng2.integers(0, 4, 1500).astype(np.uint8)
        C = P[525:]
        ins_ex = rng2.integers(0, 4, 150).astype(np.uint8)
        K = np.concatenate((P[:1000], ins_ex, P[1000:]))
        cs2.append(A[C].tobytes().decode())
        tail = np.zeros(25, np.uint8)
        reads2 += [A[_mut_np(rng2, np.concatenate((P, tail)))].tobytes().decode() for _ in range(100)]
        reads2 += [A[_mut_np(rng2, np.concatenate((C, tail)))].tobytes().decode() for _ in range(100)]
        reads2 += [A[_mut_np(rng2, np.concatenate((K, tail)))].tobytes().decode() for _ in range(40)]
    fq2, fa2 = tmp_path / "tri2.fq", tmp_path / "tri2.fa"
    _write_fq(fq2, reads2)
    weft.assemble_denovo(str(fq2), str(fa2), stranded="forward", threads=4)
    out2 = _read_fa(fa2)
    got2 = sum(1 for ch in cs2 if any(abs(len(c) - len(ch)) <= 80 and _kmer_hit(c, ch) >= 0.70 for c in out2))
    assert got2 >= 9, f"Expected >= 9/10 contained alt-TSS with internal extra-exon K, got {got2}/10"


def test_v010_pure_short_tandem_repeat_null(tmp_path):
    """Pure period-3 (CAG) and period-6 (TTAGGG) tandem-repeat reads emit 0 false contigs alongside real genes."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)
    bmap = np.zeros(256, np.uint8)
    bmap[ord("A")], bmap[ord("C")], bmap[ord("G")], bmap[ord("T")] = 0, 1, 2, 3

    def _mut_np(rng, s, e=0.05):
        u = rng.random(len(s))
        sub = u < 0.4 * e
        dl = (u >= 0.4 * e) & (u < 0.7 * e)
        ins = (u >= 0.7 * e) & (u < e)
        o = s.copy()
        o[sub] = (s[sub] + rng.integers(1, 4, int(sub.sum()))) % 4
        rep = np.ones(len(s), int)
        rep[dl] = 0
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = rng.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    for unit, seed in [("CAG", 3031), ("TTAGGG", 3061)]:
        rng = np.random.default_rng(seed)
        reads, reals = [], []
        for _ in range(5):
            g = rng.integers(0, 4, 1400).astype(np.uint8)
            reals.append(A[g].tobytes().decode())
            tail = np.zeros(25, np.uint8)
            reads += [A[_mut_np(rng, np.concatenate((g, tail)))].tobytes().decode() for _ in range(25)]
        u_num = bmap[np.frombuffer((unit * 600).encode(), np.uint8)]
        for _ in range(1500):
            L = int(rng.integers(600, 1501))
            reads.append(A[_mut_np(rng, u_num[:L])].tobytes().decode())
        fq, fa = tmp_path / f"str_{unit}.fq", tmp_path / f"str_{unit}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        contigs = _read_fa(fa)
        got_real = sum(1 for g in reals if any(_kmer_hit(c, g) >= 0.70 for c in contigs))
        assert got_real == 5, f"{unit}: expected 5/5 real genes, got {got_real}/5"
        assert len(contigs) == 5, f"{unit}: expected 0 false STR contigs (5 total), got {len(contigs)}"


def test_v010_large_panel_minor_isoforms_with_intron_retention(tmp_path):
    """Large 400-gene and 600-gene panels with 2-6% intron retention must preserve real 30%-usage minor isoforms."""
    import numpy as np

    B = np.frombuffer(b"ACGT", np.uint8)
    for seed, n_genes in ((1, 400), (3, 400), (1, 600)):
        rng = np.random.default_rng(seed)
        rs = lambda n: rng.integers(0, 4, n).astype(np.uint8)

        def _mut_np(s, err=0.05):
            u = rng.random(len(s))
            sub = u < 0.4 * err
            dl = (u >= 0.4 * err) & (u < 0.7 * err)
            ins = (u >= 0.7 * err) & (u < err)
            o = s.copy()
            o[sub] = (s[sub] + rng.integers(1, 4, int(sub.sum()))) % 4
            rep = np.ones(len(s), int)
            rep[dl] = 0
            rep[ins] = 2
            q = np.repeat(o, rep)
            q[(np.cumsum(rep) - 1)[ins]] = rng.integers(0, 4, int(ins.sum()))
            return B[q].tobytes().decode()

        tail = np.zeros(20, np.uint8)
        reads, real = [], []
        for _ in range(n_genes):
            a, x, b, iv = rs(400), rs(200), rs(400), rs(150)
            N = int(rng.integers(25, 140))
            lam = rng.uniform(0.02, 0.06)
            reads += [_mut_np(np.concatenate((a, x, b, tail))) for _ in range(N)]
            reads += [_mut_np(np.concatenate((a, iv, x, b, tail))) for _ in range(rng.poisson(lam * N))]
            if rng.random() < 0.4:
                z = rs(150)
                m = int(0.30 / 0.70 * N)
                real.append(B[z].tobytes().decode())
                reads += [_mut_np(np.concatenate((a, x, z, b, tail))) for _ in range(m)]
        fq = tmp_path / f"lg_{n_genes}_{seed}.fq"
        fa = tmp_path / f"lg_{n_genes}_{seed}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        C = _read_fa(fa)
        got = sum(1 for z in real if any(sum(z[j:j + 15] in c for j in range(0, 136, 5)) >= 14 for c in C))
        assert got >= len(real) - 2, f"G={n_genes} seed={seed}: expected ~100% minor recovery, got {got}/{len(real)}"


def test_v010_swapped_mutually_exclusive_exons_no_hybrids(tmp_path):
    """Unequal and equal-length swapped internal exons must be assembled with exact exon sequences and no hybrids."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)
    txt = lambda a: A[a].tobytes().decode()

    def _mut_np(g, x, e=0.05):
        u = g.random(len(x))
        o = x.copy()
        s = u < 0.4 * e
        o[s] = (x[s] + g.integers(1, 4, int(s.sum()))) % 4
        rep = np.ones(len(x), int)
        rep[(u >= 0.4 * e) & (u < 0.7 * e)] = 0
        ins = (u >= 0.7 * e) & (u < e)
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = g.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    cat = lambda *x: np.concatenate(x + (np.zeros(20, np.uint8),))
    has_exon = lambda c, e: sum(txt(e)[j:j + 15] in c for j in range(len(e) - 14)) >= 0.75 * (len(e) - 14)

    for l1, l2, err in ((150, 190, 0.05), (150, 190, 0.01), (120, 120, 0.05)):
        g = np.random.default_rng(11)
        rs = lambda n: g.integers(0, 4, n).astype(np.uint8)
        reads, exons = [], []
        for _ in range(20):
            a, e1, e2, b = rs(500), rs(l1), rs(l2), rs(900)
            exons.append((e1, e2))
            reads += [txt(_mut_np(g, cat(a, ex, b), err)) for ex in (e1, e2) for _ in range(60)]
        fq = tmp_path / f"mxe_{l1}_{l2}_{int(err * 100)}.fq"
        fa = tmp_path / f"mxe_{l1}_{l2}_{int(err * 100)}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        C = _read_fa(fa)
        got1 = sum(any(has_exon(c, e[0]) for c in C) for e in exons)
        got2 = sum(any(has_exon(c, e[1]) for c in C) for e in exons)
        hyb = sum(1 for c in C if not any(has_exon(c, e[0]) or has_exon(c, e[1]) for e in exons))
        assert got1 >= 19 and got2 >= 19, f"{l1}/{l2}@{err}: expected >=19/20 each, got {got1}/{got2}"
        assert hyb <= 1, f"{l1}/{l2}@{err}: unexpected hybrid contigs: {hyb}"


def test_v010_staggered_same_chain_isoforms_not_fused(tmp_path):
    """Non-contained staggered isoforms sharing a splice chain must stay separate and never fuse into a phantom union."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)
    txt = lambda a: A[a].tobytes().decode()

    def _mut_np(g, x, e=0.05):
        u = g.random(len(x))
        o = x.copy()
        s = u < 0.4 * e
        o[s] = (x[s] + g.integers(1, 4, int(s.sum()))) % 4
        rep = np.ones(len(x), int)
        rep[(u >= 0.4 * e) & (u < 0.7 * e)] = 0
        ins = (u >= 0.7 * e) & (u < e)
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = g.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    cat = lambda *x: np.concatenate(x + (np.zeros(20, np.uint8),))
    g = np.random.default_rng(11)
    rs = lambda n: g.integers(0, 4, n).astype(np.uint8)
    reads = []
    for _ in range(10):
        a1, a2, x, b1, b2 = rs(500), rs(400), rs(200), rs(500), rs(500)
        reads += [txt(_mut_np(g, cat(*p), 0.05)) for p, n in (((a1, a2, b1), 80), ((a2, b1, b2), 80), ((a1, a2, x, b1, b2), 60)) for _ in range(n)]
    fq = tmp_path / "stagger.fq"
    fa = tmp_path / "stagger.fa"
    _write_fq(fq, reads)
    weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
    lens = [len(c) for c in _read_fa(fa)]
    real_ud = sum(1340 < ln < 1460 for ln in lens)
    fused = sum(1840 < ln < 1960 for ln in lens)
    real_f = sum(2040 < ln < 2160 for ln in lens)
    assert real_ud == 20 and fused == 0 and real_f == 10, f"Staggered fusion bug: U/D={real_ud}/20, fused={fused}, F={real_f}/10"


def test_v010_swapped_exons_exact_junctions_100genes_1pct(tmp_path):
    """100-gene swapped-exon panels at 1% error must recover exact exon+30nt junctions (<=2 edits) with 0 hybrids."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)
    txt = lambda a: A[a].tobytes().decode()

    def _mut_np(g, x, e=0.01):
        u = g.random(len(x))
        o = x.copy()
        s = u < 0.4 * e
        o[s] = (x[s] + g.integers(1, 4, int(s.sum()))) % 4
        rep = np.ones(len(x), int)
        rep[(u >= 0.4 * e) & (u < 0.7 * e)] = 0
        ins = (u >= 0.7 * e) & (u < e)
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = g.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    def _ed(a, b):
        if a == b:
            return 0
        la, lb = len(a), len(b)
        if abs(la - lb) > 40:
            return abs(la - lb) + 40
        prev = list(range(lb + 1))
        for i, ca in enumerate(a, 1):
            cur = [i] + [0] * lb
            for j, cb in enumerate(b, 1):
                cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
            prev = cur
        return prev[lb]

    cat = lambda *x: np.concatenate(x + (np.zeros(20, np.uint8),))
    for l1, l2 in ((60, 90), (150, 190)):
        g = np.random.default_rng(101 + l1 * 7 + l2)
        rs = lambda n: g.integers(0, 4, n).astype(np.uint8)
        reads, genes = [], []
        for _ in range(100):
            a, e1, e2, b = rs(500), rs(l1), rs(l2), rs(900)
            genes.append((txt(a)[-30:], txt(b)[:30], txt(e1), txt(e2)))
            reads += [txt(_mut_np(g, cat(a, ex, b), 0.01)) for ex in (e1, e2) for _ in range(60)]
        fq = tmp_path / f"mxe100_{l1}_{l2}.fq"
        fa = tmp_path / f"mxe100_{l1}_{l2}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        C = _read_fa(fa)
        exact_g, hyb_g = 0, 0
        for lf, rf, e1s, e2s in genes:
            w1, w2 = lf + e1s + rf, lf + e2s + rf
            ok1, ok2, has_hyb = False, False, False
            for c in C:
                p1 = c.find(lf[:15])
                if p1 < 0:
                    continue
                p2 = c.find(rf[-15:], p1 + 15)
                if p2 < 0:
                    continue
                seg = c[p1:p2 + 15]
                d1, d2 = _ed(seg, w1), _ed(seg, w2)
                if d1 <= 2:
                    ok1 = True
                if d2 <= 2:
                    ok2 = True
                if d1 > 0.10 * len(e1s) + 4 and d2 > 0.10 * len(e2s) + 4:
                    has_hyb = True
            if ok1 and ok2:
                exact_g += 1
            if has_hyb:
                hyb_g += 1
        assert exact_g >= 95 and hyb_g == 0, f"{l1}/{l2}@1%: exact={exact_g}/100, hybrids={hyb_g}"


def test_v010_cross_locus_offset_invariance_mod4(tmp_path):
    """Cross-locus fragment consolidation must absorb fragments at every start offset mod 4 (900, 901, 902, 903)."""
    import numpy as np

    A = np.frombuffer(b"ACGT", np.uint8)
    txt = lambda a: A[a].tobytes().decode()

    def _mut_np(g, x, e=0.01):
        u = g.random(len(x))
        o = x.copy()
        s = u < 0.4 * e
        o[s] = (x[s] + g.integers(1, 4, int(s.sum()))) % 4
        rep = np.ones(len(x), int)
        rep[(u >= 0.4 * e) & (u < 0.7 * e)] = 0
        ins = (u >= 0.7 * e) & (u < e)
        rep[ins] = 2
        r = np.repeat(o, rep)
        r[(np.cumsum(rep) - 1)[ins]] = g.integers(0, 4, int(ins.sum()))
        return r.astype(np.uint8)

    cat = lambda *x: np.concatenate(x + (np.zeros(20, np.uint8),))
    for off in (900, 901, 902, 903):
        g = np.random.default_rng(77)
        rs = lambda n: g.integers(0, 4, n).astype(np.uint8)
        reads = []
        for _ in range(20):
            t = rs(1500)
            reads += [txt(_mut_np(g, cat(t), 0.01)) for _ in range(60)]
            reads += [txt(_mut_np(g, cat(t[off:]), 0.01)) for _ in range(6)]
        fq = tmp_path / f"off_{off}.fq"
        fa = tmp_path / f"off_{off}.fa"
        _write_fq(fq, reads)
        weft.assemble_denovo(str(fq), str(fa), stranded="forward", threads=4)
        extra = max(0, len(_read_fa(fa)) - 20)
        assert extra == 0, f"Offset {off} leaked {extra} unabsorbed fragment contigs"
