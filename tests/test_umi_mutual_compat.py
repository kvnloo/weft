"""Regression tests for pairwise-compatible UMI stitching and case-insensitive clustering."""
from __future__ import annotations

import random

import numpy as np

from weft.umi import _paths_compatible, umi_consensus_union


def test_umi_union_does_not_stitch_mutually_exclusive_extensions_under_short_anchor() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": (1, 2), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2, 3, 5), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2, 3, 5), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2, 4, 5), "cell_id": 0},
    ]
    meus_fwd, _ = umi_consensus_union(reads, umi_len=8)
    meus_rev, _ = umi_consensus_union(list(reversed(reads)), umi_len=8)
    assert len(meus_fwd) == 1 and len(meus_rev) == 1
    assert meus_fwd[0].path == (1, 2, 3, 5)
    assert meus_rev[0].path == (1, 2, 3, 5)


def test_umi_union_stitches_mutually_compatible_fragments() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (2, 3, 4, 5), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (5, 6), "cell_id": 0},
    ]
    meus, _ = umi_consensus_union(reads, umi_len=8)
    assert len(meus) == 1
    assert meus[0].path == (1, 2, 3, 4, 5, 6)


def test_umi_clustering_is_case_insensitive_for_hamming1_and_mixed_case() -> None:
    upper = [{"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0} for _ in range(20)] + [
        {"umi": "ACGTACGA", "path": (1, 2, 3), "cell_id": 0}
    ]
    lower = [{"umi": r["umi"].lower(), "path": r["path"], "cell_id": r["cell_id"]} for r in upper]
    mixed = [{"umi": "acgtacgt", "path": (1, 2, 3), "cell_id": 0} for _ in range(10)] + [
        {"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0} for _ in range(10)
    ] + [{"umi": "acgtacga", "path": (1, 2, 3), "cell_id": 0}]

    meus_u, stats_u = umi_consensus_union(upper, umi_len=8)
    meus_l, stats_l = umi_consensus_union(lower, umi_len=8)
    meus_m, stats_m = umi_consensus_union(mixed, umi_len=8)

    assert stats_u["n_merged_satellites"] == 1
    assert stats_l == stats_u
    assert stats_m == stats_u
    assert len(meus_u) == len(meus_l) == len(meus_m) == 1
    assert meus_u[0].path == meus_l[0].path == meus_m[0].path == (1, 2, 3)


def test_umi_numpy_array_paths_including_zero_node() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": np.array([0]), "cell_id": 0},
        {"umi": "ACGTACGT", "path": np.array([0]), "cell_id": 0},
        {"umi": "TTTTTTTT", "path": np.array([1, 2, 3]), "cell_id": 0},
        {"umi": "TTTTTTTT", "path": np.array([2, 3, 4]), "cell_id": 0},
    ]
    meus, _ = umi_consensus_union(reads, umi_len=8)
    paths = sorted(m.path for m in meus)
    assert paths == [(0,), (1, 2, 3, 4)]


def test_umi_count_ties_are_order_invariant() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": (1, 2, 4, 5), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (1, 2, 3, 5), "cell_id": 0},
    ]
    m_fwd, _ = umi_consensus_union(reads, umi_len=8)
    m_rev, _ = umi_consensus_union(list(reversed(reads)), umi_len=8)
    assert m_fwd[0].path == m_rev[0].path == (1, 2, 3, 5)


def test_umi_preserves_empty_path_reads_in_copy_count_and_err_rate() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0, "err_rate": 0.1},
        {"umi": "ACGTACGT", "path": (), "cell_id": 0, "err_rate": 0.1},
        {"umi": "ACGTACGT", "path": (), "cell_id": 0, "err_rate": 0.1},
    ]
    meus, _ = umi_consensus_union(reads, umi_len=8)
    assert len(meus) == 1
    assert meus[0].path == (1, 2, 3)
    assert np.isclose(meus[0].err_rate, 1e-3)


def test_umi_interval_merge_matches_pairwise_reference_on_degenerate_clusters() -> None:
    rng = random.Random(42)
    for _ in range(200):
        reads = []
        for _r in range(rng.randint(3, 18)):
            lo = rng.randint(0, 12)
            hi = rng.randint(lo, 15)
            inner = sorted(rng.sample(range(lo + 1, hi), rng.randint(0, max(0, hi - lo - 1)))) if hi > lo + 1 else []
            p = (lo,) if lo == hi else (lo, *inner, hi)
            reads.append({"umi": "", "path": p, "cell_id": 0})
        by_p: dict[tuple[int, ...], int] = {}
        for r in reads:
            by_p[r["path"]] = by_p.get(r["path"], 0) + 1
        ordered = sorted(by_p.keys(), key=lambda pk: (-by_p[pk], -len(pk), pk))
        acc = [ordered[0]]
        for p in ordered[1:]:
            if all(_paths_compatible(p, ap) for ap in acc):
                acc.append(p)
        expected = tuple(sorted({n for ap in acc for n in ap}))
        meus, _ = umi_consensus_union(reads, umi_len=8)
        assert len(meus) == 1 and meus[0].path == expected

    big_reads = [{"umi": "NNNNNNNN", "path": (2 * i, 2 * i + 1), "cell_id": 0} for i in range(1000)]
    meus_big, _ = umi_consensus_union(big_reads, umi_len=8)
    assert len(meus_big) == 1
    assert len(meus_big[0].path) == 2000


def test_umi_degenerate_chained_and_rejected_long_stress() -> None:
    import time

    chained = [{"umi": "NNNNNNNN", "path": (i, i + 1), "cell_id": 0} for i in range(2000)]
    t0 = time.perf_counter()
    meus_c, _ = umi_consensus_union(chained, umi_len=8)
    dt_c = time.perf_counter() - t0
    assert len(meus_c) == 1
    assert meus_c[0].path == tuple(range(2001))
    assert dt_c < 2.0, f"chained probe too slow: {dt_c:.3f}s"

    base_nodes = tuple(range(2000))
    rej_reads = []
    for i in range(1000):
        rej_reads.append({"umi": "NNNNNNNN", "path": (2 * i, 2 * i + 1), "cell_id": 0})
        rej_reads.append({"umi": "NNNNNNNN", "path": (2 * i, 2 * i + 1), "cell_id": 0})
    for k in range(1000):
        bad_span = base_nodes[:-1] + (2000 + k,)
        rej_reads.append({"umi": "NNNNNNNN", "path": bad_span, "cell_id": 0})
    t0 = time.perf_counter()
    meus_r, _ = umi_consensus_union(rej_reads, umi_len=8)
    dt_r = time.perf_counter() - t0
    assert len(meus_r) == 1
    assert meus_r[0].path == base_nodes
    assert dt_r < 5.0, f"rejected_long probe too slow: {dt_r:.3f}s"


def test_umi_normalizes_non_ascending_paths() -> None:
    reads = [
        {"umi": "ACGTACGT", "path": (3, 1, 2, 2), "cell_id": 0},
        {"umi": "ACGTACGT", "path": (2, 3, 4), "cell_id": 0},
    ]
    meus, _ = umi_consensus_union(reads, umi_len=8)
    assert len(meus) == 1
    assert meus[0].path == (1, 2, 3, 4)
