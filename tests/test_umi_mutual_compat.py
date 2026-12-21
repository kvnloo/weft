"""Regression tests for pairwise mutual compatibility and case-insensitive UMI clustering."""
from __future__ import annotations

from weft.umi import _paths_compatible, umi_consensus_union


def test_umi_consensus_union_prevents_chimeric_alternative_exon_stitching() -> None:
    # Both (1, 2, 3, 5) and (1, 2, 4, 5) are compatible with short anchor (1, 2),
    # yet mutually incompatible on [1, 5] (mutually exclusive exons 3 vs 4).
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
    assert not (3 in meus_fwd[0].path and 4 in meus_fwd[0].path)


def test_umi_consensus_union_stitches_mutually_compatible_fragments() -> None:
    reads = [
        {"umi": "TTTTTTTT", "path": (1, 2), "cell_id": 1},
        {"umi": "TTTTTTTT", "path": (1, 2, 3), "cell_id": 1},
        {"umi": "TTTTTTTT", "path": (3, 4, 6), "cell_id": 1},
    ]
    meus, _ = umi_consensus_union(reads, umi_len=8)
    assert len(meus) == 1
    assert meus[0].path == (1, 2, 3, 4, 6)
    assert all(_paths_compatible(tuple(r["path"]), meus[0].path) for r in reads)


def test_umi_consensus_union_normalizes_lowercase_umis_and_satellites() -> None:
    upper = [{"umi": "ACGTACGT", "path": (1, 2, 3), "cell_id": 0}] * 25 + [
        {"umi": "ACGTACGA", "path": (1, 2, 3), "cell_id": 0}
    ]
    lower = [{"umi": r["umi"].lower(), "path": r["path"], "cell_id": r["cell_id"]} for r in upper]
    meus_u, st_u = umi_consensus_union(upper, umi_len=8, eps_umi=0.005)
    meus_l, st_l = umi_consensus_union(lower, umi_len=8, eps_umi=0.005)
    assert st_l == st_u
    assert st_l["n_merged_satellites"] == 1
    assert len(meus_l) == len(meus_u) == 1
    assert meus_l[0].path == meus_u[0].path == (1, 2, 3)
