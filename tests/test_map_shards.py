"""Tests for the run-finding logic in 10_map_shards.py, with no network."""

import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location(
    "map_shards", ROOT / "scripts" / "tahoe" / "10_map_shards.py"
)
ms = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ms)

# Twelve shards. Shards 3 and 7 sit on a run boundary and hold two lines each.
LAYOUT = {
    0: {"A"}, 1: {"A"}, 2: {"A"}, 3: {"A", "B"}, 4: {"B"}, 5: {"B"}, 6: {"B"},
    7: {"B", "C"}, 8: {"C"}, 9: {"C"}, 10: {"C"}, 11: {"C"},
}


def _run(wanted, probes, layout=LAYOUT):
    probed = {i: frozenset(layout[i]) for i in probes}
    reads = []

    def lines_of(i):
        reads.append(i)
        return frozenset(layout[i])

    return ms.map_runs(set(wanted), probed, len(layout), lines_of), reads


def test_run_includes_both_boundary_shards():
    mapping, _ = _run({"B"}, probes=[0, 5, 10])
    assert mapping == {"B": [3, 4, 5, 6, 7]}


def test_run_found_from_a_probe_that_lands_on_a_boundary_shard():
    mapping, _ = _run({"B", "C"}, probes=[3, 7, 11])
    assert mapping == {"B": [3, 4, 5, 6, 7], "C": [7, 8, 9, 10, 11]}


def test_walk_stops_at_the_table_edges():
    mapping, reads = _run({"A", "C"}, probes=[1, 9])
    assert mapping == {"A": [0, 1, 2, 3], "C": [7, 8, 9, 10, 11]}
    assert min(reads) >= 0 and max(reads) <= 11


def test_unrequested_lines_are_not_mapped():
    mapping, _ = _run({"A"}, probes=[0, 5, 10])
    assert set(mapping) == {"A"}


def test_split_run_is_reported_not_silently_truncated():
    layout = dict(LAYOUT)
    layout[10] = {"C", "A"}  # line A reappears far from its run
    with pytest.raises(RuntimeError, match="not contiguous"):
        _run({"A"}, probes=[1, 10], layout=layout)
