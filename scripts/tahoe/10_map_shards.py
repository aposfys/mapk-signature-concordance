#!/usr/bin/env python3
"""Locate the Tahoe-100M pseudobulk shards belonging to specific cell lines.

The pseudobulk_differential_expression config is 89 GB across 1026 shards, but
it is clustered by cell line, in contiguous runs of about 20 shards. Parquet
footers carry per-column min/max statistics, so the cell lines in a shard can
be read without downloading any row data.

A shard at a run boundary holds the tail of one cell line and the head of the
next. It belongs to both runs: 11_fetch_subset.py filters rows by cell line, so
a boundary shard costs one extra download and loses nothing. Leaving those
shards out drops whole contrasts.

Two cost controls matter here. Scanning all 1026 footers with high concurrency
trips HuggingFace rate limiting (HTTP 429) and stalls; and it is unnecessary,
because runs are contiguous. So this samples every `stride` shards (stride must
be shorter than the shortest run), then walks outward from each hit to find the
exact run boundaries -- only for the cell lines actually requested.

Usage: 10_map_shards.py <config_yaml> <out_json> [stride] [workers]
"""

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import pyarrow.parquet as pq
import yaml
from huggingface_hub import HfFileSystem

BASE = "datasets/tahoebio/Tahoe-100M/metadata/pseudobulk_differential_expression"
COL = "Cell_Name_Vevo"
N_SHARDS = 1026


def shard_cell_lines(i: int, fs: HfFileSystem, retries: int = 5) -> frozenset[str]:
    """Cell lines present in shard i, from the parquet footer only.

    Statistics are read across *every* row group, not just the first: a shard
    at a run boundary holds two cell lines, and row group 0 shows only one.
    Min/max would hide a third line sitting between two others, which cannot
    happen while runs are longer than one shard.

    A footer that cannot be read raises. Returning "no cell line" instead would
    end the boundary walk early and silently shorten the run.
    """
    path = f"{BASE}/train-{i:05d}-of-{N_SHARDS:05d}.parquet"
    for attempt in range(retries):
        try:
            with fs.open(path, "rb") as fh:
                md = pq.ParquetFile(fh).metadata
                names = [md.schema.column(j).name for j in range(md.num_columns)]
                j = names.index(COL)
                values = set()
                for g in range(md.num_row_groups):
                    st = md.row_group(g).column(j).statistics
                    values.update((st.min, st.max))
                return frozenset(values)
        except Exception as exc:
            if attempt == retries - 1:
                raise RuntimeError(
                    f"shard {i}: footer unreadable after {retries} attempts "
                    f"({type(exc).__name__}: {exc}). Re-run; HuggingFace may be "
                    "rate limiting."
                ) from exc
            time.sleep(1.5 * (attempt + 1))  # back off on 429
    raise AssertionError("unreachable")


def map_runs(wanted, probed: dict, n_shards: int, lines_of) -> dict[str, list[int]]:
    """Contiguous shard run of each wanted cell line, boundary shards included.

    `probed` maps shard index to the cell lines found there by the sparse scan
    and is filled in as the walk reads more shards. `lines_of(i)` reads one.
    """
    def lines(i: int) -> frozenset[str]:
        if i not in probed:
            probed[i] = lines_of(i)
        return probed[i]

    mapping: dict[str, list[int]] = {}
    for start in sorted(probed):
        for cell in sorted(probed[start] & set(wanted)):
            if cell in mapping:
                continue
            run = [start]
            for step in (-1, 1):
                i = start + step
                while 0 <= i < n_shards and cell in lines(i):
                    run.append(i)
                    i += step
            mapping[cell] = sorted(run)

    # A second run of the same line elsewhere would be missed by the walk.
    for i, found in probed.items():
        for cell in found & set(mapping):
            if i not in mapping[cell]:
                raise RuntimeError(
                    f"{cell} also appears in shard {i}, outside its run "
                    f"{mapping[cell][0]}..{mapping[cell][-1]}; runs are not contiguous."
                )
    return mapping


def main() -> None:
    config_path, out_path = sys.argv[1:3]
    stride = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4

    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)["tahoe"]
    wanted = set(cfg["braf_mutant_lines"] + cfg["braf_wildtype_lines"])

    fs = HfFileSystem()
    probes = list(range(0, N_SHARDS, stride))
    print(f"probing {len(probes)} of {N_SHARDS} shards (stride {stride})", flush=True)

    probed: dict[int, frozenset[str]] = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for n, (i, found) in enumerate(
            zip(probes, pool.map(lambda i: shard_cell_lines(i, fs), probes)), 1
        ):
            probed[i] = found
            if n % 25 == 0:
                print(f"  probed {n}/{len(probes)}", flush=True)

    located = sorted(wanted & set().union(*probed.values()))
    print(f"located {len(located)}/{len(wanted)} requested lines: {located}")
    if len(located) < len(wanted):
        print(f"  NOT FOUND at this stride: {sorted(wanted - set(located))}")

    mapping = map_runs(wanted, probed, N_SHARDS, lambda i: shard_cell_lines(i, fs))
    for cell, run in mapping.items():
        shared = sum(len(probed[i]) > 1 for i in run)
        print(f"  {cell}: {len(run)} shards [{run[0]}..{run[-1]}], "
              f"{shared} shared with a neighbouring line", flush=True)

    with open(out_path, "w") as fh:
        json.dump({"n_shards": N_SHARDS, "cell_lines": mapping,
                   "probed": {str(k): sorted(v) for k, v in sorted(probed.items())}},
                  fh, indent=2)
    total = len({i for run in mapping.values() for i in run})
    print(f"\n{len(mapping)} cell lines, {total} shards (~{total * 0.087:.1f} GB) -> {out_path}")


if __name__ == "__main__":
    main()
