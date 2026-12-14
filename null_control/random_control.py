"""Random study-set (negative) control for ChEBI-N.

Draws random study sets of leaf classes and runs the normal ChEBI-N enrichment
on them, to show how many classes come out significant when there is nothing
to find.

Scenarios:
  full        leaves drawn from the full ChEBI background, tested against it
  human       leaves drawn from a human background, tested against that background
  human_full  leaves drawn from a human background, tested against full ChEBI
              (not a null: shows what a background mismatch alone produces)

Leaves are sampled (not inputs), because the test counts leaves; sampling
inputs would mix in the leaf-expansion effect. Both hierarchies are tested
(classification="full") and corrected with Benjamini-Hochberg once per
hierarchy, as in the web tool. Each run uses its own seed (base seed + run
index), so any run can be repeated.

Study-set sizes: either fixed (--sizes 14 54 560, --runs per size) or, with
--size-range MIN MAX, one size drawn uniformly per run (--runs in total).

Example:
  .venv/bin/python null_control/random_control.py --scenario full \
      --size-range 20 600 --runs 100 --out null_control/results
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import io
import json
import random
import sys
import time
from pathlib import Path

from chebin.calculations.fishers_calculations import (
    _load_data_files,
    run_enrichment_analysis,
)
from chebin.calculations.pre_fishers_calculations import get_structural_leaf_ids
from chebin.config import data_path
from chebin.preparing_data.wikidata.narrow_background_fishers import (
    run_narrow_background_enrichment_analysis,
)

ALPHA = 0.05
HUMAN_BACKGROUNDS = {
    "broad": "human_entities_leaves.json",
    "narrow": "recon3d_leaves.json",
}


def leaf_pool(scenario: str, human: str) -> list[str]:
    """Return the sorted leaves to sample from (structural leaves only)."""
    *_, removed_leaves_csv, _, _ = _load_data_files()
    structural = get_structural_leaf_ids(removed_leaves_csv)
    if scenario == "full":
        return sorted(structural)
    with open(data_path(HUMAN_BACKGROUNDS[human])) as f:
        human_leaves = set(json.load(f)["narrow_leaves"])
    return sorted(human_leaves & structural)


def run_once(scenario: str, human: str, study_set: list[str]) -> dict:
    """Run ChEBI-N on one study set; return all tested results."""
    with contextlib.redirect_stdout(io.StringIO()):
        if scenario == "human":
            results, *_ = run_narrow_background_enrichment_analysis(
                study_set,
                classification="full",
                narrow_background_leaves_json=str(data_path(HUMAN_BACKGROUNDS[human])),
            )
        else:
            results, _ = run_enrichment_analysis(study_set, classification="full")
    return results


def bh(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values, in the input order."""
    m = len(pvals)
    order = sorted(range(m), key=lambda k: pvals[k])
    adj = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        k = order[rank - 1]
        running = min(running, pvals[k] * m / rank)
        adj[k] = min(running, 1.0)
    return adj


def summarise(results: dict, min_hits: int = 2) -> dict:
    """Count tests and significant classes per hierarchy.

    Besides the tool's own correction, simulates a minimum-hits filter: classes
    with fewer than min_hits study-set leaves are not tested, and the remaining
    raw p-values are corrected again (Benjamini-Hochberg, per hierarchy). The
    tool itself is not changed.
    """
    row = {}
    tested = results["all_tested_results"].values()
    for h in ("structure", "role"):
        r = [v for v in tested if v["hierarchy"] == h]
        sig = sorted(
            (v for v in r if v["p_value_corrected"] <= ALPHA),
            key=lambda v: v["p_value_corrected"],
        )
        row[f"{h}_tests"] = len(r)
        row[f"{h}_sig"] = len(sig)
        row[f"{h}_min_q"] = min((v["p_value_corrected"] for v in r), default=1.0)
        row[f"{h}_sig_names"] = "; ".join(v["name"] for v in sig[:10])
        row[f"{h}_sig_single_hit"] = sum(
            1 for v in sig if v["n_ss_annotated"] < min_hits
        )
        kept = [v for v in r if v["n_ss_annotated"] >= min_hits]
        q = bh([v["p_value"] for v in kept])
        row[f"{h}_tests_min{min_hits}"] = len(kept)
        row[f"{h}_sig_min{min_hits}"] = sum(1 for x in q if x <= ALPHA)
    return row


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--scenario", choices=["full", "human", "human_full"], required=True)
    p.add_argument("--human", choices=sorted(HUMAN_BACKGROUNDS), default="broad")
    p.add_argument("--sizes", type=int, nargs="+", default=[14, 54, 560])
    p.add_argument(
        "--size-range",
        type=int,
        nargs=2,
        metavar=("MIN", "MAX"),
        help="draw one size per run, uniformly between MIN and MAX (overrides --sizes)",
    )
    p.add_argument("--runs", type=int, default=100)
    p.add_argument("--seed", type=int, default=20261204)
    p.add_argument("--out", type=Path, default=Path("null_control/results"))
    a = p.parse_args()

    pool = leaf_pool(a.scenario, a.human)
    tag = a.scenario if a.scenario == "full" else f"{a.scenario}_{a.human}"
    a.out.mkdir(parents=True, exist_ok=True)
    out_csv = a.out / f"random_control_{tag}.csv"
    print(f"{tag}: sampling from {len(pool)} leaves -> {out_csv}", file=sys.stderr)

    fields = ["scenario", "size", "run", "seed", "seconds"]
    fields += [
        f"{h}_{k}"
        for h in ("structure", "role")
        for k in (
            "tests",
            "sig",
            "min_q",
            "sig_names",
            "sig_single_hit",
            "tests_min2",
            "sig_min2",
        )
    ]
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        if a.size_range:
            lo, hi = a.size_range
            size_rng = random.Random(a.seed)
            plan = [(size_rng.randint(lo, hi), i) for i in range(a.runs)]
        else:
            plan = [(size, i) for size in a.sizes for i in range(a.runs)]
        for size, i in plan:
            seed = a.seed + 100000 * size + i
            study_set = random.Random(seed).sample(pool, size)
            t = time.time()
            row = summarise(run_once(a.scenario, a.human, study_set))
            row.update(
                scenario=tag,
                size=size,
                run=i,
                seed=seed,
                seconds=round(time.time() - t, 1),
            )
            w.writerow(row)
            f.flush()
            print(
                f"size {size} run {i}: sig structure {row['structure_sig']}, "
                f"role {row['role_sig']} ({row['seconds']} s)",
                file=sys.stderr,
            )


if __name__ == "__main__":
    main()
