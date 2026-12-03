#!/usr/bin/env python3
"""Combine compact fixed-facet morphology summaries from array-job shards.

Raw event CSVs remain separate because they can be many GB each and event IDs
restart in every independent seeded shard. Histogram and paired-count tables
are sufficient statistics for the aggregate distribution figures, so this
script validates successful shards and sums only those compact products.
"""

import argparse
from pathlib import Path

import pandas as pd


SUMMARY_SPECS = {
    "histograms.csv": ["count"],
    "histograms_pairing_counts.csv": [
        "baseline_count", "retained_count", "lost_count", "gained_count", "total_count",
    ],
    "transitions_histograms.csv": ["count"],
    "transitions_counts.csv": ["count"],
    "transitions_failure_statuses.csv": ["count"],
}
EMPTY_COLUMNS = {
    "histograms.csv": [
        "route", "facet_tilt_deg", "lpda_theta0_deg", "selection", "field",
        "bin_left_deg", "bin_right_deg", "count",
    ],
    "histograms_pairing_counts.csv": [
        "route", "lpda_theta0_deg", "selection", "facet_tilt_deg",
        "baseline_count", "retained_count", "lost_count", "gained_count", "total_count",
    ],
    "transitions_histograms.csv": [
        "route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg",
        "change", "field", "bin_left_deg", "bin_right_deg", "count",
    ],
    "transitions_counts.csv": [
        "route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg",
        "change", "count",
    ],
    "transitions_failure_statuses.csv": [
        "route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg",
        "change", "opposite_endpoint_status", "count",
    ],
}
EXAMPLES_FILE = "transitions_examples.csv"
EXAMPLE_GROUPS = [
    "route", "lpda_theta0_deg", "selection", "change", "tilt_from_deg", "tilt_to_deg",
]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", required=True,
                        help="array-run directory containing shards/task_###")
    parser.add_argument("--output-dir", required=True,
                        help="directory for combined compact summaries")
    parser.add_argument("--expected-tasks", type=int, required=True,
                        help="number of task_000 through task_NNN shards required")
    parser.add_argument("--examples-per-category", type=int, default=24)
    return parser.parse_args()


def shard_directories(root, expected_tasks):
    if expected_tasks <= 0:
        raise ValueError("--expected-tasks must be positive")
    shards = []
    for task_id in range(expected_tasks):
        shard = root / "shards" / f"task_{task_id:03d}"
        marker = shard / "task_complete.txt"
        if not marker.is_file():
            raise FileNotFoundError(
                f"task {task_id} is incomplete: missing {marker}. "
                "Do not reduce a partially completed array."
            )
        shards.append(shard)
    return shards


def combine_table(shards, filename, count_columns, output_dir):
    tables = []
    expected_columns = None
    for shard in shards:
        path = shard / filename
        if not path.is_file():
            raise FileNotFoundError(f"missing {path}")
        try:
            table = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            # A low-statistics shard can have no gained/lost transitions. The
            # transition summarizer then writes an empty file without headers.
            table = pd.DataFrame(columns=EMPTY_COLUMNS[filename])
        if expected_columns is None:
            expected_columns = list(table.columns)
        elif list(table.columns) != expected_columns:
            raise ValueError(f"column mismatch in {path}")
        missing = set(count_columns) - set(table.columns)
        if missing:
            raise ValueError(f"{path} lacks count columns: {sorted(missing)}")
        tables.append(table)
    combined = pd.concat(tables, ignore_index=True)
    group_columns = [column for column in combined.columns if column not in count_columns]
    combined = combined.groupby(group_columns, as_index=False, dropna=False)[count_columns].sum()
    output = output_dir / filename
    combined.to_csv(output, index=False)
    print(f"Wrote {output} ({len(combined):,} aggregate rows)")


def combine_examples(shards, output_dir, examples_per_category):
    tables = []
    for task_id, shard in enumerate(shards):
        path = shard / EXAMPLES_FILE
        if not path.is_file():
            raise FileNotFoundError(f"missing {path}")
        try:
            table = pd.read_csv(path)
        except pd.errors.EmptyDataError:
            # Examples are not consumed by the plotters; retain a valid empty
            # aggregate if an exceptionally small scan has none.
            continue
        table.insert(0, "source_task", task_id)
        tables.append(table)
    if not tables:
        output = output_dir / EXAMPLES_FILE
        pd.DataFrame(columns=["source_task", *EXAMPLE_GROUPS, "event_id"]).to_csv(output, index=False)
        print(f"Wrote {output} (0 representative rows)")
        return
    examples = pd.concat(tables, ignore_index=True)
    missing = set(EXAMPLE_GROUPS) - set(examples.columns)
    if missing:
        raise ValueError(f"example summaries lack grouping columns: {sorted(missing)}")
    examples = examples.sort_values([*EXAMPLE_GROUPS, "source_task", "event_id"])
    examples = examples.groupby(EXAMPLE_GROUPS, as_index=False, group_keys=False).head(examples_per_category)
    output = output_dir / EXAMPLES_FILE
    examples.to_csv(output, index=False)
    print(f"Wrote {output} ({len(examples):,} representative rows)")


def main():
    args = parse_args()
    if args.examples_per_category <= 0:
        raise ValueError("--examples-per-category must be positive")
    root = Path(args.input_root).resolve()
    output_dir = Path(args.output_dir).resolve()
    shards = shard_directories(root, args.expected_tasks)
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, count_columns in SUMMARY_SPECS.items():
        combine_table(shards, filename, count_columns, output_dir)
    combine_examples(shards, output_dir, args.examples_per_category)


if __name__ == "__main__":
    main()
