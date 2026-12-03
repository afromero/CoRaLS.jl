#!/usr/bin/env python3
"""Build compact paired gained/lost two-dimensional histogram caches.

The input is the detailed, event-major CSV written by
``record_fixed_facet_slope_step1.jl``.  It is read in chunks, and only binned
counts are retained.  Consequently this can be run on a multi-GB morphology
CSV without constructing a multi-GB in-memory table.

For a lost event, the coordinates are measured at its last passing (lower
tilt) endpoint.  For a gained event, they are measured at its first passing
(higher tilt) endpoint.  ``valid`` means a scalar signal solution exists;
``triggered`` additionally requires the LPDA trigger.
"""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


FIELDS = {
    "theta_r": ("raw_exit_angle_theta_r_deg", (0.0, 95.0), r"Local exit angle $\theta_r$ [deg]"),
    "theta_i": ("theta_i_deg", (0.0, 50.0), r"Surface-side $\theta_i$ [deg]"),
    "theta_emit": ("theta_emit_deg", (0.0, 50.0), r"Ray angle at scalar source [deg]"),
    "theta_ice": ("theta_ice_deg", (0.0, 60.0), r"R-path angle at ice $\theta_{\rm ice}$ [deg]"),
    "psi": ("psi_deg", (0.0, 180.0), r"Shower off-axis angle $\psi$ [deg]"),
    "payload_elevation": ("payload_elevation_signal_deg", (-90.0, 0.0), r"Payload elevation [deg]"),
    "payload_zenith": ("payload_zenith_at_surface_deg", (0.0, 95.0), r"Payload zenith at surface [deg]"),
}
OUTPUT_COLUMNS = [
    "route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg", "change",
    "x_field", "y_field", "x_bin_left_deg", "x_bin_right_deg",
    "y_bin_left_deg", "y_bin_right_deg", "count",
]


def parse_tilt_pairs(value):
    """Parse ``0:10,5:20``; an omitted value selects consecutive input tilts."""
    if value is None:
        return None
    pairs = []
    for token in value.split(","):
        pieces = token.strip().split(":")
        if len(pieces) != 2:
            raise ValueError("--tilt-pairs must use FROM:TO pairs, e.g. 0:10,5:20")
        lo, hi = map(float, pieces)
        if not lo < hi:
            raise ValueError(f"tilt pair must satisfy FROM < TO; got {token!r}")
        pairs.append((lo, hi))
    if not pairs:
        raise ValueError("--tilt-pairs cannot be empty")
    return list(dict.fromkeys(pairs))


def parse_field_pairs(value):
    """Parse ``theta_r:theta_i,theta_r:psi`` and validate field tokens."""
    pairs = []
    for token in value.split(","):
        pieces = token.strip().split(":")
        if len(pieces) != 2 or not all(pieces):
            raise ValueError("--field-pairs must use X:Y pairs, e.g. theta_r:theta_i")
        x_field, y_field = pieces
        missing = [field for field in (x_field, y_field) if field not in FIELDS]
        if missing:
            raise ValueError(f"unknown field token(s): {', '.join(missing)}; choose from {', '.join(FIELDS)}")
        pairs.append((x_field, y_field))
    if not pairs:
        raise ValueError("--field-pairs cannot be empty")
    return list(dict.fromkeys(pairs))


def bool_triggered(series):
    return series.astype(str).str.lower().eq("true")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/terrain_diagnostics/fixed_facet_slope_step1.csv")
    parser.add_argument("--output", default="data/terrain_diagnostics/fixed_facet_slope_step1_transition_2d.csv")
    parser.add_argument("--tilt-pairs", help="comma-separated FROM:TO pairs; default is consecutive tilts")
    parser.add_argument(
        "--field-pairs",
        default="theta_r:theta_i,theta_r:theta_emit,theta_r:psi,theta_i:psi",
        help="comma-separated X:Y field pairs; defaults to four angle comparisons",
    )
    parser.add_argument("--bins", type=int, default=40, help="uniform bins per axis (default: 40)")
    parser.add_argument("--chunksize", type=int, default=200_000)
    args = parser.parse_args()
    if args.bins <= 0 or args.chunksize <= 0:
        raise ValueError("--bins and --chunksize must be positive")

    requested_pairs = parse_tilt_pairs(args.tilt_pairs)
    field_pairs = parse_field_pairs(args.field_pairs)
    selected_raw_fields = sorted({FIELDS[token][0] for pair in field_pairs for token in pair})
    usecols = ["event_id", "route", "facet_tilt_deg", "lpda_theta0_deg", "status", "triggered"] + selected_raw_fields
    counts = defaultdict(lambda: np.zeros((args.bins, args.bins), dtype=np.int64))
    carry = pd.DataFrame()
    previous_last_event_id = None
    nrows = 0

    def process_events(frame):
        if frame.empty:
            return
        frame = frame.copy()
        frame["triggered_bool"] = bool_triggered(frame.triggered)
        tilts = sorted(frame.facet_tilt_deg.unique())
        tilt_pairs = requested_pairs or list(zip(tilts, tilts[1:]))
        join_columns = ["event_id", "route", "lpda_theta0_deg"]
        for lo, hi in tilt_pairs:
            if not any(np.isclose(tilts, lo)) or not any(np.isclose(tilts, hi)):
                raise ValueError(f"requested tilt pair {lo:g}:{hi:g} is absent from input tilts {tilts}")
            previous = frame[np.isclose(frame.facet_tilt_deg, lo)]
            current = frame[np.isclose(frame.facet_tilt_deg, hi)]
            paired = previous.merge(current, on=join_columns, suffixes=("_previous", "_next"),
                                    validate="one_to_one")
            for selection, prev_pass, curr_pass in (
                ("valid", paired.status_previous.eq("signal"), paired.status_next.eq("signal")),
                ("triggered", paired.status_previous.eq("signal") & paired.triggered_bool_previous,
                 paired.status_next.eq("signal") & paired.triggered_bool_next),
            ):
                for change, mask, endpoint in (
                    ("lost", prev_pass & ~curr_pass, "previous"),
                    ("gained", curr_pass & ~prev_pass, "next"),
                ):
                    changed = paired.loc[mask]
                    if changed.empty:
                        continue
                    for (route, theta0), group in changed.groupby(["route", "lpda_theta0_deg"], sort=False):
                        for x_token, y_token in field_pairs:
                            x_column, x_range, _ = FIELDS[x_token]
                            y_column, y_range, _ = FIELDS[y_token]
                            values = group[[f"{x_column}_{endpoint}", f"{y_column}_{endpoint}"]].apply(
                                pd.to_numeric, errors="coerce"
                            ).dropna()
                            if values.empty:
                                continue
                            x_values = values.iloc[:, 0].to_numpy()
                            y_values = values.iloc[:, 1].to_numpy()
                            in_range = (
                                (x_values >= x_range[0]) & (x_values <= x_range[1])
                                & (y_values >= y_range[0]) & (y_values <= y_range[1])
                            )
                            if not np.any(in_range):
                                continue
                            key = (str(route), float(theta0), selection, float(lo), float(hi), change,
                                   x_token, y_token)
                            counts[key] += np.histogram2d(
                                x_values[in_range], y_values[in_range], bins=args.bins,
                                range=(x_range, y_range),
                            )[0].astype(np.int64)

    for chunk in pd.read_csv(args.input, usecols=usecols, chunksize=args.chunksize):
        event_ids = chunk.event_id.to_numpy()
        if np.any(event_ids[1:] < event_ids[:-1]) or (
            previous_last_event_id is not None and event_ids[0] < previous_last_event_id
        ):
            raise ValueError("event_id must be nondecreasing and event-major")
        previous_last_event_id = event_ids[-1]
        nrows += len(chunk)
        if not carry.empty:
            chunk = pd.concat((carry, chunk), ignore_index=True)
        last_event_id = chunk.event_id.iloc[-1]
        process_events(chunk[chunk.event_id != last_event_id])
        carry = chunk[chunk.event_id == last_event_id].copy()
        print(f"Read {nrows:,} rows", end="\r", flush=True)
    process_events(carry)

    rows = []
    for key, matrix in sorted(counts.items()):
        route, theta0, selection, lo, hi, change, x_token, y_token = key
        x_edges = np.linspace(*FIELDS[x_token][1], args.bins + 1)
        y_edges = np.linspace(*FIELDS[y_token][1], args.bins + 1)
        for x_index in range(args.bins):
            for y_index in range(args.bins):
                rows.append({
                    "route": route, "lpda_theta0_deg": theta0, "selection": selection,
                    "tilt_from_deg": lo, "tilt_to_deg": hi, "change": change,
                    "x_field": x_token, "y_field": y_token,
                    "x_bin_left_deg": x_edges[x_index], "x_bin_right_deg": x_edges[x_index + 1],
                    "y_bin_left_deg": y_edges[y_index], "y_bin_right_deg": y_edges[y_index + 1],
                    "count": int(matrix[x_index, y_index]),
                })
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=OUTPUT_COLUMNS).to_csv(output, index=False)
    print(f"\nWrote {output} ({len(rows):,} binned cells)")


if __name__ == "__main__":
    main()
