#!/usr/bin/env python3
"""Plot paired gained/lost two-dimensional distributions from a compact cache."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np
import pandas as pd


FIELD_LABELS = {
    "theta_r": r"Local exit angle $\theta_r$ [deg]",
    "theta_i": r"Surface-side $\theta_i$ [deg]",
    "theta_emit": r"Ray angle at scalar source [deg]",
    "theta_ice": r"R-path angle at ice $\theta_{\rm ice}$ [deg]",
    "psi": r"Shower off-axis angle $\psi$ [deg]",
    "payload_elevation": r"Payload elevation [deg]",
    "payload_zenith": r"Payload zenith at surface [deg]",
}
REQUIRED_COLUMNS = {
    "route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg", "change",
    "x_field", "y_field", "x_bin_left_deg", "x_bin_right_deg",
    "y_bin_left_deg", "y_bin_right_deg", "count",
}


def parse_tilt_pairs(value):
    if value is None:
        return None
    pairs = []
    for token in value.split(","):
        pieces = token.strip().split(":")
        if len(pieces) != 2:
            raise ValueError("--tilt-pairs must use FROM:TO pairs, e.g. 0:10")
        pairs.append(tuple(map(float, pieces)))
    return pairs


def matrix_from_rows(rows, normalization):
    """Return x/y edges and a matrix with shape (ny, nx) for pcolormesh."""
    x_edges = np.r_[np.sort(rows.x_bin_left_deg.unique()), rows.x_bin_right_deg.max()]
    y_edges = np.r_[np.sort(rows.y_bin_left_deg.unique()), rows.y_bin_right_deg.max()]
    matrix = np.zeros((len(y_edges) - 1, len(x_edges) - 1), dtype=float)
    x_index = {value: index for index, value in enumerate(x_edges[:-1])}
    y_index = {value: index for index, value in enumerate(y_edges[:-1])}
    for row in rows.itertuples(index=False):
        matrix[y_index[row.y_bin_left_deg], x_index[row.x_bin_left_deg]] = row.count
    if normalization == "density":
        total = matrix.sum()
        if total > 0:
            area = np.diff(y_edges)[:, None] * np.diff(x_edges)[None, :]
            matrix /= total * area
    return x_edges, y_edges, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="data/terrain_diagnostics/fixed_facet_slope_step1_transition_2d.csv")
    parser.add_argument("--output-dir", default="data/terrain_diagnostics/fixed_facet_transition_2d")
    parser.add_argument("--normalization", choices=("density", "counts"), default="density")
    parser.add_argument("--route", choices=("direct", "reflected"), action="append")
    parser.add_argument("--selection", choices=("valid", "triggered"), action="append")
    parser.add_argument("--tilt-pairs", help="optional comma-separated FROM:TO pairs to plot")
    args = parser.parse_args()

    cache = pd.read_csv(args.input)
    missing = REQUIRED_COLUMNS - set(cache.columns)
    if missing:
        raise ValueError(f"{args.input} lacks columns: {', '.join(sorted(missing))}")
    if cache.empty:
        print(f"{args.input} has no gained/lost 2D bins; no plots written.")
        return
    routes = args.route or [route for route in ("direct", "reflected") if route in set(cache.route)]
    selections = args.selection or [selection for selection in ("valid", "triggered")
                                    if selection in set(cache.selection)]
    requested_pairs = parse_tilt_pairs(args.tilt_pairs)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    panel_columns = ["route", "lpda_theta0_deg", "selection", "tilt_from_deg", "tilt_to_deg",
                     "x_field", "y_field"]
    for panel_values in cache[panel_columns].drop_duplicates().itertuples(index=False, name=None):
        route, theta0, selection, lo, hi, x_field, y_field = panel_values
        if route not in routes or selection not in selections:
            continue
        if requested_pairs and not any(np.isclose(lo, pair_lo) and np.isclose(hi, pair_hi)
                                       for pair_lo, pair_hi in requested_pairs):
            continue
        panel = cache[
            (cache.route == route)
            & np.isclose(cache.lpda_theta0_deg, theta0)
            & (cache.selection == selection)
            & np.isclose(cache.tilt_from_deg, lo)
            & np.isclose(cache.tilt_to_deg, hi)
            & (cache.x_field == x_field) & (cache.y_field == y_field)
        ]
        matrices = {}
        for change in ("lost", "gained"):
            rows = panel[panel.change == change]
            if not rows.empty:
                matrices[change] = matrix_from_rows(rows, args.normalization)
        if not matrices:
            continue
        vmax = max(matrix.max() for _, _, matrix in matrices.values())
        if vmax <= 0:
            continue
        figure, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), sharex=True, sharey=True,
                                    constrained_layout=True)
        for axis, change, cmap, title in zip(
            axes, ("lost", "gained"), ("Reds", "Greens"),
            (f"Lost by {hi:g}°", f"Gained at {hi:g}°"),
        ):
            if change in matrices:
                x_edges, y_edges, matrix = matrices[change]
                image = axis.pcolormesh(x_edges, y_edges, matrix, shading="auto", cmap=cmap,
                                        norm=Normalize(vmin=0, vmax=vmax))
                colorbar = figure.colorbar(image, ax=axis, pad=0.02)
                colorbar.set_label("Normalized density [deg$^{-2}$]" if args.normalization == "density"
                                   else "Event count per 2D bin")
            else:
                axis.text(0.5, 0.5, "No events", transform=axis.transAxes, ha="center", va="center")
            axis.set(title=title, xlabel=FIELD_LABELS.get(x_field, x_field),
                     ylabel=FIELD_LABELS.get(y_field, y_field))
            axis.grid(alpha=0.18)
        figure.suptitle(
            f"{route} · {selection} · facet tilt {lo:g}° → {hi:g}°\n"
            "Lost coordinates use the last passing state; gained coordinates use the first passing state.",
            fontsize=12,
        )
        theta_token = f"theta0_{theta0:+g}".replace("+", "p").replace("-", "m")
        output = output_dir / (
            f"fixed_facet_transition_2d_{route}_{selection}_{theta_token}_"
            f"{lo:g}_to_{hi:g}_{x_field}_vs_{y_field}_{args.normalization}.png"
        )
        figure.savefig(output, dpi=180)
        plt.close(figure)
        print(f"Wrote {output}")


if __name__ == "__main__":
    main()
