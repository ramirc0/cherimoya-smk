"""Scatter a performance metric against a per-model covariate (depth / peaks).

Answers "does prediction quality track data depth?" -- e.g. count_pearson vs
n_fragments or vs n_peaks. Annotates the Spearman correlation and a binned
median trend so the relationship is legible under many overplotted points.
"""

import argparse

from performance_metrics import METRICS

COVARIATE_LABELS = {
    "n_peaks": "peaks in the sample",
    "n_fragments": "fragments in the sample",
}


def build_parser():
    """Build the plot_perf_vs_covariate.py command-line parser.

    Returns
    -------
    argparse.ArgumentParser
        Parser for the plot_perf_vs_covariate.py flags.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--metrics", required=True, help="metrics.tsv.")
    parser.add_argument("-o", "--output", required=True, help="Destination SVG.")
    parser.add_argument(
        "-x",
        "--covariate",
        default="n_fragments",
        help="Column for the x-axis (default n_fragments).",
    )
    parser.add_argument(
        "-y",
        "--metric",
        default="count_pearson",
        help="Performance column for the y-axis (default count_pearson).",
    )
    return parser


def main():
    """Plot a performance metric against a per-model covariate."""
    args = build_parser().parse_args()

    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import poikilos as pk

    pk.use("chalk")
    chalk = pk.PALETTES["chalk"].colors

    df = pd.read_csv(args.metrics, sep="\t").dropna(
        subset=[args.covariate, args.metric]
    )
    x, y = df[args.covariate].to_numpy(float), df[args.metric].to_numpy(float)

    # Spearman = Pearson on ranks (avoids a scipy dependency).
    rho = np.corrcoef(np.argsort(np.argsort(x)), np.argsort(np.argsort(y)))[0, 1]

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(x, y, s=1.5**2, c=chalk["light_gray"], linewidths=0.15)

    # Binned median trend on a log-x grid (depth/peaks span orders of magnitude).
    lx = np.log10(x)
    edges = np.linspace(lx.min(), lx.max(), 13)
    idx = np.clip(np.digitize(lx, edges) - 1, 0, len(edges) - 2)
    centers, meds = [], []
    for b in range(len(edges) - 1):
        m = idx == b
        if m.sum() >= 5:
            centers.append(10 ** ((edges[b] + edges[b + 1]) / 2))
            meds.append(np.median(y[m]))
    ax.plot(centers, meds, color=chalk["red"], marker="o", label="binned median")

    group, name, unit = METRICS[args.metric]
    covariate = COVARIATE_LABELS.get(args.covariate, args.covariate)
    ax.set_xscale("log")
    ax.set_xlabel(covariate)
    ax.set_ylabel(f"{group}\n{unit}")
    ax.set_title(f"{group}, {name} vs {covariate}\nSpearman ρ = {rho:.2f}")
    ax.legend()
    pk.despine(ax, offset=7.5)
    pk.save_figure(fig, args.output)


if __name__ == "__main__":
    main()
