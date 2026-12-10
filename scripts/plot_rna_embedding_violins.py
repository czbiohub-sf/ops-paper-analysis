"""Recompute the RNA embedding mAP scores and draw the two supplementary figures."""

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from scipy.stats import gaussian_kde

from score_rna_embeddings import FIGURE_STEMS, VARIANTS, displayed_variants, score_embeddings


ROOT = Path(__file__).resolve().parents[1]
SI_OUTPUT = ROOT / "output/SI/RNA_embeddings_comparison"


def project_path(setting, default):
    """Accept absolute paths and resolve relative notebook paths from the repo root."""
    return ROOT / Path(os.environ.get(setting) or default).expanduser()


RAW_COUNTS = os.environ.get("RNA_EMBEDDING_COUNTS")
RUN_DIR = project_path("RNA_EMBEDDING_RUN_DIR", SI_OUTPUT / "from_raw_counts")
DATA_DIR = RUN_DIR if RAW_COUNTS else project_path("RNA_EMBEDDING_DATA_DIR", "data/figures/SI/RNA_embeddings_comparison")
OUTPUT_DIR = project_path("RNA_EMBEDDING_OUTPUT_DIR", RUN_DIR / "figures" if RAW_COUNTS else SI_OUTPUT)
TITLES = {"raw": "No z-scoring", "zscore_ntc": "Z-scored to the control guides"}
METRICS = {"geneKO": "gene KO mAP", "complex": "protein complex mAP"}
COLORS = {
    "sVAE+": "#7ea5d3", "Cell-avg PCA": "#f8a167", "Pseudobulk PCA": "#fcd3b9",
    "ContrastiveVI": "#75c485", "ContrastiveVI+": "#bfe4c7", "cNMF": "#848384",
    "Pseudobulk": "#f7dc35",
}
PAPER_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "Nimbus Sans", "Liberation Sans", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.5,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "text.color": "black", "axes.labelcolor": "black", "axes.edgecolor": "black",
    "xtick.color": "black", "ytick.color": "black",
    "figure.facecolor": "white", "savefig.facecolor": "white", "savefig.bbox": None,
    "pdf.fonttype": 42,
}


def draw_violins(scores, displayed, normalization):
    """Draw both metrics with equal violin widths and a black bar at each median."""
    selected = displayed.set_index(["metric", "embedding"])["variant"]
    distributions = scores.groupby(["metric", "variant"])["mean_average_precision"]
    n_methods = len(VARIANTS)
    gap = 1.5
    x_min, x_max = -0.75, 2 * n_methods + gap - 0.25
    # Dimensions in inches preserve the manuscript's panel and legend geometry.
    ax_width, ax_height = (x_max - x_min) * 0.215, 1.15
    legend_width = 0.062 * max(map(len, VARIANTS)) + 0.42
    width, height = 0.36 + ax_width + 0.14 + legend_width, 0.27 + ax_height + 0.30
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0.36 / width, 0.30 / height, ax_width / width, ax_height / height])
    centers = []
    for panel, metric in enumerate(METRICS):
        start = panel * (n_methods + gap)
        centers.append(start + (n_methods - 1) / 2)
        for index, embedding in enumerate(VARIANTS):
            x = start + index
            variant = selected.loc[(metric, embedding)]
            values = distributions.get_group((metric, variant)).to_numpy()
            if values.min() < values.max():
                grid = np.linspace(values.min(), values.max(), 256)
                density = gaussian_kde(values)(grid)
                half_width = 0.44 * density / density.max()
                ax.fill_betweenx(grid, x - half_width, x + half_width, facecolor=COLORS[embedding],
                                 edgecolor="none", linewidth=0, zorder=2)
            ax.plot([x - 0.31, x + 0.31], [np.median(values)] * 2, color="black",
                    linewidth=1.3, solid_capstyle="butt", zorder=3)

    ax.set(xlim=(x_min, x_max), ylim=(0, 1))
    ax.set_yticks(np.arange(0, 1.01, 0.2), labels=["0", "0.2", "0.4", "0.6", "0.8", "1.0"])
    ax.set_xticks(centers, labels=list(METRICS.values()))
    ax.tick_params(axis="x", length=0, pad=5)
    ax.set_title(TITLES[normalization], loc="left", pad=6)
    handles = [Patch(facecolor=COLORS[name], edgecolor="black", linewidth=0.4) for name in VARIANTS]
    ax.legend(handles, list(VARIANTS), loc="center left", bbox_to_anchor=(1.0, 0.5),
              bbox_transform=ax.transAxes, frameon=False, handlelength=0.95, handleheight=0.95,
              handletextpad=0.5, labelspacing=0.3, borderaxespad=0.9, borderpad=0)
    return fig


def write_figure_outputs(scores, displayed, normalization, output_dir):
    """Write the vector PDF, all candidate scores and the selected variant for each violin."""
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = FIGURE_STEMS[normalization]
    with plt.rc_context(PAPER_STYLE):
        fig = draw_violins(scores, displayed, normalization)
        fig.savefig(output_dir / f"{stem}_violins.pdf", metadata={"CreationDate": None})
    scores.to_csv(output_dir / f"{stem}_scores.csv", index=False)
    displayed.to_csv(output_dir / f"{stem}_displayed_variants.csv", index=False)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--normalization", choices=FIGURE_STEMS, help="Default: run both figures.")
    args = parser.parse_args()
    for normalization in ([args.normalization] if args.normalization else FIGURE_STEMS):
        scores = score_embeddings(args.data_dir, normalization)
        displayed = displayed_variants(scores)
        figure = write_figure_outputs(scores, displayed, normalization, args.output_dir)
        plt.close(figure)
        print(args.output_dir / f"{FIGURE_STEMS[normalization]}_violins.pdf")
