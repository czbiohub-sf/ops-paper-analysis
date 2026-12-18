"""Recompute the RNA embedding mAP scores and draw the two supplementary figures."""

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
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
METRICS = {"geneKO": "gene KO mAP", "complex": "protein complex mAP"}
COLORS = {
    "sVAE+": "#7ea5d3", "Pseudobulk PCA": "#fcd3b9",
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
    """One panel per metric, embeddings in ascending median order, black bar at each median."""
    selected = displayed.set_index(["metric", "embedding"])["variant"]
    distributions = scores.groupby(["metric", "variant"])["mean_average_precision"]
    fig, axes = plt.subplots(1, len(METRICS), figsize=(3.6, 2.6))
    for ax, (metric, title) in zip(axes, METRICS.items()):
        values = {name: distributions.get_group((metric, selected.loc[(metric, name)])).to_numpy()
                  for name in VARIANTS}
        order = sorted(values, key=lambda name: np.median(values[name]))
        for x, name in enumerate(order):
            v = values[name]
            if v.min() < v.max():
                grid = np.linspace(v.min(), v.max(), 256)
                density = gaussian_kde(v)(grid)
                half_width = 0.44 * density / density.max()
                ax.fill_betweenx(grid, x - half_width, x + half_width, facecolor=COLORS[name],
                                 edgecolor="none", linewidth=0, zorder=2)
            ax.plot([x - 0.31, x + 0.31], [np.median(v)] * 2, color="black",
                    linewidth=1.3, solid_capstyle="butt", zorder=3)
        ax.set(xlim=(-0.6, len(order) - 0.4), ylim=(0, 1), ylabel="mAP", title=title)
        ax.set_yticks(np.arange(0, 1.01, 0.2), labels=[f"{t:.1f}" for t in np.arange(0, 1.01, 0.2)])
        ax.set_xticks(range(len(order)), labels=order, rotation=45, ha="right", rotation_mode="anchor")
    fig.tight_layout()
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
