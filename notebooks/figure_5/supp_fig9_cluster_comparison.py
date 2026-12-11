"""Assemble Supplementary Figure 9 (cluster comparison, CROP-seq vs. phase images).

Builds the figure at final print size for Cell: 174 mm wide, Arial, 6 pt ticks,
7 pt labels, 10 pt bold panel letters. The three panels are placed at their
native size, so no text is rescaled and everything stays editable in Illustrator:

  A  confusion matrix panel  rna_image_confusion_matrix.ipynb
  B  corrected ARI null      rna_image_ari_max_stat_permutation.ipynb
  C  ARI resolution sweep    rna_image_ari_max_stat_permutation.ipynb

Run both notebooks first; this script only reads their SVGs from
`output/figure_5/` and writes
`output/figure_5/SuppFig9_revised_cluster_comparison.svg`.

Run with:
  uv run python notebooks/figure_5/supp_fig9_cluster_comparison.py
"""

import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
FIGURES_DIR = REPO_ROOT / "output" / "figure_5"

PANEL_A = FIGURES_DIR / "confusion_leiden_r30_vs_leiden_r29_img_confidence5_panel.svg"
PANEL_B = FIGURES_DIR / "ari_max_stat_null_histogram_confidence5.svg"
PANEL_C = FIGURES_DIR / "ari_resolution_sweep_panel.svg"
OUT = FIGURES_DIR / "SuppFig9_revised_cluster_comparison.svg"

# Geometry in points (1 SVG user unit = 1 pt in every input file).
FIGURE_W = 174 / 25.4 * 72  # Cell full width; panel A is exported at this width
ROW_GAP = 8  # space between panel A and the B/C row
LETTER_W = 14  # room left of panels B and C for their letters
PANEL_GAP = 14  # space between panel B and the letter "C"
LETTER_DROP = 9  # baseline of a panel letter below the top of its panel
LETTER_STYLE = "font-size: 10px; font-family: 'Arial'; font-weight: bold; fill: #000000"


def load_panel(path, prefix):
    """Return (inner SVG markup, width, height) with every id made unique."""
    text = path.read_text(encoding="utf-8")
    root = re.search(r"<svg\b[^>]*>", text)
    width, height = (float(v) for v in re.search(
        r'viewBox="0 0 ([\d.]+) ([\d.]+)"', root.group(0)).groups())
    inner = text[root.end(): text.rindex("</svg>")]
    inner = re.sub(r"<metadata>.*?</metadata>", "", inner, flags=re.S)
    # Matplotlib reuses ids such as "axes_1" in every file; prefix definitions
    # and references alike so the panels cannot pick up each other's clip paths.
    inner = re.sub(r'(\bid="|url\(#|href="#)', rf"\g<1>{prefix}_", inner)
    return inner, width, height


def group(panel_id, x, y, inner):
    return f'<g id="panel_{panel_id}" transform="translate({x:.2f} {y:.2f})">{inner}</g>\n'


def letter(char, x, y):
    return f'<text x="{x:.2f}" y="{y:.2f}" style="{LETTER_STYLE}">{char}</text>\n'


def main():
    a, a_w, a_h = load_panel(PANEL_A, "A")
    b, b_w, b_h = load_panel(PANEL_B, "B")
    c, c_w, c_h = load_panel(PANEL_C, "C")
    assert abs(a_w - FIGURE_W) < 0.5, f"panel A is {a_w:.1f} pt wide, expected {FIGURE_W:.1f}"

    # B and C share fonts and x-label padding, so aligning their bottom edges
    # puts the two x axes on one line.
    row_top = a_h + ROW_GAP
    figure_h = row_top + max(b_h, c_h)
    c_letter_x = LETTER_W + b_w + PANEL_GAP
    c_x = c_letter_x + LETTER_W
    assert c_x + c_w <= FIGURE_W, "panels B and C do not fit the figure width"

    svg = (
        '<?xml version="1.0" encoding="utf-8" standalone="no"?>\n'
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{FIGURE_W:.3f}pt" height="{figure_h:.3f}pt" '
        f'viewBox="0 0 {FIGURE_W:.3f} {figure_h:.3f}" version="1.1">\n'
        f'<rect width="{FIGURE_W:.3f}" height="{figure_h:.3f}" fill="#ffffff"/>\n'
        + group("A", 0, 0, a)
        + group("B", LETTER_W, figure_h - b_h, b)
        + group("C", c_x, figure_h - c_h, c)
        + letter("A", 0, LETTER_DROP)
        + letter("B", 0, row_top + LETTER_DROP)
        + letter("C", c_letter_x, row_top + LETTER_DROP)
        + "</svg>\n"
    )
    OUT.write_text(svg, encoding="utf-8")
    print(f"wrote {OUT} ({FIGURE_W / 72 * 25.4:.0f} x {figure_h / 72 * 25.4:.0f} mm)")


if __name__ == "__main__":
    main()
