"""Draw the Figure 4C source-data values on the published Figure 4C (overlays/figure_4C_overlay.png)
and compare the per-replica mean lines (figure_comparison.csv).

Figure 4 is a raster image. This script reads the publisher's full-size image from the PMC Open
Access bucket (44319_2026_931_Fig4_HTML.webp, saved as sources/Fig4_HTML.webp; it is not
redistributed). The axis calibration comes from the panel's own tick marks: the pixel positions
below were measured on that image (tick marks are dark 1-2 px runs next to each axis line).

Right half of the image: every trajectory of the sheet Fig4C_data drawn as a thin line in the
panel's coordinates. Red: cells that replay.py reproduces (compare.csv). Blue: the sheet's other
values. In the histogram panels, black dashes mark each trajectory's mean computed from the sheet.

figure_comparison.csv: the dashed mean lines of the histogram panels, read from the image (rows
with at least 6 dark pixels right of the histogram bars), each paired with the nearest sheet mean.
Run with --ticks to draw a short mark at every labelled tick (calibration check).
"""
import csv
import sys
from pathlib import Path

import matplotlib
import numpy as np
from PIL import Image

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent
FIG = HERE / "sources" / "Fig4_HTML.webp"
DATA = HERE / "Figure_4C_MinimumDistance.csv"
COMPARE = HERE / "compare.csv"
OUT = HERE / "overlays" / "figure_4C_overlay.png"
CROP = (780, 1340, 1600, 1883)          # panel C in image pixels (x0, y0, x1, y1)

# Tick calibration, image pixels. Time axis: tick "0" at x 902.0, tick "700" at x 1357.5
# (the same on all three rows of panels).
X_TICKS = ((902.0, 0.0), (1357.5, 700.0))
# Distance axes: (pixel row, value) of the lowest and highest labelled tick of each row of panels.
PANELS = {
    "WT":   dict(y=((1492.0, 0.0), (1356.0, 1.0)), ticks=[0, 0.2, 0.4, 0.6, 0.8, 1.0],
                 cols=["LC3WT_Rep1", "LC3WT_Rep2"]),
    "Mut1": dict(y=((1663.0, 0.0), (1542.5, 3.5)), ticks=[0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5],
                 cols=["LC3Loop6Mutant1_Rep1", "LC3Loop6Mutant1_Rep2"]),
    "Mut2": dict(y=((1830.0, 0.0), (1694.5, 1.0)), ticks=[0, 0.2, 0.4, 0.6, 0.8, 1.0],
                 cols=["LC3Loop6Mutant2_Rep1", "LC3Loop6Mutant2_Rep2"]),
}
# Histogram probability axis: tick "0" at x 1429.0, tick "1.0" at x 1563.0
H_TICKS = ((1429.0, 0.0), (1563.0, 1.0))
MEAN_LINE_X = (1568, 1600)              # columns right of the bars where only the dashed lines run


def lin(ticks):
    (p0, v0), (p1, v1) = ticks
    k = (p1 - p0) / (v1 - v0)
    return (lambda v: p0 + (np.asarray(v, float) - v0) * k), abs(k)


def load():
    rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
    data = {c: np.array([float(r[c]) for r in rows]) for c in rows[0] if c not in ("sheet_row", "time_ns")}
    t = np.array([float(r["time_ns"]) for r in rows])
    rep = {c: np.zeros(len(t), bool) for c in data}
    for r in csv.DictReader(open(COMPARE, encoding="utf-8")):
        rep[r["column"]][int(r["time_ns"])] = True
    return t, data, rep


def mean_lines(img):
    """Pixel rows of the dashed mean lines right of the histogram bars, per panel."""
    g = np.asarray(img.convert("L")).astype(float)
    dark = (g[:, MEAN_LINE_X[0]:MEAN_LINE_X[1]] < 200).sum(1) >= 6
    out = {}
    for name, p in PANELS.items():
        lo, hi = p["y"][1][0] - 2, p["y"][0][0] - 3      # inside the panel, above its x axis
        rows = [y for y in range(int(lo), int(hi)) if dark[y]]
        groups = []
        for y in rows:
            if groups and y - groups[-1][-1] <= 1:
                groups[-1].append(y)
            else:
                groups.append([y])
        out[name] = [float(np.mean(gp)) for gp in groups]
    return out


def main(ticks=False):
    img = Image.open(FIG).convert("RGB")
    t, data, rep = load()
    fx, _ = lin(X_TICKS)
    fh, _ = lin(H_TICKS)
    x0, y0, x1, y1 = CROP
    crop = np.asarray(img)[y0:y1, x0:x1]

    # mean lines in the histogram panels
    comp = []
    found = mean_lines(img)
    for name, p in PANELS.items():
        fy, k = lin(p["y"])
        for py in found[name]:
            val = (py - p["y"][0][0]) / (p["y"][1][0] - p["y"][0][0]) * (p["y"][1][1] - p["y"][0][1]) + p["y"][0][1]
            col = min(p["cols"], key=lambda c: abs(data[c].mean() - val))
            if abs(val - 0.5) < 2 / k and abs(val - data[col].mean()) > 2 / k:
                continue                                  # the dotted 0.5 nm reference line alone
            comp.append(dict(panel=f"Fig. 4C {name}", line_pixel_row=f"{py:.1f}", line_value_nm=f"{val:.3f}",
                             nearest_trajectory=col, sheet_mean_nm=f"{data[col].mean():.3f}",
                             difference_nm=f"{val - data[col].mean():+.3f}", read_accuracy_nm=f"{1 / k:.3f}",
                             note="coincides with the 0.5 nm reference line" if abs(val - 0.5) < 2 / k else ""))
    with open(HERE / "figure_comparison.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(comp[0]))
        w.writeheader()
        w.writerows(comp)

    n_rep = sum(int(rep[c].sum()) for c in data)
    n_all = sum(len(v) for v in data.values())
    fig, axes = plt.subplots(1, 2, figsize=(2 * (x1 - x0) / 100, (y1 - y0) / 100 + 0.9), dpi=150)
    for ax in axes:
        ax.imshow(crop, extent=(x0, x1, y1, y0), interpolation="lanczos")
        ax.set_xlim(x0, x1)
        ax.set_ylim(y1, y0)
        ax.axis("off")
    axes[0].set_title("Fig. 4C as published", fontsize=9)
    ax = axes[1]
    for name, p in PANELS.items():
        fy, _ = lin(p["y"])
        for c in p["cols"]:
            px, py = fx(t), fy(data[c])
            # blue: values not reproduced; red: reproduced cells (segments between two reproduced rows)
            ax.plot(px, py, color="#0050ff", lw=0.45, alpha=0.9, zorder=3)
            seg = np.where(rep[c][:-1] & rep[c][1:])[0]
            for i in seg:
                ax.plot(px[i:i + 2], py[i:i + 2], color="#ff0000", lw=0.45, zorder=4)
            m = fy(data[c].mean())
            ax.plot(fh([1.02, 1.25]), [m, m], color="black", lw=1.0, zorder=5)
        if ticks:
            for v in p["ticks"]:
                ax.plot([x0 + 92, x0 + 102], [fy(v)] * 2, color="lime", lw=1.2, zorder=6)
    if ticks:
        for v in range(0, 800, 100):
            ax.plot([fx(v)] * 2, [y1 - 55, y1 - 45], color="lime", lw=1.2, zorder=6)
        for v in (0, 0.5, 1.0):
            ax.plot([fh(v)] * 2, [y1 - 55, y1 - 45], color="lime", lw=1.2, zorder=6)
    ax.plot([], [], color="#ff0000", lw=1.2, label="sheet values reproduced by replay.py")
    ax.plot([], [], color="#0050ff", lw=1.2, label="other sheet values")
    ax.plot([], [], color="black", lw=1.2, label="trajectory mean from the sheet")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.0), ncol=3, fontsize=6.5, frameon=False)
    agree = sum(abs(float(r["difference_nm"])) <= 2 * float(r["read_accuracy_nm"]) for r in comp)
    ax.set_title(f"Fig. 4C with the source-data values drawn on top ({n_rep:,} of {n_all:,} values "
                 f"reproduced by NumPy);\n{agree} of {len(comp)} dashed mean lines at a sheet mean "
                 f"(within 2 px)", fontsize=8)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.9, bottom=0.06, wspace=0.02)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT if not ticks else HERE / "sources" / "tick_check.png")
    print(f"wrote {OUT.name if not ticks else 'sources/tick_check.png'}; "
          f"{len(comp)} mean lines read, {agree} within 2 px of a sheet mean")


if __name__ == "__main__":
    main(ticks="--ticks" in sys.argv)
