"""Phase-diagram figure of the article, drawn from the P1 boundary data (no recomputation).

Input : experiments/P1_phase_diagram/runs/boundaries.csv  (Tier X, floating point)
Output: paper/fig_phase_diagram_en.pdf and paper/fig_phase_diagram_fr.pdf
Run   : <python with matplotlib> -I -B paper/fig_phase_diagram.py
x = log10(rho/rho*), y = log10(u), u = (A2/A1) (s2/s1)^{3/2}.
"""
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "experiments/P1_phase_diagram/runs/boundaries.csv"
RATIOS = (11, 16, 24, 40)
BLUE, ORANGE, AQUA, INK = "#257de0", "#f47230", "#00b894", "#191919"
XMAX = 0.06
TROPICAL = 0.25 * math.log10(32 / 27)  # half-width of the limit strip (P0-P)


def strips():
    """For each width ratio: {y: (x where BCC ends, x where FCC starts)}."""
    lo, hi = {}, {}
    with DATA.open() as fh:
        for r in csv.DictReader(fh):
            a, y = int(float(r["a"])), float(r["y"])
            ea, eb = float(r["edge_a_end_of_left"]), float(r["edge_b_start_of_right"])
            kind = (r["left"], r["right"])
            if kind == ("BCC", "BCT"):
                lo[a, y] = 0.5 * (ea + eb)
            elif kind == ("BCT", "FCC"):
                hi[a, y] = 0.5 * (ea + eb)
            elif kind == ("BCC", "FCC") and r["gap_class"] == "BCT":
                lo[a, y], hi[a, y] = ea, eb
    out = {}
    for a in RATIOS:
        ys = sorted(y for (b, y) in lo if b == a)
        assert len(ys) == 41 and all((a, y) in hi for y in ys), (a, len(ys))
        left = [lo[a, y] for y in ys]
        right = [hi[a, y] for y in ys]
        assert all(-XMAX < l < r < XMAX for l, r in zip(left, right)), a
        out[a] = (ys, left, right)
    return out


def draw(lang, data):
    dec = (lambda s: s.replace(".", ",")) if lang == "fr" else (lambda s: s)
    words = {
        "en": dict(x=r"density $\log_{10}(\rho/\rho^*)$", y=r"amplitude $\log_{10} u$",
                   limit="limit $s_2/s_1\\to\\infty$", width="width at $u=1$"),
        "fr": dict(x=r"densité $\log_{10}(\rho/\rho^*)$", y=r"amplitude $\log_{10} u$",
                   limit="limite $s_2/s_1\\to\\infty$", width="largeur en $u=1$"),
    }[lang]
    plt.rcParams.update({"font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(6.3, 5.4), sharex=True, sharey=True)
    for ax, a in zip(axes.flat, RATIOS):
        ys, left, right = data[a]
        ax.fill_betweenx(ys, -XMAX, left, color=BLUE, alpha=0.16, lw=0)
        ax.fill_betweenx(ys, right, XMAX, color=AQUA, alpha=0.20, lw=0)
        ax.fill_betweenx(ys, left, right, color=ORANGE, lw=0.7)  # lw keeps s2/s1 = 11 visible
        for s in (-TROPICAL, TROPICAL):
            ax.axvline(s, color=INK, lw=0.7, ls=(0, (3, 3)))
        ax.plot(0, 0, "o", ms=4.5, color=INK, mec="white", mew=1)
        ax.text(-0.052, 1.45, "BCC")
        ax.text(0.052, -1.6, "FCC", ha="right")
        mid = ys.index(0.0)
        ax.annotate("BCT", xy=(0.5 * (left[5] + right[5]), ys[5]), xytext=(0.030, -0.55), ha="left",
                    arrowprops=dict(arrowstyle="-", color=INK, lw=0.6))
        w = right[mid] - left[mid]
        ax.set_title(f"$s_2/s_1={a}$  ({words['width']}: {dec(f'{w:.4f}')})", fontsize=8)
        ax.set_xlim(-XMAX, XMAX)
        ax.set_ylim(-2, 2)
        ax.set_xticks([-0.04, 0, 0.04])
        ax.set_xticklabels([dec(t) for t in ("-0.04", "0", "0.04")])
    for ax in axes[1]:
        ax.set_xlabel(words["x"])
    for ax in axes[:, 0]:
        ax.set_ylabel(words["y"])
    axes[0, 0].text(TROPICAL + 0.002, 1.75, words["limit"], fontsize=7, va="top")
    fig.tight_layout()
    fig.savefig(HERE / f"fig_phase_diagram_{lang}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    d = strips()
    for a, (ys, l, r) in d.items():
        i = ys.index(0.0)
        print(a, "width at y=0: %.5f" % (r[i] - l[i]), "x range: %.4f %.4f" % (min(l), max(r)))
    for lang in ("en", "fr"):
        draw(lang, d)
