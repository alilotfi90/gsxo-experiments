"""Create both vector figures from comparison.csv and primary.csv."""
import os
import numpy as np
import matplotlib as mpl

mpl.use("pgf")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator, FixedLocator, LogFormatterMathtext
from studies import RESULTS, METHODS, read_csv, parameters

os.environ.setdefault("SOURCE_DATE_EPOCH", "1797897600")
mpl.rcParams.update({
    "pgf.texsystem": "pdflatex", "pgf.rcfonts": False,
    "pgf.preamble": r"\usepackage[T1]{fontenc}\usepackage{lmodern}\usepackage{amsmath}",
    "font.family": "serif", "font.size": 9, "axes.titlesize": 10,
    "axes.labelsize": 9.5, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "axes.linewidth": .56, "axes.edgecolor": "#52616B", "text.color": "#182634",
    "axes.labelcolor": "#182634", "xtick.color": "#253343", "ytick.color": "#253343",
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.size": 2.3, "ytick.major.size": 2.3, "xtick.major.width": .55,
    "ytick.major.width": .55, "legend.frameon": False, "legend.fontsize": 9.5,
    "grid.linewidth": .37, "grid.color": "#D6DFE4", "axes.axisbelow": True,
    "lines.solid_capstyle": "round", "lines.dash_capstyle": "round",
})
STYLES = {
    "GSXO": ("#005E99", "o", "-", 1.15),
    "MGS": ("#BD4800", "D", (0, (4, 2)), 1.02),
    "CGS": ("#00765B", "^", (0, (1.1, 1.9)), 1.06),
}
ORDER = ("CGS", "MGS", "GSXO")
LABEL = r"$\|I-Q^TQ\|_2$"
REP = r"$\|A-QR\|_2/\|A\|_2$"


def style(method, size):
    color, marker, ls, lw = STYLES[method]
    return dict(color=color, marker=marker, linestyle=ls, linewidth=lw,
                markersize=size, markerfacecolor="white", markeredgewidth=.8)


def legend(fig, methods):
    handles = [Line2D([], [], label=k, **style(k, 4)) for k in methods]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.535, 1.005),
               ncol=len(handles), handlelength=2.5, columnspacing=2.5, handletextpad=.6)


def logaxis(a, ticks):
    a.set_major_locator(FixedLocator(10.**np.array(ticks)))
    a.set_major_formatter(LogFormatterMathtext())
    a.set_minor_locator(NullLocator())


def vec(sample, name):
    result = np.array([float(r[name]) for r in sample])
    assert np.isfinite(result).all() and (result > 0).all()
    return result


def comparison(rows, filename):
    fig, ax = plt.subplots(2, 2, figsize=(6.5, 4.78), sharex=True)
    fig.subplots_adjust(left=.105, right=.985, top=.867, bottom=.102,
                        wspace=.262, hspace=.306)
    legend(fig, METHODS)
    for j, (fam, lab, m) in enumerate((("geometric", "Random", 96),
                                       ("lauchli", r'L\"auchli', 25))):
        eta, beta, star = parameters(m, 24)
        for i, (k, title) in enumerate((("orth", "Orthogonality"), ("rep", "Relative residual"))):
            panel = ax[i, j]
            panel.set_title(f"({chr(97+i*2+j)}) {title}, {lab.lower() if not j else lab}",
                            loc="left", pad=5)
            panel.set_xscale("log")
            panel.set_yscale("log")
            panel.set_xlim(6, 1.7e14)
            logaxis(panel.xaxis, (1, 4, 7, 10, 13))
            if i == 0:
                panel.set_ylim(1.1e-16, 40)
                logaxis(panel.yaxis, (-15, -12, -9, -6, -3, 0))
            elif j == 0:
                panel.set_ylim(1.e-17, 3.e-12)
                logaxis(panel.yaxis, (-17, -16, -15, -14, -13, -12))
            else:
                panel.set_ylim(1.e-30, 4.e-12)
                logaxis(panel.yaxis, (-30, -27, -24, -21, -18, -15, -12))
            if i:
                panel.set_xlabel(r"$\kappa(A)$", labelpad=2)
            if not j:
                panel.set_ylabel(LABEL if not i else REP)
            panel.axvspan(star, panel.get_xlim()[1], color="#EFF1F5", lw=0, zorder=-5)
            panel.axvline(star, color="#758190", ls=(0, (2, 2)), lw=.68, zorder=1)
            panel.grid()
            bx = np.array([10., star])
            by = np.sqrt(24)*(2.5*eta*bx if not i else beta*np.ones(2))
            panel.plot(bx, by, lw=.95, color="#222E3D")
            if not i:
                panel.text(15, 3e-5, "GSXO bound", color="#222E3D", fontsize=8.2)
                panel.annotate("", xy=(8.e2, np.sqrt(24)*2.5*eta*8.e2),
                               xytext=(8.e2, 2.3e-5),
                               arrowprops=dict(arrowstyle="-", color="#222E3D",
                                               lw=.55, shrinkA=0, shrinkB=0))
            else:
                panel.annotate("GSXO bound", xy=(20, by[0]), xytext=(0, 2),
                               textcoords="offset points", fontsize=8.2, va="bottom")
            for t, method in enumerate(ORDER):
                group = [r for r in rows if r["family"] == fam and r["method"] == method]
                assert [int(r["index"]) for r in group] == list(range(27))
                x, y = vec(group, "kappa"), vec(group, k)
                if not j:
                    panel.fill_between(x, vec(group, k+"_lo"), vec(group, k+"_hi"),
                                       color=STYLES[method][0], lw=0, alpha=.10, zorder=1)
                panel.plot(x, y, markevery=(t, 3), **style(method, 3.45), zorder=3+t)
    fig.savefig(filename, format="pdf", backend="pgf")
    plt.close(fig)


def bidiagonal(rows, filename):
    fig, ax = plt.subplots(1, 2, figsize=(6.5, 2.53), sharey=True)
    fig.subplots_adjust(left=.104, right=.985, bottom=.19, top=.762, wspace=.115)
    legend(fig, METHODS[:2])
    for j, order in enumerate(("forward", "reverse")):
        p = ax[j]
        p.set_title(("(a) Original order", "(b) Reverse order")[j], loc="left", pad=5)
        p.set_yscale("log")
        logaxis(p.yaxis, (-15, -13, -11, -9, -7))
        p.set_ylim(2.e-16, 6.e-6)
        p.set_xlim(2.5, 33.5)
        p.set_xticks(np.arange(4, 33, 4))
        p.set_xlabel(r"Number of columns $n$", labelpad=2)
        if j == 0:
            p.set_ylabel(LABEL)
        p.grid()
        group = [r for r in rows if r["order"] == order]
        assert [int(r["n"]) for r in group] == list(range(4, 33, 4))
        x = vec(group, "n")
        for method in ("MGS", "GSXO"):
            y = method[0]+"_orth_p"
            p.fill_between(x, vec(group, y+"10"), vec(group, y+"90"),
                           color=STYLES[method][0], alpha=.18, lw=0)
            p.plot(x, vec(group, y+"50"), **style(method, 5.2 if method == "MGS" else 3.3))
    fig.savefig(filename, format="pdf", backend="pgf")
    plt.close(fig)


def run(data=RESULTS, figures=RESULTS.parent/"figures"):
    figures.mkdir(exist_ok=True, parents=True)
    comparison(read_csv(data/"comparison.csv"), figures/"comparison.pdf")
    bidiagonal(read_csv(data/"primary.csv"), figures/"bidiagonal.pdf")


if __name__ == "__main__":
    run()
