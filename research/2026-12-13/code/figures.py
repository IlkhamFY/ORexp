"""Paper-width vector plots and 300 dpi PNGs from measured results only."""

from io import BytesIO
from pathlib import Path
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image
from inputs import OUT, CACHE
from stats_or import Bootstrap, ci

DIR = Path("figures")
DIR.mkdir(exist_ok=True)
INK = "#14252A"
PETROL = "#007C78"
GRAY = "#657275"
mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Inter", "Liberation Sans", "DejaVu Sans"],
        "font.size": 7.3,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.6,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.labelcolor": INK,
        "text.color": INK,
        "pdf.fonttype": 42,
        "ytick.major.size": 2,
        "xtick.major.size": 2,
        "legend.frameon": False,
        "legend.fontsize": 6.7,
        "legend.handlelength": 1.2,
        "legend.columnspacing": 1.2,
        "axes.labelsize": 7.5,
        "savefig.dpi": 300,
    }
)


def save(fig, stem):
    for ext in ("pdf", "png"):
        fig.savefig(DIR / f"{stem}.{ext}", dpi=300, facecolor="white")
    plt.close(fig)


def titles(fig, text):
    for x, letter, name in zip([0.012, 0.515], "ab", text):
        fig.text(x, 0.965, letter, weight="bold", fontsize=10, va="top")
        fig.text(x + 0.034, 0.958, name, weight="semibold", fontsize=8.3, va="top")


def horizontal(ax, rows, field, y, color, marker="o", fill=True, label=None):
    p = rows[field].to_numpy()
    ax.errorbar(
        p,
        y,
        xerr=[p - rows[field + "_lo"], rows[field + "_hi"] - p],
        fmt=marker,
        ms=3.9,
        lw=1,
        capsize=1.8,
        markerfacecolor=color if fill else "white",
        color=color,
        label=label,
        zorder=3,
    )


def comparison(ax, labels, limits, ticks, xlabel):
    ax.axvline(0.5, color=GRAY, ls=":", lw=0.7)
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_ylim(-0.55, len(labels) - 0.45)
    ax.set_xlim(*limits)
    ax.set_xticks(ticks)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.spines.left.set_visible(False)


def support():
    fig = plt.figure(figsize=(7, 2.8))
    titles(fig, ["Matched neighbors", "Unseen articles"])
    a, b = (
        fig.add_axes([0.137, 0.174, 0.328, 0.58]),
        fig.add_axes([0.59, 0.174, 0.386, 0.58]),
    )
    q = pd.read_csv(OUT / "matched.csv")
    q = q[(q.design == "caliper") & (q.bin != "pooled")].sort_values("bin")
    y = np.arange(len(q))
    comparison(
        a,
        ["<0.40", "0.40–0.50", "0.50–0.60", "0.60–0.70", "≥0.70"],
        (0.36, 1.0),
        np.arange(0.4, 1.01, 0.1),
        "Sign AUROC",
    )
    a.hlines(y, q.other, q.same, color="#AEC0BE", linewidth=1.3)
    horizontal(a, q, "other", y, INK, fill=False, label="Other article")
    horizontal(a, q, "same", y, PETROL, label="Same article")
    a.legend(loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=2)
    a.set_ylabel("Matched Tanimoto", labelpad=4)
    v = pd.read_csv(OUT / "support.csv")
    v = v[v.stratum.str.match(r"^\d")]
    d = pd.read_parquet(CACHE / "cohort.parquet")
    p = pd.read_parquet(CACHE / "alignment.parquet").oriented
    rows = []
    for label in v.stratum.unique():
        lo, hi = map(float, label.split("-"))
        sub = d[(d.sim >= lo) & (d.sim < hi)]
        boot = Bootstrap(sub.article)
        rows.append(
            dict(
                stratum=label,
                model="oriented",
                n=len(sub),
                median_sim=sub.sim.median(),
                **ci(boot.auc(sub.sign, p.loc[sub.index])),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "curve.csv", index=False)
    v = pd.concat([v, pd.DataFrame(rows)])
    b.axhline(0.5, color=GRAY, ls=":", lw=0.7)
    for name, col, c, marker, style in [
        ("Achiral", "achiral", GRAY, "s", ":"),
        ("Mirror", "mirror", INK, "o", "--"),
        ("Oriented", "oriented", PETROL, "o", "-"),
    ]:
        z = v[v.model == col].sort_values("median_sim")
        b.fill_between(
            z.median_sim, z.auc_lo, z.auc_hi, color=c, alpha=0.11, linewidth=0
        )
        b.plot(
            z.median_sim,
            z.auc,
            color=c,
            marker=marker,
            ms=3.1,
            mfc=c if col == "oriented" else "white",
            linestyle=style,
            lw=1.05,
            label=name,
        )
    b.set(
        ylim=(0.37, 0.93),
        xlim=(0.24, 0.81),
        xlabel="Maximum training Tanimoto",
        ylabel="Sign AUROC",
    )
    b.legend(loc="lower center", bbox_to_anchor=(0.49, 1.01), ncol=3)
    save(fig, "transfer")


def ranking():
    fig = plt.figure(figsize=(7, 2.85))
    titles(fig, ["Sign transfer", "Shared anchor panels"])
    a, b = (
        fig.add_axes([0.121, 0.168, 0.343, 0.589]),
        fig.add_axes([0.65, 0.168, 0.321, 0.589]),
    )
    z = pd.read_csv(OUT / "validation.csv")
    z = z[
        (z.model == "oriented") & (z.endpoint == "all") & ~z.split.str.contains(":")
    ].iloc[::-1]
    a.axvline(0, ls=":", color=GRAY, lw=0.7)
    a.set(
        yticks=np.arange(6),
        yticklabels=[
            "Time",
            "Repeat 4",
            "Repeat 3",
            "Repeat 2",
            "Repeat 1",
            "Repeat 0",
        ],
        ylim=(-0.55, 5.55),
        xlim=(-0.035, 0.09),
        xlabel="Oriented minus baseline AUROC",
    )
    a.tick_params(axis="y", length=0)
    a.spines.left.set_visible(False)
    horizontal(a, z, "gain", np.arange(6) + 0.12, PETROL, label="Mirror ECFP")
    horizontal(
        a, z, "over_counts", np.arange(6) - 0.12, INK, fill=False, label="Signed counts"
    )
    a.legend(loc="lower center", bbox_to_anchor=(0.43, 1.01), ncol=2)
    rows = (
        pd.read_csv(OUT / "panels.csv")
        .set_index("method")
        .loc[["fraction", "achiral", "chiral", "mirror", "aligned"]]
    )
    comparison(
        b,
        ["Sign only", "Achiral", "Chiral", "Mirror ECFP", "Aligned"],
        (0.465, 0.805),
        [0.5, 0.6, 0.7, 0.8],
        "Within-pair concordance",
    )
    horizontal(
        b, rows.iloc[:4], "concordance", np.arange(4), INK, fill=False, label="Controls"
    )
    horizontal(b, rows.iloc[4:], "concordance", [4], PETROL, label="Aligned vote")
    b.legend(loc="lower center", bbox_to_anchor=(0.45, 1.01), ncol=2)
    save(fig, "ranking")


def gallery():
    # First two distinct source articles per model after the size and licence filters.
    t = pd.read_parquet(CACHE / "cohort.parquet")
    candidates = pd.read_csv("audit/confident.csv").join(
        t[["heavy", "smiles"]], on="idx"
    )
    candidates = candidates[(candidates.licence == "CC BY") & (candidates.heavy <= 30)]
    fig, axes = plt.subplots(2, 3, figsize=(7, 4.25))
    fig.subplots_adjust(
        left=0.018, right=0.982, bottom=0.09, top=0.905, wspace=0.105, hspace=0.47
    )
    selected = []
    used = set()
    for j, (model, name) in enumerate(
        [
            ("mirror", "Mirror ECFP"),
            ("3Danti", "Antisymmetric 3D"),
            ("oriented", "Oriented ligands"),
        ]
    ):
        choices = (
            candidates[(candidates.model == model) & ~candidates.pmcid.isin(used)]
            .drop_duplicates("pmcid")
            .iloc[:2]
        )
        assert len(choices) == 2
        used.update(choices.pmcid)
        for i, r in enumerate(choices.itertuples()):
            ax = axes[i, j]
            mol = Chem.MolFromSmiles(r.smiles)
            drawer = rdMolDraw2D.MolDraw2DCairo(1000, 630)
            opt = drawer.drawOptions()
            opt.useBWAtomPalette()
            opt.bondLineWidth = 3.8
            opt.maxFontSize = 49
            opt.minFontSize = 30
            opt.padding = 0.06
            drawer.DrawMolecule(mol)
            drawer.FinishDrawing()
            ax.imshow(Image.open(BytesIO(drawer.GetDrawingText())))
            ax.axis("off")
            if i == 0:
                ax.text(
                    0,
                    1.12,
                    "abc"[j],
                    transform=ax.transAxes,
                    weight="bold",
                    fontsize=10,
                )
                ax.text(
                    0.105,
                    1.12,
                    name,
                    transform=ax.transAxes,
                    weight="semibold",
                    fontsize=8.2,
                )
            ax.text(
                0.5,
                -0.056,
                f"{r.unit_value:+g}°     P(+) {r.score:.3f}",
                ha="center",
                va="top",
                color=PETROL,
                transform=ax.transAxes,
                weight="medium",
                fontsize=8.1,
            )
            ax.text(
                0.5,
                -0.18,
                r.pmcid,
                ha="center",
                va="top",
                transform=ax.transAxes,
                fontsize=6.8,
            )
            selected.append(
                dict(
                    panel="abc"[j],
                    row=i + 1,
                    idx=r.idx,
                    pmcid=r.pmcid,
                    record_id=r.record_id,
                    licence=r.licence,
                )
            )
    pd.DataFrame(selected).to_csv(OUT / "gallery_sources.csv", index=False)
    save(fig, "cases")


if __name__ == "__main__":
    support()
    ranking()
    gallery()
