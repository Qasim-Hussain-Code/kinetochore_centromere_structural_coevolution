#!/usr/bin/env python3
# draws the five figures, a few seconds
#   figure 1  how the frozen model does on the species it never saw, against the genus it
#             was fitted on, and how that moves when the labels are worked out another way
#   figure 2  the real interface against the permutation and random patch nulls
#   figure 3  the structural model against the plain baseline, as a paired difference
#   figure 4  the leakage audit, shared ancestry on one side and assembly quality on the other
#   figure 5  every species on the tree, its centromeres and the label it was given
#
# everything is read from the results tables, nothing is recomputed here
# figure 5 also reads the centromere table step 01 writes, for the single centromeres
# a figure whose table is missing is skipped and said so, it is never drawn from nothing
#
# usage:
#   python scripts/09_generate_figures.py

import argparse
import os
import time

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from lib_kcsc import ensure_dir, log_resources, path

DPI = 300
# three hues that stay apart for a reader with colour blindness and in grey print
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK_SOFT, GRID = "#191919", "#666666", "#d9d9d9"
FEATURE_NAMES = {
    "radical_frac": "radical fraction",
    "net_charge_shift": "net charge shift",
    "conserved_site_shift": "conserved site shift",
    "indel_burden": "indel burden",
    "interface_dnds_ratio": "interface dN/dS ratio",
}


def house_style():
    plt.rcParams.update({
        "figure.dpi": DPI, "savefig.dpi": DPI,
        "font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9,
        "axes.edgecolor": INK_SOFT, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK_SOFT, "ytick.color": INK_SOFT,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "grid.alpha": 0.7, "legend.frameon": False, "savefig.bbox": "tight",
        "figure.facecolor": "white", "axes.facecolor": "white",
        # matplotlib draws a minus as a unicode dash by default, and this repository
        # keeps to plain ascii everywhere, figures included
        "axes.unicode_minus": False,
    })


def save(fig, name):
    out = path("figures", name)
    ensure_dir(path("figures"))
    fig.savefig(out + ".png", dpi=DPI)
    # no creation date in the pdf, so the same figure gives the same file on every run
    fig.savefig(out + ".pdf", metadata={"CreationDate": None})
    plt.close(fig)
    print("  %s.png and %s.pdf" % (name, name))


def read(table):
    f = path("results", table)
    if not os.path.exists(f):
        return None
    try:
        return pd.read_csv(f, sep="\t")
    except pd.errors.EmptyDataError:
        return None


################## figure 1, transfer by clade ##################
def figure_one(summary, secondary):
    rows = summary[summary["analysis"].str.startswith("control1")].copy()
    if rows.empty:
        print("  figure 1 skipped, control 1 has not been run")
        return
    pretty = {
        "control1 discovery": "$\\it{Jamesozyma}$\n(in sample)",
        "control1 held_out_budding_yeast": "other budding yeasts\n(never seen)",
        "control1 held_out_budding_yeast, genera resampled": "same, whole genera\nresampled",
        "control1 held_out_budding_yeast, missing proteins pooled":
            "with the species\nlacking a protein",
        "control1 cross_clade": "distant fungi\n(never seen)",
    }
    # the distant fungi carry no centromere label, so "all unseen species" is the same
    # 123 species as the budding yeast row, and drawing it twice says nothing
    rows = rows[rows["analysis"].isin(pretty) & (rows["n_species"] > 0)].copy()
    rows["label"] = rows["analysis"].map(pretty)
    rows["kind"] = np.where(rows["analysis"] == "control1 discovery", "fitted", "held")
    rows.loc[rows["analysis"].str.endswith("missing proteins pooled"), "kind"] = "pooled"

    # the same frozen scores against the labels the other ancestral states give
    if secondary is not None and "analysis" in secondary:
        other = {
            "D whole tree": "labels from the\nwhole tree estimate",
            "D genus median": "labels from the\ngenus median",
            "D their tree": "labels from the\npublished tree",
            "D 10 bp classes": "labels from 10 bp\nclasses on the tree",
            "E second search": "with the proteins\na second search found",
        }
        d = secondary[secondary["analysis"].isin(other)].copy()
        if len(d):
            d["label"] = d["analysis"].map(other)
            d["kind"] = "relabelled"
            d["n_species"] = d["held_out_species"]
            d["n_positive"] = d["held_out_positive"]
            rows = pd.concat([rows, d[["analysis", "label", "kind", "n_species", "n_positive",
                                       "auroc", "auroc_lo", "auroc_hi"]]], ignore_index=True)
    # top to bottom: the clade it was fitted on, the main result, then the variations
    order = ["control1 discovery", "control1 held_out_budding_yeast",
             "control1 held_out_budding_yeast, genera resampled",
             "control1 held_out_budding_yeast, missing proteins pooled",
             "control1 cross_clade", "E second search", "D whole tree", "D genus median",
             "D 10 bp classes", "D their tree"]
    rows["rank"] = rows["analysis"].map({a: i for i, a in enumerate(order)})
    rows = rows.sort_values("rank", ascending=False).reset_index(drop=True)
    colour_of = {"fitted": ORANGE, "held": BLUE, "pooled": BLUE, "relabelled": INK_SOFT}

    fig, ax = plt.subplots(figsize=(6.4, 0.62 * len(rows) + 1.5))
    for i, r in rows.iterrows():
        colour = colour_of[r["kind"]]
        lo = r["auroc_lo"] if r["auroc_lo"] == r["auroc_lo"] else r["auroc"]
        hi = r["auroc_hi"] if r["auroc_hi"] == r["auroc_hi"] else r["auroc"]
        ax.plot([lo, hi], [i, i], color=colour, linewidth=2, solid_capstyle="round",
                zorder=2)
        # an open circle for the two rows that are not a fair test of transfer, the clade
        # the model was fitted on and the scores that pool over missing proteins
        hollow = r["kind"] in ("fitted", "pooled")
        ax.plot([r["auroc"]], [i], "o", color=colour, markersize=9,
                markerfacecolor="white" if hollow else colour,
                markeredgecolor=colour if hollow else "white", markeredgewidth=1.6, zorder=3)
        ax.annotate("%.2f [%.2f, %.2f]" % (r["auroc"], lo, hi),
                    (max(hi, r["auroc"]), i), xytext=(9, 0),
                    textcoords="offset points", va="center", fontsize=8, color=INK)
        ax.annotate("n=%d, %d positive" % (r["n_species"], r["n_positive"]),
                    (0.012, i), xytext=(0, -13), textcoords="offset points",
                    va="center", fontsize=7, color=INK_SOFT)

    ax.axvline(0.5, color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)), zorder=1)
    ax.annotate("chance", (0.5, len(rows) - 0.42), xytext=(4, 0),
                textcoords="offset points", fontsize=7.5, color=INK_SOFT)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows["label"], fontsize=8.5)
    ax.set_xlim(0, 1.06)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("AUROC for predicting a centromere transition (95 per cent interval)")
    ax.set_title("The frozen signature on the genus it was fitted on and on species it never saw",
                 loc="left", pad=12)
    ax.grid(axis="y", visible=False)
    ax.set_ylim(-0.6, len(rows) - 0.3)
    handles = [plt.Line2D([], [], color=ORANGE, marker="o", linestyle="-", linewidth=2,
                          markersize=8, markerfacecolor="white", label="fitted on this genus"),
               plt.Line2D([], [], color=BLUE, marker="o", linestyle="-", linewidth=2,
                          markersize=8, label="held out, main labels"),
               plt.Line2D([], [], color=INK_SOFT, marker="o", linestyle="-", linewidth=2,
                          markersize=8, label="held out, other labels or a second search")]
    # under the axis, where it cannot sit on a row
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3,
              fontsize=7.5)
    save(fig, "figure1_clade_transfer")


################## figure 2, against the nulls ##################
def figure_two(perm_draws, patch_draws, perm, patches):
    if perm_draws is None and patch_draws is None:
        print("  figure 2 skipped, the null draws have not been written")
        return
    fig = plt.figure(figsize=(9.2, 4.0))
    grid = fig.add_gridspec(3, 2, hspace=0.12, wspace=0.28)

    # one small panel per null, stacked on the same x axis
    # drawn on top of each other the three were hard to tell apart
    observed = float(perm["observed_auroc"].iloc[0]) if perm is not None and len(perm) else np.nan
    p_of = dict(zip(perm["null"], perm["empirical_p"])) if perm is not None else {}
    nulls = [("sister clade swap", "sister clade swap, the test"),
             ("naive tip shuffle", "naive tip shuffle"),
             ("shuffle inside each genus", "shuffle inside each genus")]
    edges = None
    if perm_draws is not None:
        # the same bin edges for every null, so the bars can be compared by eye
        edges = np.histogram_bin_edges(perm_draws["auroc"].dropna(), bins=36)
    first = None
    for row, (name, shown) in enumerate(nulls):
        ax = fig.add_subplot(grid[row, 0], sharex=first)
        first = first or ax
        v = perm_draws.loc[perm_draws["null_type"] == name, "auroc"].dropna() \
            if perm_draws is not None else []
        if len(v):
            ax.hist(v, bins=edges, color=AQUA, alpha=0.6, edgecolor="white", linewidth=0.5)
        top = ax.get_ylim()[1]
        ax.set_ylim(0, top * 1.35)
        if observed == observed:
            ax.axvline(observed, color=ORANGE, linewidth=2.2, zorder=5)
        p = p_of.get(name, np.nan)
        # two short lines in the top left corner, clear of the real AUROC near 0.63
        ax.text(0.01, 0.95, "%s\np = %.3f, n=%d" % (shown, p, len(v)), transform=ax.transAxes,
                fontsize=7.5, va="top", color=INK, linespacing=1.3)
        ax.tick_params(axis="y", labelsize=7)
        if row < 2:
            ax.tick_params(axis="x", labelbottom=False)
        if row == 0:
            ax.set_title("a  Labels moved 1000 times, three ways", loc="left")
            if observed == observed:
                ax.annotate("real labels %.2f" % observed, (observed, top * 1.35),
                            xytext=(5, -2), textcoords="offset points", fontsize=8,
                            color=ORANGE, va="top", fontweight="bold")
        if row == 1:
            ax.set_ylabel("permutations")
    ax.set_xlabel("AUROC on the unseen species")

    ax = fig.add_subplot(grid[:, 1])
    if patch_draws is not None and len(patch_draws):
        # the connected patches are the test, the scattered draws are drawn as an outline
        kind = patch_draws["null_type"] if "null_type" in patch_draws else None
        v = patch_draws.loc[kind == "connected surface patch", "auroc"].dropna() \
            if kind is not None else patch_draws["auroc"].dropna()
        edges = np.histogram_bin_edges(patch_draws["auroc"].dropna(), bins=28)
        ax.hist(v, bins=edges, color=AQUA, alpha=0.6, edgecolor="white", linewidth=0.5,
                label="connected surface patches (n=%d)" % len(v))
        if kind is not None and (kind == "scattered residues").any():
            w = patch_draws.loc[kind == "scattered residues", "auroc"].dropna()
            ax.hist(w, bins=edges, histtype="step", color=INK_SOFT, linewidth=0.9,
                    label="scattered residues (n=%d)" % len(w))
        top = ax.get_ylim()[1]
        ax.set_ylim(0, top * 1.4)
        if patches is not None and len(patches):
            p95 = float(patches["null_p95"].iloc[0])
            obs = float(patches["observed_auroc"].iloc[0])
            h3 = float(patches["h3_auroc"].iloc[0])
            # the lines stop short of the legend instead of running through it
            ax.plot([p95, p95], [0, top * 1.06], color=INK_SOFT, linewidth=1.2,
                    linestyle=(0, (4, 3)), label="95th percentile %.2f" % p95)
            ax.plot([obs, obs], [0, top * 1.06], color=ORANGE, linewidth=2.2, zorder=5)
            # this is the radical fraction alone, so it is not the 0.55 of the whole model
            ax.annotate("radical fraction at the\nreal DNA interface %.2f" % obs, (obs, top * 1.06),
                        xytext=(0, 2), textcoords="offset points", fontsize=8,
                        color=ORANGE, ha="center", va="bottom", fontweight="bold")
            if h3 == h3:
                ax.plot([h3, h3], [0, top * 1.06], color=BLUE, linewidth=2.2, zorder=5)
                ax.annotate("canonical H3\n%.2f" % h3, (h3, top * 0.55),
                            xytext=(-6, 0), textcoords="offset points", fontsize=8,
                            color=BLUE, va="top", ha="right", fontweight="bold")
    ax.set_xlabel("AUROC on the unseen species")
    ax.set_ylabel("random patches")
    ax.set_title("b  Same size surface patches away from the DNA", loc="left")
    # under the axis, inside it the legend sat on the label of the real interface
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3,
              columnspacing=1.0, handlelength=1.6)

    fig.suptitle("The DNA contacting interface measured against its own null distributions",
                 x=0.005, ha="left", fontsize=10.5)
    # tight_layout cannot handle the stacked panels, so the margins are set by hand
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.12, top=0.86)
    save(fig, "figure2_interface_against_nulls")


################## figure 3, against the plain baseline ##################
def figure_three(baseline, summary):
    if baseline is None or not len(baseline):
        print("  figure 3 skipped, control 4 has not been run")
        return
    b = baseline.iloc[0]
    items = [
        ("AUROC", b["delta_auroc"], b["delta_auroc_lo"], b["delta_auroc_hi"]),
        ("MCC", b["delta_mcc"], b["delta_mcc_lo"], b["delta_mcc_hi"]),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.4),
                             gridspec_kw={"width_ratios": [1.15, 1.0]})

    ax = axes[0]
    rows = summary[summary["analysis"].isin(
        ["control1 all transfer species", "control4 baseline on transfer species"])].copy()
    names = {"control1 all transfer species": "structural\ninterface model",
             "control4 baseline on transfer species": "plain baseline\n(divergence only)"}
    rows["label"] = rows["analysis"].map(names)
    rows = rows.dropna(subset=["label"]).reset_index(drop=True)
    for i, r in rows.iterrows():
        colour = ORANGE if "structural" in r["label"] else BLUE
        ax.plot([r["auroc_lo"], r["auroc_hi"]], [i, i], color=colour, linewidth=2,
                solid_capstyle="round")
        ax.plot([r["auroc"]], [i], "o", color=colour, markersize=9,
                markeredgecolor="white", markeredgewidth=1.6)
        ax.annotate("%.2f" % r["auroc"], (r["auroc"], i), xytext=(0, 11),
                    textcoords="offset points", ha="center", fontsize=8.5, color=INK)
    ax.axvline(0.5, color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)))
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows["label"], fontsize=8.5)
    ax.set_xlim(0, 1.05)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("AUROC on the unseen species")
    ax.set_title("a  The two models side by side", loc="left")
    ax.grid(axis="y", visible=False)

    ax = axes[1]
    for i, (name, val, lo, hi) in enumerate(items):
        helps = lo > 0
        colour = ORANGE if helps else INK_SOFT
        ax.plot([lo, hi], [i, i], color=colour, linewidth=2, solid_capstyle="round")
        ax.plot([val], [i], "o", color=colour, markersize=9, markeredgecolor="white",
                markeredgewidth=1.6)
        # to the right of the interval, where it cannot cross the zero line
        ax.annotate("%+.2f [%+.2f, %+.2f]" % (val, lo, hi), (hi, i), xytext=(7, 0),
                    textcoords="offset points", va="center", fontsize=8, color=INK)
    ax.axvline(0, color=INK, linewidth=1.1)
    ax.annotate("no gain", (0, len(items) - 0.5), xytext=(5, 0),
                textcoords="offset points", fontsize=7.5, color=INK_SOFT)
    ax.set_yticks(range(len(items)))
    ax.set_yticklabels([n for n, _v, _l, _h in items], fontsize=9)
    ax.set_ylim(-0.6, len(items) - 0.35)
    ax.set_xlabel("structural model minus plain baseline (paired, 95 per cent interval)")
    ax.set_title("b  What the structure adds", loc="left")
    ax.grid(axis="y", visible=False)
    span = max(abs(min(l for _n, _v, l, _h in items)), abs(max(h for _n, _v, _l, h in items)), 0.1)
    ax.set_xlim(-span * 1.3, span * 2.4)

    fig.suptitle("Do 3D interface features beat plain evolutionary divergence",
                 x=0.005, ha="left", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure3_structure_against_baseline")


################## figure 4, the leakage audit ##################
def figure_four(leak_summary, leak_features):
    if leak_summary is None or not len(leak_summary):
        print("  figure 4 skipped, control 5 has not been run")
        return
    s = leak_summary.iloc[0]
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.6),
                             gridspec_kw={"width_ratios": [1.0, 1.25]})

    ax = axes[0]
    # the three are not alike, the first is a mean over 200 random training sets, the
    # second the frozen model, and the third is fitted and scored on the same species
    bars = [
        ("fitted on 7 random species\n(mean and middle 95% of 200)", s["naive_random_split_auroc"], ORANGE),
        ("fitted on $\\it{Jamesozyma}$\n(the frozen model)", s["clade_split_auroc"], BLUE),
        ("assembly metrics only\n(fitted and scored on all)", s["assembly_only_auroc"], AQUA),
    ]
    ys = np.arange(len(bars))
    for i, (name, val, colour) in enumerate(bars):
        if val != val:
            continue
        ax.barh(i, val, height=0.52, color=colour, edgecolor="white", linewidth=1.4)
        right = val
        if i == 0 and "naive_split_auroc_p97_5" in s.index:
            # the middle 95 per cent of the 200 random splits
            lo, hi = s["naive_split_auroc_p2_5"], s["naive_split_auroc_p97_5"]
            ax.plot([lo, hi], [i, i], color=INK, linewidth=1.2, zorder=4)
            right = max(val, hi)
        ax.annotate("%.2f" % val, (right, i), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=8.5, color=INK)
    ax.axvline(0.5, color=INK_SOFT, linewidth=1, linestyle=(0, (4, 3)))
    ax.annotate("chance", (0.5, len(bars) - 0.42), xytext=(4, 0),
                textcoords="offset points", fontsize=7.5, color=INK_SOFT)
    ax.set_yticks(ys)
    ax.set_yticklabels([n for n, _v, _c in bars], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlim(0, 1.08)
    ax.set_xlabel("AUROC")
    ax.set_title("a  The frozen model against two other fits", loc="left")
    ax.grid(axis="y", visible=False)
    # keep the grid lines behind the bars
    ax.set_axisbelow(True)

    ax = axes[1]
    if leak_features is not None and len(leak_features):
        f = leak_features.copy()
        f["abs_label"] = f["spearman_with_label"].abs()
        f["abs_assembly"] = f["spearman_with_assembly"].abs()
        f = f.sort_values("abs_label", ascending=True).reset_index(drop=True)
        for i, r in f.iterrows():
            ax.plot([r["abs_assembly"], r["abs_label"]], [i, i], color=GRID, linewidth=2,
                    zorder=1, solid_capstyle="round")
            ax.plot([r["abs_assembly"]], [i], "o", color=AQUA, markersize=8,
                    markeredgecolor="white", markeredgewidth=1.4, zorder=3)
            ax.plot([r["abs_label"]], [i], "o", color=BLUE, markersize=8,
                    markeredgecolor="white", markeredgewidth=1.4, zorder=3)
            if r["fail_flagged"]:
                ax.annotate("flagged", (max(r["abs_assembly"], r["abs_label"]), i),
                            xytext=(9, 0), textcoords="offset points", va="center",
                            fontsize=7.5, color=ORANGE, fontweight="bold")
        ax.set_yticks(range(len(f)))
        ax.set_yticklabels([FEATURE_NAMES.get(n, n.replace("_", " ")) for n in f["feature"]],
                           fontsize=8)
        ax.set_ylim(-0.6, len(f) - 0.4)
        ax.set_xlabel("absolute Spearman correlation")
        handles = [plt.Line2D([], [], color=BLUE, marker="o", linestyle="", markersize=8,
                              label="with the centromere label"),
                   plt.Line2D([], [], color=AQUA, marker="o", linestyle="", markersize=8,
                              label="with its worst assembly metric")]
        # under the axis, inside it the legend sat on the last "flagged"
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2,
                  fontsize=7.5)
    ax.set_title("b  Does a feature track the assembly instead of the biology", loc="left")
    ax.grid(axis="y", visible=False)

    fig.suptitle("Leakage audit, shared ancestry and assembly quality",
                 x=0.005, ha="left", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    save(fig, "figure4_leakage_audit")


################## figure 5, the labels on the tree ##################
def tree_positions(tree):
    # x is the distance from the root, each tip gets a row and an inner node sits
    # half way between its outermost children
    depths = tree.depths()
    y = {t: i for i, t in enumerate(tree.get_terminals())}

    def place(clade):
        if clade not in y:
            rows = [place(c) for c in clade.clades]
            y[clade] = (min(rows) + max(rows)) / 2
        return y[clade]

    place(tree.root)
    return depths, y


def figure_five(labels):
    cen_file = path("data", "interim", "centromeres.tsv")
    tree_file = path("results", "species_tree.treefile")
    if labels is None or not os.path.exists(cen_file) or not os.path.exists(tree_file):
        print("  figure 5 skipped, it needs results/labels.tsv, the species tree and the")
        print("  centromere table that step 01 writes to data/interim")
        return
    from Bio import Phylo

    cens = pd.read_csv(cen_file, sep="\t")
    tree = Phylo.read(tree_file, "newick")
    # the Mucorales genomes are the most distant ones searched, so the tree is rooted on them
    tree.root_with_outgroup([t for t in tree.get_terminals()
                             if t.name.startswith(("Mucor", "Parasitella"))])
    keep = set(labels["species"].str.replace(" ", "_"))
    for t in list(tree.get_terminals()):
        if t.name not in keep:
            tree.prune(t)
    # pruning the outgroup leaves the old root as a long bare stem, which squeezes the tree
    while len(tree.root.clades) == 1:
        tree.root = tree.root.clades[0]
    tree.root.branch_length = 0
    tree.ladderize(reverse=True)

    depths, y = tree_positions(tree)
    tips = tree.get_terminals()
    lab = labels.set_index(labels["species"].str.replace(" ", "_"))
    # the species step 03 could not score, because one of the interface proteins was not found
    unscored = set()
    scores_file = path("results", "frozen_scores.tsv")
    if os.path.exists(scores_file):
        sc = pd.read_csv(scores_file, sep="\t")
        unscored = set(sc.loc[sc["split"] == "missing_protein", "species"])

    fig, (axt, axd) = plt.subplots(1, 2, figsize=(7.4, 0.118 * len(tips) + 1.3), sharey=True,
                                   gridspec_kw={"width_ratios": [1.3, 1.0], "wspace": 0.01})
    for clade in tree.find_clades(order="preorder"):
        for child in clade.clades:
            axt.plot([depths[clade]] * 2, [y[clade], y[child]], color=INK_SOFT, linewidth=0.5)
            axt.plot([depths[clade], depths[child]], [y[child]] * 2, color=INK_SOFT,
                     linewidth=0.5)
    deepest = max(depths[t] for t in tips)
    for t in tips:
        # the name from the label table, so Arxiozyma sp. VP_05 keeps its underscore
        name = lab.loc[t.name, "species"]
        axt.text(deepest * 1.03, y[t], name, fontsize=4.6, va="center", style="italic",
                 color="#9a9a9a" if name in unscored else INK,
                 fontweight="bold" if lab.loc[t.name, "genus"] == "Jamesozyma" else "normal")

    # the whole genome duplication sits on the stem of the clade that holds S. cerevisiae
    # and V. polyspora, the two species usually taken to span the duplicated lineage
    pair = [t for t in tips if t.name in ("Saccharomyces_cerevisiae", "Vanderwaltozyma_polyspora")]
    if len(pair) == 2:
        wgd = tree.common_ancestor(pair)
        trail = tree.get_path(wgd)
        parent = trail[-2] if len(trail) > 1 else tree.root
        x_mid = (depths[parent] + depths[wgd]) / 2
        axt.plot([x_mid], [y[wgd]], "s", color=INK, markersize=3.2, zorder=5)
        axt.text(x_mid, y[wgd] - 0.9, "WGD", fontsize=5, ha="center", va="bottom", color=INK)

    # a scale bar under the tree, 0.1 substitutions per site
    bar_y = len(tips) + 0.6
    axt.plot([0, 0.1], [bar_y, bar_y], color=INK, linewidth=0.8)
    axt.text(0.05, bar_y + 0.4, "0.1 substitutions per site", fontsize=5, ha="center", va="top")
    axt.set_xlim(0, deepest * 1.7)
    axt.axis("off")

    colour = {"ancestral": INK_SOFT, "bimodal": BLUE, "transitioned": ORANGE}
    last_genus, shade = None, False
    for t in tips:
        r = lab.loc[t.name]
        if r["genus"] != last_genus:
            shade, last_genus = not shade, r["genus"]
        if shade:
            axd.axhspan(y[t] - 0.5, y[t] + 0.5, color="#f2f2f2", linewidth=0, zorder=0)
        v = cens.loc[cens["Species"] == r["species"], "CDEII_Length"].dropna().values
        axd.plot(v, [y[t]] * len(v), "|", color="#9a9a9a", markersize=3.2,
                 markeredgewidth=0.6, zorder=2)
        # a species alone in its genus is measured against the whole tree, drawn dotted
        alone = bool(r.get("only_species_in_genus", False))
        axd.plot([r["ancestral_median"]] * 2, [y[t] - 0.42, y[t] + 0.42], color=INK,
                 linewidth=0.9, zorder=3, linestyle=(0, (1, 1)) if alone else "-")
        axd.plot([r["cdeii_median"]], [y[t]], "o", color=colour[r["label_class"]],
                 markersize=3.4, markeredgecolor="white", markeredgewidth=0.4, zorder=4)
    axd.set_xlim(20, 205)
    # room under the last species for the scale bar
    axd.set_ylim(len(tips) + 1.2, -0.7)
    axd.set_xlabel("CDEII length (bp)")
    axd.grid(axis="y", visible=False)
    axd.tick_params(axis="y", left=False, labelleft=False)
    axd.spines["left"].set_visible(False)

    # counted over the species drawn, M. bulderi has no genome and is not on the tree
    drawn = lab.loc[[t.name for t in tips]]
    handles = [plt.Line2D([], [], color=colour[k], marker="o", linestyle="", markersize=5,
                          label="%s, species median (%d)"
                          % (k, int((drawn["label_class"] == k).sum())))
               for k in ("ancestral", "bimodal", "transitioned")]
    handles += [plt.Line2D([], [], color="#9a9a9a", marker="|", linestyle="", markersize=6,
                           label="one centromere"),
                plt.Line2D([], [], color=INK, marker="|", linestyle="", markersize=7,
                           markeredgewidth=1.2, label="genus root length the label is measured from"),
                plt.Line2D([], [], color=INK, linestyle=(0, (1, 1)), linewidth=0.9,
                           label="whole tree estimate, for a genus of one species"),
                plt.Line2D([], [], linestyle="", label="bold: the discovery genus"),
                plt.Line2D([], [], linestyle="",
                           label="grey name: not scored, an interface protein was not found"),
                plt.Line2D([], [], color=INK, marker="s", linestyle="", markersize=3.5,
                           label="WGD: the whole genome duplication")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.01, 0.985), ncol=3,
               fontsize=6.0, frameon=False, columnspacing=1.2)
    fig.suptitle("CDEII length of every annotated centromere, on the species tree",
                 x=0.01, y=0.998, ha="left", fontsize=10.5)
    # the legend has four rows now, so the plot starts lower
    fig.subplots_adjust(top=0.945)
    save(fig, "figure5_labels_on_tree")


def main():
    ap = argparse.ArgumentParser(description="draw the five figures from the results tables")
    ap.parse_args()
    started = time.time()
    house_style()
    print("")
    print("################## drawing the figures ##################")

    summary = read("benchmark_summary.tsv")
    if summary is None:
        raise SystemExit("results/benchmark_summary.tsv is not there, run step 04 first")

    figure_one(summary, read("secondary_analyses.tsv"))
    figure_two(read("null_permutation_draws.tsv"), read("null_patch_draws.tsv"),
               read("control_permutation.tsv"), read("control_random_modules.tsv"))
    figure_three(read("control_baseline.tsv"), summary)
    figure_four(read("control_leakage_summary.tsv"), read("control_leakage.tsv"))
    figure_five(read("labels.tsv"))

    print("")
    print("  all of them are in figures/ at %d dpi" % DPI)
    log_resources("09_generate_figures", started)


if __name__ == "__main__":
    main()
