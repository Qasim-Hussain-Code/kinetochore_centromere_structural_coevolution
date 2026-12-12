#!/usr/bin/env python3
# the two DNA sites a point centromere is read at, CDEI by Cbf1 and the CCG core of CDEIII by
# Cep3, and how sites and readers have changed across the family, a few seconds
#
# the four tests are the ones docs/cdei_plan.md fixed before any of them was run
#   H1  the Cbf1 residues that touch E-box bases are more conserved than the rest of Cbf1
#   H2  CDEI changes at the two central positions of its E-box more than at the four outer ones
#   H3  the share of CACGTG among a species' CDEI follows the species tree
#   H4  the CCG core of CDEIII changes less than the three positions on either side of it
#
# nothing here touches the benchmark or its frozen model
#
# usage:
#   python scripts/10_cdei_readers.py

import argparse
import gzip
import math
import os
import re
import time

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from lib_kcsc import RANDOM_SEED, ensure_dir, log_resources, path, read_fasta

DRAWS = 10000
CONTACT = 4.0
MIN_SITES = 5
CBF1_TEMPLATES = ("8ow0", "8ovw", "8ow1")
# the sugar and phosphate atoms of a nucleotide, the rest is the base
BACKBONE = {"P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'", "O2'"}
MAIN_CHAIN = {"N", "CA", "C", "O"}
NUCLEOTIDE = {"DA": "A", "DC": "C", "DG": "G", "DT": "T"}
BLUE, ORANGE, INK, INK_SOFT, GRID = "#257de0", "#f47230", "#191919", "#666666", "#d9d9d9"


def entropy(letters):
    n = len(letters)
    if n == 0:
        return np.nan
    counts = pd.Series(list(letters)).value_counts().values / n
    return float(-(counts * np.log2(counts)).sum())


################## H1, the Cbf1 residues that read the E-box ##################
def cbf1_readers():
    # the Cbf1 residues whose side chains come within CONTACT of a base of an E-box, CANNTG,
    # in any of the three structures, in S. cerevisiae numbering
    import gemmi

    sres = pd.read_csv(path("data", "interim", "structure_residues.tsv"), sep="\t")
    cbf1 = sres[sres["gene"] == "CBF1"]
    readers = set()
    for pdb in CBF1_TEMPLATES:
        with gzip.open(path("data", "structures", "%s.cif.gz" % pdb), "rt") as fh:
            st = gemmi.read_structure_string(fh.read())
        st.remove_hydrogens()
        st.remove_alternative_conformations()
        model = st[0]
        here = cbf1[cbf1["pdb"] == pdb.upper()]
        ref_of = {(r.chain, r.struct_resnum): int(r.ref_pos) for r in here.itertuples()}
        chains = set(here["chain"])
        ns = gemmi.NeighborSearch(model, st.cell, 5).populate()
        for ch in model:
            nts = [r for r in ch if r.name in NUCLEOTIDE]
            seq = "".join(NUCLEOTIDE[r.name] for r in nts)
            for m in re.finditer(r"(?=(CA..TG))", seq):
                for nt in nts[m.start():m.start() + 6]:
                    for atom in nt:
                        if atom.name in BACKBONE:
                            continue
                        for mark in ns.find_atoms(atom.pos, "\0", radius=CONTACT):
                            cra = mark.to_cra(model)
                            if cra.chain.name in chains and cra.atom.name not in MAIN_CHAIN:
                                rp = ref_of.get((cra.chain.name, cra.residue.seqid.num))
                                if rp is not None:
                                    readers.add(rp)
    return sorted(readers), sorted(set(cbf1["ref_pos"].astype(int)))


def cbf1_conservation(atlas_species):
    # for every Cbf1 position resolved in a structure, how many atlas species carry a residue
    # other than the commonest one there
    f = path("data", "interim", "alignments_recovered", "CBF1.aln.faa")
    if not os.path.exists(f):
        f = path("data", "interim", "alignments", "CBF1.aln.faa")
    aln = read_fasta(f)
    sc = aln["Saccharomyces_cerevisiae"]
    column, k = {}, 0
    for i, ch in enumerate(sc):
        if ch != "-":
            k += 1
            column[k] = i
    names = [n for n in aln if n in atlas_species]
    readers, resolved = cbf1_readers()
    rows = []
    for pos in resolved:
        if pos not in column:
            continue
        letters = [aln[n][column[pos]] for n in names if aln[n][column[pos]] != "-"]
        if not letters:
            continue
        top = pd.Series(letters).value_counts()
        rows.append({"position": pos, "s_cerevisiae": sc[column[pos]],
                     "commonest": top.index[0], "species": len(letters),
                     "species_differing": int(len(letters) - top.iloc[0]),
                     "reads_ebox_base": pos in readers})
    return pd.DataFrame(rows), len(names)


def test_h1(cons, rng):
    obs = cons.loc[cons["reads_ebox_base"], "species_differing"].mean()
    k = int(cons["reads_ebox_base"].sum())
    pool = cons["species_differing"].values
    null = np.array([pool[rng.choice(len(pool), k, replace=False)].mean() for _ in range(DRAWS)])
    p = (1.0 + float((null <= obs).sum())) / (1.0 + DRAWS)
    return obs, float(null.mean()), p


################## H2 and H4, which positions change ##################
def position_entropies(seqs_by_genus, positions):
    rows = []
    for genus, seqs in sorted(seqs_by_genus.items()):
        if len(seqs) < MIN_SITES:
            continue
        for p in positions:
            rows.append({"genus": genus, "position": p + 1, "sites": len(seqs),
                         "entropy": entropy([s[p] for s in seqs])})
    return pd.DataFrame(rows)


def count_genera(ent, chosen, compare):
    # in how many genera the chosen positions have the larger (compare=">") or smaller ("<")
    # mean entropy than the rest
    n = 0
    for _g, d in ent.groupby("genus"):
        a = d[d["position"].isin(chosen)]["entropy"].mean()
        b = d[~d["position"].isin(chosen)]["entropy"].mean()
        n += (a > b) if compare == ">" else (a < b)
    return int(n)


def test_positions(ent, chosen, compare, rng):
    obs = count_genera(ent, chosen, compare)
    # the null gives each genus its own random choice of the same number of positions
    by_genus = [d["entropy"].values for _g, d in ent.groupby("genus")]
    k = len(chosen)
    null = np.empty(DRAWS)
    for i in range(DRAWS):
        n = 0
        for e in by_genus:
            pick = np.zeros(len(e), dtype=bool)
            pick[rng.choice(len(e), k, replace=False)] = True
            a, b = e[pick].mean(), e[~pick].mean()
            n += (a > b) if compare == ">" else (a < b)
        null[i] = n
    p = (1.0 + float((null >= obs).sum())) / (1.0 + DRAWS)
    return obs, float(null.mean()), p, len(by_genus)


################## H3, does CDEI composition follow the tree ##################
def sister_pairs(species):
    # pairs of species that are each other's closest relatives once the tree is cut down to them
    import dendropy

    tree = dendropy.Tree.get(path=path("results", "species_tree.treefile"), schema="newick",
                             preserve_underscores=True)
    tree.retain_taxa_with_labels([s.replace(" ", "_") for s in species])
    pairs = []
    for node in tree.internal_nodes():
        kids = node.child_nodes()
        if len(kids) == 2 and all(k.is_leaf() for k in kids):
            pairs.append(tuple(k.taxon.label.replace("_", " ") for k in kids))
    return pairs


def test_h3(shares, rng):
    named = shares.set_index("species")["share_cacgtg"]
    # sister pairs are found on the tree tips, whose names carry underscores, so a species
    # whose own name has one, Arxiozyma sp. VP_05, is matched back by its tree name
    by_tree = {s.replace(" ", "_"): s for s in named.index}
    pairs = [(by_tree.get(a.replace(" ", "_"), a), by_tree.get(b.replace(" ", "_"), b))
             for a, b in sister_pairs(list(named.index))]
    pairs = [(a, b) for a, b in pairs if a in named.index and b in named.index]
    idx = {s: i for i, s in enumerate(named.index)}
    left = np.array([idx[a] for a, _b in pairs])
    right = np.array([idx[b] for _a, b in pairs])
    x = named.values
    obs = float(np.abs(x[left] - x[right]).mean())
    null = np.empty(DRAWS)
    for i in range(DRAWS):
        y = rng.permutation(x)
        null[i] = np.abs(y[left] - y[right]).mean()
    p = (1.0 + float((null <= obs).sum())) / (1.0 + DRAWS)
    return obs, float(null.mean()), p, len(pairs)


def holm(ps):
    order = np.argsort(ps)
    out, running = np.empty(len(ps)), 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(ps) - rank) * ps[i]))
        out[i] = running
    return out


################## the figure ##################
def draw(cons, ent1, ent3, shares):
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": INK_SOFT, "xtick.color": INK_SOFT,
                         "ytick.color": INK_SOFT, "axes.unicode_minus": False,
                         "savefig.bbox": "tight"})
    fig = plt.figure(figsize=(9.6, 6.6))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.1], hspace=0.6, wspace=0.55,
                            width_ratios=[1.0, 1.25, 1.0])

    ax = fig.add_subplot(grid[0, :])
    c = cons.sort_values("position")
    ax.bar(c["position"], c["species_differing"], width=0.85, color="#b9b9b9")
    # the readers have no bar at all, every species carries the same residue, so they are
    # marked on the axis instead
    r = c[c["reads_ebox_base"]]
    ax.plot(r["position"], [0] * len(r), "o", color=ORANGE, markersize=6, clip_on=False, zorder=5)
    # the label goes in the empty space above the readers, clear of the tall bars further right
    ax.annotate("%s\n%d species differ" % (", ".join("%s%d" % (a, b) for a, b in
                                                     zip(r["s_cerevisiae"], r["position"])),
                                           r["species_differing"].max()),
                (r["position"].mean(), 0),
                xytext=(r["position"].min() - 12, 0.82 * c["species_differing"].max()),
                textcoords="data", ha="left", va="bottom", fontsize=8, color=ORANGE,
                fontweight="bold", arrowprops={"arrowstyle": "-", "color": ORANGE, "linewidth": 0.8})
    ax.set_xlabel("Cbf1 position, S. cerevisiae numbering, positions resolved in 8OW0, 8OVW and 8OW1")
    ax.set_ylabel("species differing from\nthe commonest residue")
    ax.set_title("a  The Cbf1 residues that touch E-box bases (orange) are the same in every species",
                 loc="left")
    ax.grid(axis="y", color=GRID, linewidth=0.6)

    for k, (ent, title, label, chosen, ticks) in enumerate((
            (ent1, "b  CDEI E-box", "E-box position, CACGTG", [3, 4], list("CACGTG")),
            (ent3, "c  CDEIII around its CCG", "CDEIII position", [13, 14, 15],
             [str(p) for p in range(10, 19)]))):
        ax = fig.add_subplot(grid[1, k])
        pos = sorted(ent["position"].unique())
        m = ent.groupby("position")["entropy"].mean().reindex(pos)
        cols = [ORANGE if p in chosen else BLUE for p in pos]
        ax.bar(range(len(pos)), m.values, color=cols, width=0.7, alpha=0.85)
        # one dot per genus, so the spread is shown as it is
        rng = np.random.default_rng(1)
        for i, p in enumerate(pos):
            v = ent.loc[ent["position"] == p, "entropy"].values
            ax.plot(i + rng.uniform(-0.18, 0.18, len(v)), v, "o", color=INK, markersize=2,
                    alpha=0.55)
        ax.set_xticks(range(len(pos)))
        ax.set_xticklabels(ticks)
        ax.set_xlabel(label)
        ax.set_ylabel("entropy in a genus, bits")
        ax.set_ylim(0, None)
        ax.set_title(title, loc="left", fontsize=9.5)
        ax.grid(axis="y", color=GRID, linewidth=0.6)

    ax = fig.add_subplot(grid[1, 2])
    g = shares.groupby("genus")["share_cacgtg"].mean().sort_values()
    ax.barh(range(len(g)), g.values, color=BLUE, height=0.7)
    ax.set_yticks(range(len(g)))
    ax.set_yticklabels(g.index, fontsize=6.5, style="italic")
    ax.set_xlim(0, 1)
    ax.set_xlabel("share of CDEI that are CACGTG")
    ax.set_title("d  CACGTG share by genus", loc="left", fontsize=9.5)
    ax.grid(axis="x", color=GRID, linewidth=0.6)

    fig.suptitle("Fixed readers, drifting centromere DNA: the E-box centre and the CDEIII flanks "
                 "change, the readers and the CCG core do not", x=0.01, ha="left", fontsize=10.5)
    ensure_dir(path("figures"))
    out = path("figures", "figure6_cdei_readers")
    fig.savefig(out + ".png", dpi=300)
    fig.savefig(out + ".pdf", metadata={"CreationDate": None})
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="the CDEI and CDEIII readers and how their sites have drifted")
    ap.parse_args()
    started = time.time()
    rng = np.random.default_rng(RANDOM_SEED)

    labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")
    atlas_species = set(labels["species"].str.replace(" ", "_"))
    cen = pd.read_csv(path("data", "interim", "centromeres.tsv"), sep="\t")
    cen["genus"] = cen["Species"].str.split().str[0]

    print("")
    print("################## H1, the Cbf1 residues that read the E-box ##################")
    cons, n_species = cbf1_conservation(atlas_species)
    cons.to_csv(path("results", "cdei_cbf1_conservation.tsv"), sep="\t", index=False)
    readers = cons[cons["reads_ebox_base"]]
    print("  %d Cbf1 positions resolved, %d of them touch an E-box base: %s"
          % (len(cons), len(readers), ", ".join("%s%d" % (r.s_cerevisiae, r.position)
                                                for r in readers.itertuples())))
    h1 = test_h1(cons, rng)
    print("  species differing at a reader, mean %.2f, against %.2f for random positions, p = %.4f"
          % h1)

    print("")
    print("################## H2, which CDEI positions change ##################")
    cdei = cen["CDEI"].astype(str).str.upper()
    ok = cdei.str.fullmatch(r"[ACGT]{8}")
    ebox = {}
    for g, s in zip(cen.loc[ok, "genus"], cdei[ok]):
        ebox.setdefault(g, []).append(s[2:])
    ent1 = position_entropies(ebox, range(6))
    h2 = test_positions(ent1, [3, 4], ">", rng)
    print("  the two central positions vary more than the four outer ones in %d of %d genera, "
          "against %.1f expected, p = %.4f" % (h2[0], h2[3], h2[1], h2[2]))

    print("")
    print("################## H3, does CDEI composition follow the tree ##################")
    rows = []
    for sp, d in cen[ok].groupby("Species"):
        e = d["CDEI"].str.upper().str[2:]
        rows.append({"species": sp, "genus": sp.split()[0], "cdei": len(e),
                     "share_cacgtg": float((e == "CACGTG").mean()),
                     "share_cacatg": float((e == "CACATG").mean()),
                     "share_catgtg": float((e == "CATGTG").mean())})
    shares = pd.DataFrame(rows)
    shares.to_csv(path("results", "cdei_shares.tsv"), sep="\t", index=False)
    h3 = test_h3(shares, rng)
    print("  sister species differ in their CACGTG share by %.3f on average, against %.3f for "
          "random pairs, over %d pairs, p = %.4f" % (h3[0], h3[1], h3[3], h3[2]))

    print("")
    print("################## H4, the CCG core of CDEIII ##################")
    c3 = cen["CDEIII"].astype(str).str.upper()
    ok3 = c3.str.fullmatch(r"[ACGT]{26}")
    sites3 = {}
    for g, s in zip(cen.loc[ok3, "genus"], c3[ok3]):
        sites3.setdefault(g, []).append(s)
    ent3 = position_entropies(sites3, range(9, 18))
    h4 = test_positions(ent3, [13, 14, 15], "<", rng)
    print("  the CCG core varies less than its six neighbours in %d of %d genera, against %.1f "
          "expected, p = %.4f" % (h4[0], h4[3], h4[1], h4[2]))
    pd.concat([ent1.assign(site="CDEI E-box"), ent3.assign(site="CDEIII")]).to_csv(
        path("results", "cdei_entropy.tsv"), sep="\t", index=False)

    ps = np.array([h1[2], h2[2], h3[2], h4[2]])
    adj = holm(ps)
    tests = pd.DataFrame([
        {"test": "H1", "prediction": "the Cbf1 residues that touch E-box bases are more conserved than the rest of Cbf1",
         "statistic": "mean species differing at a reader", "observed": h1[0], "null_mean": h1[1]},
        {"test": "H2", "prediction": "CDEI changes at the two central E-box positions more than at the outer four",
         "statistic": "genera with higher central entropy, of %d" % h2[3], "observed": h2[0], "null_mean": h2[1]},
        {"test": "H3", "prediction": "the share of CACGTG among a species' CDEI follows the tree",
         "statistic": "mean difference between sister species, %d pairs" % h3[3], "observed": h3[0], "null_mean": h3[1]},
        {"test": "H4", "prediction": "the CCG core of CDEIII changes less than its six neighbours",
         "statistic": "genera with lower core entropy, of %d" % h4[3], "observed": h4[0], "null_mean": h4[1]},
    ])
    tests["p"] = ps
    tests["p_holm"] = adj
    tests["holds"] = adj < 0.05
    tests.to_csv(path("results", "cdei_tests.tsv"), sep="\t", index=False)
    print("")
    for r in tests.itertuples():
        print("  %s  p %.4f, after Holm %.4f, %s" % (r.test, r.p, r.p_holm, "holds" if r.holds else "does not hold"))
    draw(cons, ent1, ent3, shares)
    print("  written to results/cdei_tests.tsv and figures/figure6_cdei_readers.png")
    log_resources("10_cdei_readers", started)


if __name__ == "__main__":
    main()
