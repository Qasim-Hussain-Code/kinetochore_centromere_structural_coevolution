#!/usr/bin/env python3
# compares our orthologues, tree, labels and aBSREL results with the paper's

import argparse
import glob
import json
import os
import re
import time

import numpy as np
import pandas as pd

from lib_kcsc import (
    ancestral_lengths,
    auroc,
    bootstrap_ci,
    log_resources,
    path,
    read_fasta,
    read_tree_newick,
    root_newick,
)

LENGTH_JUMP = 8.0
PAPER_OUTGROUP = ("wickerhamomycesanomalus", "yarrowialipolytica", "candidaalbicans",
                  "pichiakudriavzevii")
GENES = ["CBF1", "NDC10", "CEP3", "CSE4", "MIF2"]


def norm(name):
    return re.sub(r"[^a-z0-9]", "", name.lower())


def figshare(name):
    return path("data", "raw", "figshare", name)


# their Yueomyces_spHY-2023a is GCA_030179955.1, Y. silvicola in NCBI and the atlas
PAPER_ALIASES = {"yueomycessphy2023a": "yueomycessilvicola"}


def load_both_trees(labels):
    import dendropy

    key_of = {norm(s): s.replace(" ", "_") for s in labels["species"]}
    rooted = path("data", "interim", "paper_tree_rooted.treefile")
    root_newick(figshare("paper_species_tree.contree"), rooted,
                lambda n: norm(n) in PAPER_OUTGROUP)

    trees = {}
    for side, f in (("ours", path("results", "species_tree.treefile")), ("paper", rooted)):
        t = dendropy.Tree.get(path=f, schema="newick", preserve_underscores=True)
        for tx in t.taxon_namespace:
            tx.label = key_of.get(norm(tx.label), tx.label)
        trees[side] = t.as_string(schema="newick", suppress_rooting=True)
    return trees, key_of


def splits(tree, keep):
    out = set()
    for node in tree.internal_nodes():
        below = frozenset(l.taxon.label for l in node.leaf_iter()) & keep
        if 1 < len(below) < len(keep) - 1:
            other = keep - below
            out.add(min(below, other, key=lambda s: (len(s), sorted(s))))
    return out


def compare_trees(trees, labels, summary):
    import dendropy

    print("")
    print("################## our species tree against theirs ##################")
    # read as rooted, or dendropy folds the root away
    ours = dendropy.Tree.get(data=trees["ours"], schema="newick", preserve_underscores=True,
                             rooting="force-rooted")
    theirs = dendropy.Tree.get(data=trees["paper"], schema="newick", preserve_underscores=True,
                               rooting="force-rooted")
    labelled = {s.replace(" ", "_") for s in labels["species"]}
    keep = frozenset(labelled & {t.label for t in ours.taxon_namespace}
                     & {t.label for t in theirs.taxon_namespace})
    for t in (ours, theirs):
        t.retain_taxa_with_labels(keep)
        t.encode_bipartitions()
    s_ours, s_theirs = splits(ours, keep), splits(theirs, keep)
    shared = len(s_ours & s_theirs)
    print("  %d labelled species are in both trees" % len(keep))
    print("  %d of our %d splits are in theirs, Robinson-Foulds distance %d"
          % (shared, len(s_ours), len(s_ours ^ s_theirs)))
    summary += [
        {"measure": "labelled species in both trees", "value": len(keep)},
        {"measure": "splits in our tree", "value": len(s_ours)},
        {"measure": "splits in both trees", "value": shared},
        {"measure": "Robinson-Foulds distance", "value": len(s_ours ^ s_theirs)},
    ]

    rows = []
    genus_of = {}
    for s in keep:
        genus_of.setdefault(s.split("_")[0], set()).add(s)
    for genus, members in sorted(genus_of.items()):
        if len(members) < 2:
            continue
        row = {"genus": genus, "species_in_both_trees": len(members)}
        for side, t in (("ours", ours), ("paper", theirs)):
            mrca = t.mrca(taxon_labels=sorted(members))
            row["one_clade_%s" % side] = len(mrca.leaf_nodes()) == len(members)
        rows.append(row)
    g = pd.DataFrame(rows)
    g.to_csv(path("results", "genus_monophyly.tsv"), sep="\t", index=False)
    for side in ("ours", "paper"):
        split_up = g.loc[~g["one_clade_%s" % side], "genus"].tolist()
        print("  genera that are not one clade in %s tree: %s"
              % ("our" if side == "ours" else "their", ", ".join(split_up) or "none"))
        summary.append({"measure": "genera not one clade, %s tree" % side,
                        "value": len(split_up), "note": ", ".join(split_up)})

    for sp in ("Oligophagozyma_castellii", "Jamesozyma_rosinii"):
        for side, t in (("ours", ours), ("paper", theirs)):
            node = t.find_node_with_taxon_label(sp)
            if node is None:
                continue
            sisters = sorted(leaf.taxon.label for leaf in node.parent_node.leaf_iter()
                             if leaf is not node)
            shown = ", ".join(sisters[:4]) + (" and %d more" % (len(sisters) - 4)
                                              if len(sisters) > 4 else "")
            support = node.parent_node.label
            print("  %-26s %-5s next to %s%s"
                  % (sp, side, shown, ", support %s" % support if support else ""))
            summary.append({"measure": "%s sister, %s tree" % (sp.replace("_", " "), side),
                            "value": len(sisters), "note": shown})
    return keep


def labels_on_paper_tree(trees, labels, summary):
    print("")
    print("################## the labels again, on their tree ##################")
    tmp = path("data", "interim", "paper_tree_renamed.treefile")
    with open(tmp, "w") as fh:
        fh.write(trees["paper"])
    tree = read_tree_newick(tmp)
    key = [s.replace(" ", "_") for s in labels["species"]]
    whole, genus_root = ancestral_lengths(tree, dict(zip(key, labels["cdeii_median"])))

    anc = pd.Series([genus_root.get(k, whole.get(k, np.nan)) for k in key], index=labels.index)
    anc = anc.fillna(labels.groupby("genus")["cdeii_median"].transform("median"))
    bimodal = labels["label_class"] == "bimodal"
    shifted = (labels["cdeii_median"] - anc).abs() >= LENGTH_JUMP
    out = labels[["species", "genus", "cdeii_median", "ancestral_median", "label_class",
                  "transition_state"]].copy()
    out["ancestral_median_paper_tree"] = anc.values
    out["label_class_paper_tree"] = np.where(bimodal, "bimodal",
                                             np.where(shifted, "transitioned", "ancestral"))
    out["transition_state_paper_tree"] = (out["label_class_paper_tree"] != "ancestral").astype(int)
    out.to_csv(path("results", "labels_on_paper_tree.tsv"), sep="\t", index=False)

    moved = out[out["transition_state"] != out["transition_state_paper_tree"]]
    print("  %d positive on our tree, %d on theirs, %d species change label"
          % (int(out["transition_state"].sum()), int(out["transition_state_paper_tree"].sum()),
             len(moved)))
    for r in moved.itertuples():
        print("    %-32s %3.0f bp, %s on ours (%.1f), %s on theirs (%.1f)"
              % (r.species, r.cdeii_median, r.label_class, r.ancestral_median,
                 r.label_class_paper_tree, r.ancestral_median_paper_tree))
    summary += [
        {"measure": "positive species, our tree", "value": int(out["transition_state"].sum())},
        {"measure": "positive species, their tree",
         "value": int(out["transition_state_paper_tree"].sum())},
        {"measure": "species whose label changes", "value": len(moved),
         "note": ", ".join(moved["species"])},
    ]

    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    d = scores[["species", "frozen_score", "frozen_call", "split"]].merge(
        out[["species", "transition_state_paper_tree"]], on="species")
    disc = d[d["split"] == "discovery"]
    held = d[d["split"] == "held_out_budding_yeast"]
    y = held["transition_state_paper_tree"].values
    a = auroc(y, held["frozen_score"].values)
    lo, hi = bootstrap_ci(y, held["frozen_score"].values, held["frozen_call"].values)["auroc"]
    print("  discovery clade positives on their tree: %d of %d"
          % (int(disc["transition_state_paper_tree"].sum()), len(disc)))
    print("  frozen scores against those labels: AUROC %.3f [%.3f, %.3f], %d of %d positive"
          % (a, lo, hi, int(y.sum()), len(y)))
    summary += [
        {"measure": "discovery positives, their tree",
         "value": int(disc["transition_state_paper_tree"].sum())},
        {"measure": "held out positives, their tree", "value": int(y.sum())},
        {"measure": "transfer AUROC, labels from their tree", "value": round(a, 4),
         "note": "95 per cent interval %.3f to %.3f" % (lo, hi)},
    ]


def identity_with(ours, theirs):
    from Bio import Align
    from Bio.Align import substitution_matrices

    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aln = aligner.align(ours, theirs)[0]
    same = cols = 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for i, j in zip(range(a0, a1), range(b0, b1)):
            cols += 1
            same += ours[i] == theirs[j]
    return same / max(cols, 1), cols / max(len(theirs), 1)


def compare_orthologues(labels, summary):
    print("")
    print("################## our five proteins against theirs ##################")
    shown_as = {norm(s): s for s in labels["species"]}
    rows = []
    for gene in GENES:
        f = figshare("paper_proteins_%s.fasta" % gene)
        mine_file = path("data", "interim", "orthologs", "%s.faa" % gene)
        if not os.path.exists(f) or not os.path.exists(mine_file):
            continue
        theirs = {}
        for name, seq in read_fasta(f).items():
            seq = seq.replace("-", "")
            if not seq:
                continue
            key = norm(re.sub(r"_(2|Fragment)$", "", name))
            key = PAPER_ALIASES.get(key, key)
            theirs.setdefault(key, []).append((seq, name.endswith("_Fragment")))
        mine = {norm(k): v for k, v in read_fasta(mine_file).items()}
        for sp in labels["species"]:
            k = norm(sp)
            here, there = mine.get(k), theirs.get(k, [])
            rec = {"gene": gene, "species": shown_as.get(k, sp), "found_here": here is not None,
                   "found_there": bool(there), "copies_there": len(there),
                   "fragment_there": any(fr for _s, fr in there),
                   "length_here": len(here) if here else np.nan,
                   "length_there": max(len(s) for s, _fr in there) if there else np.nan,
                   "identity": np.nan, "coverage_of_theirs": np.nan}
            if here and there:
                best = max((identity_with(here, s) for s, _fr in there), key=lambda t: t)
                rec["identity"], rec["coverage_of_theirs"] = best
            rows.append(rec)
        g = [r for r in rows if r["gene"] == gene]
        both = [r for r in g if r["found_here"] and r["found_there"]]
        only_there = [r["species"] for r in g if r["found_there"] and not r["found_here"]]
        print("  %-6s of %d labelled species, found in both %d, only here %d, only there %d,"
              " identity median %.3f"
              % (gene, len(g), len(both), sum(r["found_here"] and not r["found_there"] for r in g),
                 len(only_there), float(np.median([r["identity"] for r in both])) if both else np.nan))
        if only_there:
            print("         only in theirs: %s" % ", ".join(only_there))
        summary += [
            {"measure": "%s found in both, labelled species" % gene, "value": len(both)},
            {"measure": "%s found only here" % gene,
             "value": sum(r["found_here"] and not r["found_there"] for r in g)},
            {"measure": "%s found only in theirs" % gene, "value": len(only_there),
             "note": ", ".join(only_there)},
            {"measure": "%s identity where both found, median" % gene,
             "value": round(float(np.median([r["identity"] for r in both])), 4) if both else np.nan,
             "note": "%d of %d at 0.99 or more"
                     % (sum(r["identity"] >= 0.99 for r in both), len(both))},
        ]
    if rows:
        pd.DataFrame(rows).to_csv(path("results", "orthologs_vs_paper.tsv"), sep="\t",
                                  index=False)

    recovered = []
    for gene in GENES:
        f = path("data", "interim", "recovered", "%s.faa" % gene)
        theirs_file = figshare("paper_proteins_%s.fasta" % gene)
        if not os.path.exists(f) or not os.path.exists(theirs_file):
            continue
        theirs = {}
        for name, seq in read_fasta(theirs_file).items():
            key = norm(re.sub(r"_(2|Fragment)$", "", name))
            if seq.replace("-", ""):
                theirs.setdefault(PAPER_ALIASES.get(key, key), []).append(seq.replace("-", ""))
        for name, seq in read_fasta(f).items():
            there = theirs.get(norm(name), [])
            ident, cover = max((identity_with(seq, t) for t in there), default=(np.nan, np.nan))
            recovered.append({"gene": gene, "species": shown_as.get(norm(name), name),
                              "length_here": len(seq),
                              "length_there": max((len(t) for t in there), default=np.nan),
                              "identity": ident, "coverage_of_theirs": cover})
    if recovered:
        r = pd.DataFrame(recovered)
        r.to_csv(path("results", "recovered_vs_paper.tsv"), sep="\t", index=False)
        print("  the second search recovered %d proteins, identity with theirs: %s"
              % (len(r), ", ".join("%s %s %.3f" % (x.gene, x.species, x.identity)
                                   for x in r.itertuples())))
        summary.append({"measure": "proteins recovered by the second search", "value": len(r),
                        "note": "%d of them at 0.99 identity or more with theirs"
                                % int((r["identity"] >= 0.99).sum())})


def hyphy_tree(newick):
    import dendropy
    if not newick.rstrip().endswith(";"):
        newick = newick.rstrip() + ";"
    return dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True)


def corrected_p_by_side(result, clade):
    t = hyphy_tree(result["input"]["trees"]["0"])
    tested = result["branch attributes"]["0"]
    out = {}
    for node in t.postorder_node_iter():
        if node is t.seed_node:
            continue
        name = node.taxon.label if node.is_leaf() else node.label
        if name not in tested:
            continue
        below = frozenset(norm(leaf.taxon.label) for leaf in node.leaf_iter()) & clade
        if not below or below == clade:
            continue
        side = min(below, clade - below, key=lambda s: (len(s), sorted(s)))
        out[side] = tested[name].get("Corrected P-value")
    return out


def compare_selection(labels, summary):
    print("")
    print("################## our aBSREL branches against theirs ##################")
    shown_as = {norm(s): s for s in labels["species"]}
    rows = []
    for gene in GENES:
        f = figshare("paper_absrel_%s.json" % gene)
        mine_json = path("results", "selection", "%s_absrel.json" % gene)
        if not os.path.exists(f) or not os.path.exists(mine_json):
            continue
        paper = json.load(open(f))
        mine = json.load(open(mine_json))
        leaves = [frozenset(norm(leaf.taxon.label)
                            for leaf in hyphy_tree(r["input"]["trees"]["0"]).leaf_node_iter())
                  for r in (paper, mine)]
        clade = leaves[0] & leaves[1]
        p_by_side = corrected_p_by_side(paper, clade)
        m_by_side = corrected_p_by_side(mine, clade)
        checks = []
        for f in sorted(glob.glob(path("data", "interim", "selection", "thread_check",
                                       "%s_cpu*.json" % gene))):
            checks.append(corrected_p_by_side(json.load(open(f)), clade))
        for side in sorted(set(p_by_side) | set(m_by_side), key=lambda s: (len(s), sorted(s))):
            pp, mp = p_by_side.get(side), m_by_side.get(side)
            every = [v for v in [mp] + [c.get(side) for c in checks] if v is not None]
            rows.append({
                "gene": gene,
                "branch": ", ".join(sorted(shown_as.get(n, n) for n in side)),
                "corrected_p_ours": mp, "corrected_p_paper": pp,
                "significant_ours": mp is not None and mp < 0.05,
                "significant_paper": pp is not None and pp < 0.05,
                "fits_ours": len(every),
                "lowest_p_ours": min(every) if every else None,
                "highest_p_ours": max(every) if every else None,
                "significant_in_fits_ours": sum(v < 0.05 for v in every),
            })
        rows_g = [r for r in rows if r["gene"] == gene]
        both = sum(1 for r in rows_g if r["significant_ours"] and r["significant_paper"])
        print("  %-6s %d codons here against %d in theirs, significant branches: %d here, %d "
              "there, %d in both"
              % (gene, mine["input"]["number of sites"], paper["input"]["number of sites"],
                 sum(r["significant_ours"] for r in rows_g),
                 sum(r["significant_paper"] for r in rows_g), both))
    if not rows:
        print("  no selection results to compare, run step 02 and step 01 first")
        return
    d = pd.DataFrame(rows)
    d.to_csv(path("results", "selection_vs_paper.tsv"), sep="\t", index=False)

    def shown(p):
        return "%.2g" % p if p == p else "no such branch"

    for r in d[d["significant_ours"] | d["significant_paper"]
               | (d["significant_in_fits_ours"] > 0)].itertuples():
        spread = ""
        if r.fits_ours > 1:
            spread = " (%s to %s over %d fits, below 0.05 in %d)" % (
                shown(r.lowest_p_ours), shown(r.highest_p_ours), r.fits_ours,
                r.significant_in_fits_ours)
        print("    %-6s %-52s here %s%s, there %s"
              % (r.gene, r.branch[:52], shown(r.corrected_p_ours), spread,
                 shown(r.corrected_p_paper)))
    summary += [
        {"measure": "aBSREL branches significant in every one of our fits",
         "value": int(((d["significant_in_fits_ours"] == d["fits_ours"])
                       & (d["fits_ours"] > 0)).sum())},
        {"measure": "significant aBSREL branches, ours", "value": int(d["significant_ours"].sum())},
        {"measure": "significant aBSREL branches, paper",
         "value": int(d["significant_paper"].sum())},
        {"measure": "significant in both",
         "value": int((d["significant_ours"] & d["significant_paper"]).sum())},
    ]


def paper_significant_branches(labels, summary):
    shown_as = {norm(s): s for s in labels["species"]}
    rows = []
    for f in sorted(os.listdir(figshare(""))):
        if not (f.startswith("paper_absrel_") and f.endswith(".json")):
            continue
        result = json.load(open(figshare(f)))
        protein = f[len("paper_absrel_"):-len(".json")].replace("other_", "")
        t = hyphy_tree(result["input"]["trees"]["0"])
        tested = result["branch attributes"]["0"]
        for node in t.postorder_node_iter():
            if node is t.seed_node:
                continue
            name = node.taxon.label if node.is_leaf() else node.label
            p = tested.get(name, {}).get("Corrected P-value")
            if p is None or p >= 0.05:
                continue
            below = sorted(shown_as.get(norm(leaf.taxon.label), leaf.taxon.label)
                           for leaf in node.leaf_iter())
            rows.append({"protein_in_their_files": protein, "branch": ", ".join(below),
                         "corrected_p": p})
    if not rows:
        return
    d = pd.DataFrame(rows).sort_values(["corrected_p"])
    d.to_csv(path("results", "paper_absrel_significant.tsv"), sep="\t", index=False)
    print("")
    print("  every branch their %d deposited aBSREL runs call significant:"
          % len([f for f in os.listdir(figshare("")) if f.startswith("paper_absrel_")]))
    for r in d.itertuples():
        print("    %-7s %-52s %.2g" % (r.protein_in_their_files, r.branch[:52], r.corrected_p))
    summary.append({"measure": "significant aBSREL branches in all their deposited runs",
                    "value": len(d), "note": ", ".join("%.2g" % p for p in d["corrected_p"])})


def main():
    ap = argparse.ArgumentParser(description="compare our tree, labels and selection tests "
                                             "with what Helsen et al. published")
    ap.parse_args()
    started = time.time()
    if not os.path.exists(figshare("paper_species_tree.contree")):
        raise SystemExit("data/raw/figshare is empty, run step 01 first")

    labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")
    summary = []
    trees, _ = load_both_trees(labels)
    compare_trees(trees, labels, summary)
    labels_on_paper_tree(trees, labels, summary)
    compare_orthologues(labels, summary)
    compare_selection(labels, summary)
    paper_significant_branches(labels, summary)

    pd.DataFrame(summary).to_csv(path("results", "comparison_with_paper.tsv"), sep="\t",
                                 index=False)
    print("")
    print("  written to results/comparison_with_paper.tsv and the tables it names")
    log_resources("07_compare_with_paper", started)


if __name__ == "__main__":
    main()
