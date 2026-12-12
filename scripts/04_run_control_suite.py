#!/usr/bin/env python3
# runs the controls the benchmark stands or falls on, about 20 s on our laptop
#
# the frozen model is only interesting if it survives all of these
#   1  does it work at all on clades it was never fitted on
#   2  label permutation, 1000 plain shuffles, 1000 sister clade swaps on the tree and
#      1000 shuffles kept inside each genus
#   3  1000 random surface patches of the same size, and canonical H3 for comparison
#   4  a plain model built from divergence alone, protein length and GC content
#   5  a leakage audit, one part phylogenetic and one part assembly quality
#
# nothing here refits the frozen model, it is loaded from models/frozen_signature.json
# the one model fitted in this script is the plain baseline of control 4, and it is
# fitted on the same discovery clade and frozen the same way
#
# usage:
#   python scripts/04_run_control_suite.py
#   python scripts/04_run_control_suite.py --permutations 1000 --patches 1000

import argparse
import json
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import (
    BOOTSTRAPS,
    RADICAL_CUTOFF,
    RANDOM_SEED,
    auroc,
    bootstrap_ci,
    TARGETS,
    commonest,
    ensure_dir,
    genus_bootstrap_ci,
    grantham,
    log_resources,
    nei_gojobori,
    path,
    mcc,
    patristic_to,
    pr_auc,
    read_fasta,
    read_tree_newick,
    rotated_tip_order,
    tip_names,
)

DISCOVERY_GENUS = "Jamesozyma"
OUTGROUPS = {"Wickerhamomyces anomalus", "Candida albicans", "Pichia kudriavzevii",
             "Yarrowia lipolytica"}
H3_GENES = ("HHT1", "HHT2")
# the species the controls are measured on. a held out species that lacks one of the
# interface proteins is marked missing_protein in step 03 and left out
TRANSFER_SPLITS = ("held_out_budding_yeast", "cross_clade")
# the labels the frozen model was fitted on. J. spencerorum came out ancestral once the
# species tree was rebuilt, but the structural model is never refitted, so the baseline
# is fitted on the same labels or the two would not be compared on the same footing
FROZEN_TRAINING_POSITIVES = ("Jamesozyma jinghongensis", "Jamesozyma spencerorum")
MIN_RSA = 0.20
# how many similarly exposed pool residues a drawn residue is chosen from
RSA_NEIGHBOURS = 10
# a connected patch is kept when its mean exposure is this close to the interface's
PATCH_RSA_TOLERANCE = 0.05
PATCH_TRIES = 200


def describe(name, y, score, pred, rows, extra=""):
    a, p, m = auroc(y, score), pr_auc(y, score), mcc(y, pred)
    ci = bootstrap_ci(y, score, pred)
    rows.append({
        "analysis": name, "n_species": len(y), "n_positive": int(np.sum(y)),
        "auroc": a, "auroc_lo": ci.get("auroc", (np.nan, np.nan))[0],
        "auroc_hi": ci.get("auroc", (np.nan, np.nan))[1],
        "pr_auc": p, "pr_auc_lo": ci.get("pr_auc", (np.nan, np.nan))[0],
        "pr_auc_hi": ci.get("pr_auc", (np.nan, np.nan))[1],
        "mcc": m, "mcc_lo": ci.get("mcc", (np.nan, np.nan))[0],
        "mcc_hi": ci.get("mcc", (np.nan, np.nan))[1],
        "note": extra,
    })
    lo, hi = ci.get("auroc", (np.nan, np.nan))
    print("  %-38s n=%3d pos=%2d  AUROC %.3f [%.3f, %.3f]  MCC %+.3f"
          % (name, len(y), int(np.sum(y)), a, lo, hi, m))
    return a, m, (lo, hi)


################## control 1, does the frozen model transfer ##################
def split_of(species, discovery):
    if species in discovery:
        return "discovery"
    if species in OUTGROUPS or species.startswith("Hanseniaspora") or species.startswith("Mucor") \
            or species.startswith("Ellisomyces"):
        return "cross_clade"
    return "held_out_budding_yeast"


def youden(y, scores):
    # the cut on the scores that gives the highest sensitivity plus specificity, unrounded
    best_t, best_j = 0.5, -1.0
    for t in np.unique(scores):
        pred = scores >= t
        sens = (pred & (y == 1)).sum() / max(1, (y == 1).sum())
        spec = (~pred & (y == 0)).sum() / max(1, (y == 0).sum())
        if sens + spec - 1 > best_j:
            best_j, best_t = sens + spec - 1, float(t)
    return best_t


def control_one(scores, frozen, rows):
    print("")
    print("################## control 1, transfer to clades it never saw ##################")
    discovery = set(frozen["discovery_species"])
    d = scores.copy()
    d["split"] = [split_of(s, discovery) for s in d["species"]]
    lacking = d["proteins_missing"].fillna("").ne("") & (d["split"] != "discovery") \
        if "proteins_missing" in d.columns else pd.Series(False, index=d.index)
    if lacking.any():
        # what the score would have been with the features pooled over the proteins that
        # are left, kept in the table so the change can be seen, never used for a verdict
        held_all = d[d["split"].isin(TRANSFER_SPLITS)]
        describe("control1 held_out_budding_yeast, missing proteins pooled",
                 held_all["transition_state"].values, held_all["frozen_score"].values,
                 held_all["frozen_call"].values, rows,
                 "the %d held out species that lack an interface protein included"
                 % int(lacking.sum()))
        d.loc[lacking, "split"] = "missing_protein"
        for r in d[lacking].itertuples():
            print("  %-34s not scored, no %s" % (r.species, r.proteins_missing))
    out = {}
    for name in ("discovery", "held_out_budding_yeast", "cross_clade"):
        g = d[d["split"] == name]
        if len(g) == 0 or g["transition_state"].nunique() < 2:
            print("  %-38s n=%3d, only one class present, no measure possible"
                  % (name, len(g)))
            continue
        out[name] = describe("control1 " + name, g["transition_state"].values,
                             g["frozen_score"].values, g["frozen_call"].values, rows)

    # two things the bootstrap above does not show, both reported next to it
    # the frozen threshold was picked from scores rounded to four places, which skipped the
    # best cut, so the calls are also made at the threshold the unrounded scores give
    # and the species of one genus share their history, so the interval is also drawn
    # by resampling whole genera
    disc = d[d["split"] == "discovery"]
    held = d[d["split"] == "held_out_budding_yeast"]
    if len(held) and held["transition_state"].nunique() > 1:
        # on the labels the model was fitted with, as the frozen threshold was
        t = youden(disc["species"].isin(FROZEN_TRAINING_POSITIVES).astype(int).values,
                   disc["frozen_score"].values)
        y = held["transition_state"].values
        m_fixed = mcc(y, (held["frozen_score"].values >= t).astype(int))
        lo, hi = genus_bootstrap_ci(y, held["frozen_score"].values, held["genus"].values)
        print("  threshold from unrounded scores %.4f against %.4f frozen, held out MCC %+.3f"
              % (t, frozen["threshold"], m_fixed))
        print("  resampling whole genera instead of species, AUROC interval %.3f to %.3f"
              % (lo, hi))
        rows.append({"analysis": "control1 held_out_budding_yeast, genera resampled",
                     "n_species": len(y), "n_positive": int(y.sum()),
                     "auroc": auroc(y, held["frozen_score"].values), "auroc_lo": lo,
                     "auroc_hi": hi, "pr_auc": np.nan, "pr_auc_lo": np.nan, "pr_auc_hi": np.nan,
                     "mcc": m_fixed, "mcc_lo": np.nan, "mcc_hi": np.nan,
                     "note": "%d genera drawn with replacement, MCC at the unrounded Youden "
                             "threshold %.4f, the frozen file holds %.4f"
                             % (held["genus"].nunique(), t, frozen["threshold"])})
    transfer = d[d["split"].isin(TRANSFER_SPLITS)]
    if transfer["transition_state"].nunique() > 1:
        out["transfer"] = describe("control1 all transfer species",
                                   transfer["transition_state"].values,
                                   transfer["frozen_score"].values,
                                   transfer["frozen_call"].values, rows)
    return d, out


################## control 2, label permutation ##################
def control_two(d, n_perm, rows):
    print("")
    print("################## control 2, label permutation ##################")
    transfer = d[d["split"].isin(TRANSFER_SPLITS)].reset_index(drop=True)
    y = transfer["transition_state"].values
    s = transfer["frozen_score"].values
    calls = transfer["frozen_call"].values
    rng = np.random.default_rng(RANDOM_SEED)

    def measure(yy):
        return auroc(yy, s), pr_auc(yy, s), mcc(yy, calls)

    observed = measure(y)
    nulls = {}

    nulls["naive tip shuffle"] = [measure(rng.permutation(y)) for _ in range(n_perm)]

    # the null the plan asks for, labels moved only between sister clades
    # the tree is spun at random, every inner node putting its two sides in a random order,
    # and the labels go back onto the tips in their old order. a run of positive sister
    # species stays a run, it only lands on another clade, so the clustering of the real
    # labels on the tree is kept
    tree = read_tree_newick(path("results", "species_tree.treefile"))
    tip = [sp.replace(" ", "_") for sp in transfer["species"]]
    on_tree = set(tip_names(tree)) & set(tip)
    order = [t for t in tip_names(tree) if t in on_tree]
    label_of = dict(zip(tip, y))
    in_order = [label_of[t] for t in order]
    where = {t: i for i, t in enumerate(tip)}
    sister = []
    for _ in range(n_perm):
        yy = y.copy()
        spun = [t for t in rotated_tip_order(tree, rng) if t in on_tree]
        for t, lab in zip(spun, in_order):
            yy[where[t]] = lab
        sister.append(measure(yy))
    nulls["sister clade swap"] = sister
    if len(on_tree) < len(tip):
        print("  %d held out species are not on the tree and keep their own label in that null"
              % (len(tip) - len(on_tree)))

    # a third null, labels moved only inside each genus
    # only a few held out genera hold both a positive and a negative species, so this null
    # barely moves the labels and its p value sits near one half whatever the scores are
    genus = transfer["genus"].values
    groups = {g: np.where(genus == g)[0] for g in np.unique(genus)}
    within = []
    for _ in range(n_perm):
        yy = y.copy()
        for g, idx in groups.items():
            if len(idx) > 1:
                yy[idx] = rng.permutation(y[idx])
        within.append(measure(yy))
    nulls["shuffle inside each genus"] = within
    mixed = sum(1 for idx in groups.values() if len(set(y[idx])) > 1)
    print("  %d of %d held out genera hold both a positive and a negative species"
          % (mixed, len(groups)))

    # the individual draws are kept so that the figures can show the whole null, not a summary
    keep = []
    for name, null in nulls.items():
        for a, p, m in null:
            if a == a:
                keep.append({"null_type": name, "auroc": a, "pr_auc": p, "mcc": m})
    pd.DataFrame(keep).to_csv(path("results", "null_permutation_draws.tsv"),
                              sep="\t", index=False)

    res = []
    for name, null in nulls.items():
        null = np.asarray([v for v in null if v[0] == v[0]])
        ps = [(1.0 + float((null[:, k] >= observed[k]).sum())) / (1.0 + len(null))
              for k in range(3)]
        res.append({"null": name, "permutations": len(null), "observed_auroc": observed[0],
                    "null_mean": float(null[:, 0].mean()),
                    "null_p95": float(np.percentile(null[:, 0], 95)),
                    "empirical_p": ps[0], "observed_pr_auc": observed[1], "pr_auc_p": ps[1],
                    "observed_mcc": observed[2], "mcc_p": ps[2]})
        print("  %-28s observed %.3f, null mean %.3f, 95th %.3f, p = %.4f (PR-AUC p %.4f, MCC p %.4f)"
              % (name, observed[0], null[:, 0].mean(), np.percentile(null[:, 0], 95), ps[0],
                 ps[1], ps[2]))
        rows.append({"analysis": "control2 %s" % name, "n_species": len(y),
                     "n_positive": int(y.sum()), "auroc": observed[0],
                     "auroc_lo": np.nan, "auroc_hi": np.nan, "pr_auc": np.nan,
                     "pr_auc_lo": np.nan, "pr_auc_hi": np.nan, "mcc": np.nan,
                     "mcc_lo": np.nan, "mcc_hi": np.nan,
                     "note": "null mean %.3f, empirical p %.4f over %d permutations"
                             % (null[:, 0].mean(), ps[0], len(null))})
    pd.DataFrame(res).to_csv(path("results", "control_permutation.tsv"), sep="\t", index=False)
    return res


################## control 3, random surface patches and H3 ##################
def alignment_matrix(gene):
    # the alignment as a plain character array, plus where each reference position sits
    faa = path("data", "interim", "alignments", "%s.aln.faa" % gene)
    if not os.path.exists(faa):
        return None
    aln = read_fasta(faa)
    if "Saccharomyces_cerevisiae" not in aln:
        return None
    names = sorted(aln)
    mat = np.array([list(aln[n]) for n in names])
    sc = aln["Saccharomyces_cerevisiae"]
    col_of_ref, ref_pos = {}, 0
    for col, ch in enumerate(sc):
        if ch != "-":
            ref_pos += 1
            col_of_ref[ref_pos] = col
    return {"names": [n.replace("_", " ") for n in names], "mat": mat, "col_of_ref": col_of_ref}


def radical_matrix(info):
    # a yes or no for every species and every column, is this a radical change
    # away from what the rest of its own genus carries
    # the ancestral residue is found exactly as step 03 finds it for the radical fraction
    # feature, gaps counted, so the real interface here scores what the frozen model saw
    names, mat = info["names"], info["mat"]
    genus = np.array([n.split()[0] for n in names])
    n_sp, n_col = mat.shape
    out = np.zeros((n_sp, n_col), dtype=bool)
    usable = np.zeros((n_sp, n_col), dtype=bool)
    cache = {}
    # who belongs to which genus, worked out once rather than for every column
    members = {}
    for i in range(n_sp):
        members.setdefault(genus[i], []).append(i)
    for col in range(n_col):
        column = [str(c) for c in mat[:, col]]
        if all(c == "-" for c in column):
            continue
        family = commonest(column)
        for i in range(n_sp):
            here = column[i]
            if here == "-":
                continue
            mates = [column[j] for j in members[genus[i]] if j != i]
            anc = commonest(mates) if len(mates) >= 2 else family
            if anc == "-":
                anc = family
            usable[i, col] = True
            if here != anc:
                key = (anc, here)
                if key not in cache:
                    cache[key] = grantham(anc, here) >= RADICAL_CUTOFF
                out[i, col] = cache[key]
    return out, usable


def patch_scores(genes_info, cols_per_gene, species_order):
    # the pooled fraction of radical changes over a given set of columns
    per_gene = []
    for gene, cols in cols_per_gene.items():
        info = genes_info.get(gene)
        if info is None or len(cols) == 0:
            continue
        rad, usable = info["radical"], info["usable"]
        sub_r = rad[:, cols]
        sub_u = usable[:, cols]
        denom = sub_u.sum(axis=1)
        frac = np.where(denom > 0, sub_r.sum(axis=1) / np.maximum(denom, 1), np.nan)
        s = pd.Series(frac, index=info["names"])
        per_gene.append(s.reindex(species_order))
    if not per_gene:
        return None
    return pd.concat(per_gene, axis=1).mean(axis=1, skipna=True).values


def patch_pools(sres, genes, interface_of, col_of_ref_of):
    # for each protein, the chain copy that holds the most DNA contacts, and on it the
    # exposed residues that do not touch DNA in any template and sit in the alignment
    pools = {}
    for gene in genes:
        g = sres[sres["gene"] == gene]
        counts = g[g["min_dna_distance"] <= 5.0].groupby(["pdb", "chain"])["ref_pos"].nunique()
        if not len(counts):
            continue
        pdb, chain = counts.idxmax()
        c = g[(g["pdb"] == pdb) & (g["chain"] == chain)]
        c = c[(c["rsa"] >= MIN_RSA) & ~c["ref_pos"].astype(int).isin(interface_of[gene])
              & c["ref_pos"].astype(int).isin(col_of_ref_of[gene])].drop_duplicates("ref_pos")
        pools[gene] = {"chain": "%s %s" % (pdb, chain),
                       "pos": c["ref_pos"].astype(int).values,
                       "xyz": c[["x", "y", "z"]].astype(float).values}
    return pools


def draw_connected(pool, size, target_rsa, rsa_of, rng):
    # a random exposed residue and its size - 1 nearest exposed neighbours
    # redrawn until the mean exposure is close to the interface's, or the closest of the
    # tries is taken
    if len(pool["pos"]) < size:
        return None, False
    best = None
    for _ in range(PATCH_TRIES):
        seed = int(rng.integers(len(pool["pos"])))
        dist = np.linalg.norm(pool["xyz"] - pool["xyz"][seed], axis=1)
        take = pool["pos"][np.argsort(dist, kind="mergesort")[:size]]
        gap = abs(float(np.nanmean([rsa_of.get(p, np.nan) for p in take])) - target_rsa)
        if best is None or gap < best[0]:
            best = (gap, take)
        if gap <= PATCH_RSA_TOLERANCE:
            break
    return best[1], best[0] <= PATCH_RSA_TOLERANCE


def control_three(d, n_patches, rows):
    print("")
    print("################## control 3, random surface patches and H3 ##################")
    sres = pd.read_csv(path("data", "interim", "structure_residues.tsv"), sep="\t")
    transfer = d[d["split"].isin(TRANSFER_SPLITS)].reset_index(drop=True)
    # alignment_matrix turns every underscore in a name into a space, so the species names
    # go through the same change before they are looked up, or Arxiozyma sp. VP_05 is lost
    species_order = [s.replace("_", " ") for s in transfer["species"]]
    y = transfer["transition_state"].values

    genes_info = {}
    for gene in list(TARGETS) + list(H3_GENES):
        info = alignment_matrix(gene)
        if info is None:
            continue
        rad, usable = radical_matrix(info)
        info["radical"], info["usable"] = rad, usable
        genes_info[gene] = info
    print("  alignments ready for %s" % ", ".join(sorted(genes_info)))

    # the real interface, scored through exactly the same code as every random patch
    # a residue that touches DNA sits further out of the fold than an average surface
    # residue, so a patch drawn at random would be less exposed and the comparison would
    # be unfair. every drawn residue is therefore matched to a contacting residue of
    # similar exposure, picked from the ten closest in the pool
    real_cols, sizes, candidates, exposure = {}, {}, {}, {}
    for gene in TARGETS:
        if gene not in genes_info:
            continue
        g = sres[sres["gene"] == gene]
        col_of_ref = genes_info[gene]["col_of_ref"]
        rsa_of = g.groupby("ref_pos")["rsa"].mean()
        contact = sorted({int(p) for p in g.loc[g["min_dna_distance"] <= 5.0, "ref_pos"]})
        contact = [p for p in contact if p in col_of_ref]
        real_cols[gene] = [col_of_ref[p] for p in contact]
        sizes[gene] = len(contact)
        if not contact:
            continue
        # a residue that touches DNA in one template or chain and not in another is
        # still an interface residue, so it is kept out of the pool
        far = g[(g["min_dna_distance"] > 5.0) & (g["rsa"] >= MIN_RSA)
                & ~g["ref_pos"].astype(int).isin(contact)]
        pool = [int(p) for p in sorted({int(p) for p in far["ref_pos"]}) if p in col_of_ref]
        pool_rsa = np.array([rsa_of.get(p, np.nan) for p in pool], dtype=float)
        keep = ~np.isnan(pool_rsa)
        pool = [p for p, k in zip(pool, keep) if k]
        pool_rsa = pool_rsa[keep]
        # for each contacting residue, the pool residues closest to it in exposure
        per_residue = []
        for p in contact:
            target = rsa_of.get(p, np.nan)
            if np.isnan(target) or not len(pool):
                per_residue.append([col_of_ref[q] for q in pool])
                continue
            order = np.argsort(np.abs(pool_rsa - target))[:RSA_NEIGHBOURS]
            per_residue.append([col_of_ref[pool[i]] for i in order])
        candidates[gene] = per_residue
        exposure[gene] = {
            "interface_mean_rsa": float(np.nanmean([rsa_of.get(p, np.nan) for p in contact])),
            "pool_mean_rsa": float(np.nanmean(pool_rsa)) if len(pool_rsa) else np.nan,
            "pool_size": len(pool),
        }
    real = patch_scores(genes_info, real_cols, species_order)
    observed = auroc(y, real)
    total_real = sum(sizes.values())
    print("  the real interface is %d residues across %d proteins, AUROC %.3f"
          % (total_real, len(sizes), observed))
    for gene in sorted(sizes):
        e = exposure.get(gene, {})
        print("    %-6s %3d contacting residues at mean exposure %.2f, %4d to draw from at %.2f"
              % (gene, sizes[gene], e.get("interface_mean_rsa", float("nan")),
                 e.get("pool_size", 0), e.get("pool_mean_rsa", float("nan"))))

    rng = np.random.default_rng(RANDOM_SEED)
    null, drawn_rsa = [], []
    rsa_by_col = {}
    for gene in candidates:
        g = sres[sres["gene"] == gene]
        col_of_ref = genes_info[gene]["col_of_ref"]
        means = g.groupby("ref_pos")["rsa"].mean()
        for p, c in col_of_ref.items():
            if p in means.index:
                rsa_by_col[(gene, c)] = float(means.loc[p])
    for _ in range(n_patches):
        cols, these = {}, []
        for gene, per_residue in candidates.items():
            chosen = []
            used = set()
            for choices in per_residue:
                free = [c for c in choices if c not in used]
                if not free:
                    continue
                pick = int(rng.choice(free))
                used.add(pick)
                chosen.append(pick)
                if (gene, pick) in rsa_by_col:
                    these.append(rsa_by_col[(gene, pick)])
            if chosen:
                cols[gene] = chosen
        sc = patch_scores(genes_info, cols, species_order)
        if sc is not None:
            null.append(auroc(y, sc))
            if these:
                drawn_rsa.append(float(np.mean(these)))
    real_rsa = float(np.nanmean([e["interface_mean_rsa"] for e in exposure.values()])) \
        if exposure else float("nan")
    if drawn_rsa:
        print("  exposure check: the real interface averages %.3f, the drawn patches %.3f"
              % (real_rsa, float(np.mean(drawn_rsa))))
    null = np.asarray([v for v in null if v == v])
    p95 = float(np.percentile(null, 95)) if len(null) else np.nan
    p_emp = (1.0 + float((null >= observed).sum())) / (1.0 + len(null)) if len(null) else np.nan
    print("  %d scattered draws, null mean %.3f, 95th percentile %.3f, p = %.4f"
          % (len(null), null.mean() if len(null) else np.nan, p95, p_emp))

    # the null the plan describes, connected patches on the surface of each protein
    # the scattered draws above match exposure residue by residue but are spread over the
    # whole protein, these are one piece of surface each, as the real interface is
    interface_of = {gene: set() for gene in candidates}
    col_of_ref_of = {gene: genes_info[gene]["col_of_ref"] for gene in candidates}
    rsa_of_gene = {}
    for gene in candidates:
        g = sres[sres["gene"] == gene]
        interface_of[gene] = {int(p) for p in g.loc[g["min_dna_distance"] <= 5.0, "ref_pos"]}
        rsa_of_gene[gene] = g.groupby("ref_pos")["rsa"].mean().to_dict()
    pools = patch_pools(sres, list(candidates), interface_of, col_of_ref_of)
    for gene, pool in sorted(pools.items()):
        print("    %-6s patches drawn on %s, %d exposed residues to grow them from, %d per patch"
              % (gene, pool["chain"], len(pool["pos"]), sizes[gene]))
    rng_c = np.random.default_rng(RANDOM_SEED)
    connected, matched, tried = [], 0, 0
    matched_by = {gene: 0 for gene in pools}
    for _ in range(n_patches):
        cols = {}
        for gene, pool in pools.items():
            take, ok = draw_connected(pool, sizes[gene], exposure[gene]["interface_mean_rsa"],
                                      rsa_of_gene[gene], rng_c)
            if take is None:
                continue
            tried += 1
            matched += ok
            matched_by[gene] += ok
            cols[gene] = [col_of_ref_of[gene][p] for p in take]
        sc = patch_scores(genes_info, cols, species_order)
        if sc is not None:
            connected.append(auroc(y, sc))
    connected = np.asarray([v for v in connected if v == v])
    scattered = (null, p95, p_emp)
    null = connected
    p95 = float(np.percentile(null, 95)) if len(null) else np.nan
    p_emp = (1.0 + float((null >= observed).sum())) / (1.0 + len(null)) if len(null) else np.nan
    print("  %d connected patches, %d of %d drawn within %.2f of the interface's exposure"
          % (len(null), matched, tried, PATCH_RSA_TOLERANCE))
    for gene in sorted(matched_by):
        if matched_by[gene] < n_patches:
            # the closest of the tries is used for those, so exposure is matched as far as
            # that protein's surface allows
            print("    %-6s %d of %d patches within it, the rest are the closest of %d tries"
                  % (gene, matched_by[gene], n_patches, PATCH_TRIES))
    print("  null mean %.3f, 95th percentile %.3f, p = %.4f"
          % (null.mean() if len(null) else np.nan, p95, p_emp))
    pd.concat([pd.DataFrame({"null_type": "connected surface patch", "auroc": connected}),
               pd.DataFrame({"null_type": "scattered residues", "auroc": scattered[0]})]).to_csv(
        path("results", "null_patch_draws.tsv"), sep="\t", index=False)

    # the negative control protein, canonical H3, through the same code
    h3_auroc = np.nan
    h3_cols = {}
    for gene in H3_GENES:
        if gene not in genes_info:
            continue
        g = sres[sres["gene"] == gene]
        col_of_ref = genes_info[gene]["col_of_ref"]
        contact = sorted({int(p) for p in g.loc[g["min_dna_distance"] <= 5.0, "ref_pos"]})
        h3_cols[gene] = [col_of_ref[p] for p in contact if p in col_of_ref]
    if h3_cols:
        h3 = patch_scores(genes_info, h3_cols, species_order)
        if h3 is not None:
            h3_auroc = auroc(y, h3)
        print("  canonical H3 has %d DNA contacting residues, AUROC %.3f"
              % (sum(len(v) for v in h3_cols.values()), h3_auroc))

    pd.DataFrame([{
        "interface_residues": total_real, "observed_auroc": observed,
        "random_patches": len(null), "null_mean": float(null.mean()) if len(null) else np.nan,
        "null_p95": p95, "empirical_p": p_emp, "h3_auroc": h3_auroc,
        "patches_within_exposure_tolerance": "%d of %d" % (matched, tried),
        "scattered_null_mean": float(scattered[0].mean()) if len(scattered[0]) else np.nan,
        "scattered_null_p95": scattered[1], "scattered_empirical_p": scattered[2],
        "interface_mean_rsa": real_rsa,
        "scattered_mean_rsa": float(np.mean(drawn_rsa)) if drawn_rsa else np.nan,
        "beats_random_patches": bool(observed > p95) if p95 == p95 else False,
        "h3_below_interface": bool(h3_auroc < observed) if h3_auroc == h3_auroc else None,
        # the plan's rule: H3 must not clear the same 95th percentile the interface has to
        "h3_within_patch_null": bool(h3_auroc <= p95) if h3_auroc == h3_auroc else None,
    }]).to_csv(path("results", "control_random_modules.tsv"), sep="\t", index=False)
    rows.append({"analysis": "control3 real interface", "n_species": len(y),
                 "n_positive": int(y.sum()), "auroc": observed, "auroc_lo": np.nan,
                 "auroc_hi": np.nan, "pr_auc": np.nan, "pr_auc_lo": np.nan,
                 "pr_auc_hi": np.nan, "mcc": np.nan, "mcc_lo": np.nan, "mcc_hi": np.nan,
                 "note": "random patch 95th %.3f, p %.4f, H3 %.3f" % (p95, p_emp, h3_auroc)})
    return {"observed": observed, "p95": p95, "p": p_emp, "h3": h3_auroc}


################## control 4, the plain baseline ##################
def build_baseline_features(d):
    print("  building the plain features, divergence and composition only")
    feat = d[["species", "genus", "transition_state", "split"]].copy()
    # file names have underscores for spaces, and a few species names carry an underscore
    # of their own, so names are turned back through this table and not by a plain replace
    back = {s.replace(" ", "_"): s for s in feat["species"]}

    # how far each species sits from S. cerevisiae along the tree
    tree_file = path("results", "species_tree.treefile")
    dist = {}
    if os.path.exists(tree_file):
        tree = read_tree_newick(tree_file)
        dist = patristic_to(tree, "Saccharomyces_cerevisiae")
    feat["phylo_distance"] = [dist.get(s.replace(" ", "_"), np.nan) for s in feat["species"]]

    # dN/dS over the marker genes, which have nothing to do with the kinetochore
    cat = path("data", "interim", "alignments", "markers_concat.fna")
    gw = {}
    if os.path.exists(cat):
        aln = read_fasta(cat)
        ref = aln.get("Saccharomyces_cerevisiae")
        if ref:
            for name, seq in aln.items():
                pn, ps = nei_gojobori(seq, ref)
                gw[back.get(name, name)] = (pn / ps) if (ps and ps > 0 and pn == pn) else np.nan
    feat["genome_wide_dnds"] = [gw.get(s, np.nan) for s in feat["species"]]

    # the mean length of the five kinetochore proteins in that species
    lengths = {}
    for gene in TARGETS:
        f = path("data", "interim", "orthologs", "%s.faa" % gene)
        if not os.path.exists(f):
            continue
        for name, seq in read_fasta(f).items():
            lengths.setdefault(back.get(name, name), []).append(len(seq))
    feat["protein_length"] = [float(np.mean(lengths[s])) if s in lengths else np.nan
                              for s in feat["species"]]

    # the GC content of the genome, straight from the NCBI assembly record
    sp = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    rep = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    gc = sp.merge(rep, on="accession", how="left").set_index("species")["gc_percent"].to_dict()
    feat["genomic_gc"] = [gc.get(s, np.nan) for s in feat["species"]]
    # kept on disk so the later analyses use the same four numbers rather than rebuilding them
    feat.to_csv(path("results", "baseline_features.tsv"), sep="	", index=False)
    return feat


BASELINE_FEATURES = ["phylo_distance", "genome_wide_dnds", "protein_length", "genomic_gc"]


def control_four(d, frozen, rows):
    print("")
    print("################## control 4, a plain model with no structure in it ##################")
    from sklearn.linear_model import LogisticRegression

    feat = build_baseline_features(d)
    train = feat[feat["genus"] == DISCOVERY_GENUS]
    y_train = train["species"].isin(FROZEN_TRAINING_POSITIVES).astype(int).values

    # check that these really are the labels the frozen model was fitted on, by fitting the
    # structural model on them again and comparing the coefficients with the frozen ones
    disc = d[d["split"] == "discovery"].set_index("species").loc[train["species"]]
    Xs = disc[frozen["features"]].astype(float)
    Xs = Xs.fillna(Xs.mean())
    Zs = (Xs - Xs.mean()) / Xs.std(ddof=0).replace(0, 1.0)
    check = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                               random_state=RANDOM_SEED).fit(Zs, y_train)
    gap = max(abs(c - frozen["coefficients"][f]) for f, c in zip(frozen["features"], check.coef_[0]))
    if gap < 1e-6:
        print("  the frozen model was fitted with %s positive, and so is the baseline"
              % " and ".join(FROZEN_TRAINING_POSITIVES))
    else:
        print("  warning: these labels do not give back the frozen coefficients (off by %.3g)"
              % gap)

    X = train[BASELINE_FEATURES].astype(float)
    fill = X.mean()
    X = X.fillna(fill)
    mean, sd = X.mean(), X.std(ddof=0).replace(0, 1.0)
    model = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                               random_state=RANDOM_SEED)
    model.fit((X - mean) / sd, y_train)

    # this model is fitted again on every run, so it carries no date
    # and a run on the same data writes the same file
    base = {
        "features": BASELINE_FEATURES,
        "scaler_mean": {k: float(v) for k, v in mean.items()},
        "scaler_sd": {k: float(v) for k, v in sd.items()},
        "fill_values": {k: float(v) for k, v in fill.items()},
        "coefficients": {f: float(c) for f, c in zip(BASELINE_FEATURES, model.coef_[0])},
        "intercept": float(model.intercept_[0]),
        "training_positives": list(FROZEN_TRAINING_POSITIVES),
        "note": "fitted on the same discovery clade and the same labels as the structural model",
    }

    Xa = feat[BASELINE_FEATURES].astype(float).fillna(pd.Series(base["fill_values"]))
    Za = (Xa - pd.Series(base["scaler_mean"])) / pd.Series(base["scaler_sd"])
    lin = base["intercept"] + sum(Za[f] * base["coefficients"][f] for f in BASELINE_FEATURES)
    feat["baseline_score"] = 1.0 / (1.0 + np.exp(-lin))
    # the same kind of threshold the structural model has, Youden's J on the discovery clade
    is_disc = (feat["genus"] == DISCOVERY_GENUS).values
    base["threshold"] = youden(feat.loc[is_disc, "species"].isin(FROZEN_TRAINING_POSITIVES)
                               .astype(int).values,
                               feat.loc[is_disc, "baseline_score"].values)
    with open(path("models", "baseline_signature.json"), "w") as fh:
        json.dump(base, fh, indent=1)
    feat["baseline_call"] = (feat["baseline_score"] >= base["threshold"]).astype(int)

    merged = d.merge(feat[["species", "baseline_score", "baseline_call"]], on="species")
    transfer = merged[merged["split"].isin(TRANSFER_SPLITS)].reset_index(drop=True)
    y = transfer["transition_state"].values
    describe("control4 baseline on transfer species", y, transfer["baseline_score"].values,
             transfer["baseline_call"].values, rows)

    # the two models compared on the same resampled species, so the difference is paired
    rng = np.random.default_rng(RANDOM_SEED)
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    da, dm = [], []
    for _ in range(BOOTSTRAPS):
        take = np.concatenate([rng.choice(idx_pos, len(idx_pos), replace=True),
                               rng.choice(idx_neg, len(idx_neg), replace=True)])
        a1 = auroc(y[take], transfer["frozen_score"].values[take])
        a0 = auroc(y[take], transfer["baseline_score"].values[take])
        m1 = mcc(y[take], transfer["frozen_call"].values[take])
        m0 = mcc(y[take], transfer["baseline_call"].values[take])
        if a1 == a1 and a0 == a0:
            da.append(a1 - a0)
            dm.append(m1 - m0)
    da, dm = np.asarray(da), np.asarray(dm)
    d_auroc = auroc(y, transfer["frozen_score"].values) - auroc(y, transfer["baseline_score"].values)
    d_mcc = mcc(y, transfer["frozen_call"].values) - mcc(y, transfer["baseline_call"].values)
    ci_a = (float(np.percentile(da, 2.5)), float(np.percentile(da, 97.5)))
    ci_m = (float(np.percentile(dm, 2.5)), float(np.percentile(dm, 97.5)))
    # the plan asks for both intervals to clear zero in favour of the structural model
    adds_value = ci_a[0] > 0 and ci_m[0] > 0
    print("  delta AUROC %+.3f [%+.3f, %+.3f]" % (d_auroc, ci_a[0], ci_a[1]))
    print("  delta MCC   %+.3f [%+.3f, %+.3f]" % (d_mcc, ci_m[0], ci_m[1]))
    print("  the structural features add measurable value: %s" % ("yes" if adds_value else "no"))

    pd.DataFrame([{
        "delta_auroc": d_auroc, "delta_auroc_lo": ci_a[0], "delta_auroc_hi": ci_a[1],
        "delta_mcc": d_mcc, "delta_mcc_lo": ci_m[0], "delta_mcc_hi": ci_m[1],
        "structural_beats_baseline": bool(adds_value),
    }]).to_csv(path("results", "control_baseline.tsv"), sep="\t", index=False)
    rows.append({"analysis": "control4 delta against baseline", "n_species": len(y),
                 "n_positive": int(y.sum()), "auroc": d_auroc, "auroc_lo": ci_a[0],
                 "auroc_hi": ci_a[1], "pr_auc": np.nan, "pr_auc_lo": np.nan,
                 "pr_auc_hi": np.nan, "mcc": d_mcc, "mcc_lo": ci_m[0], "mcc_hi": ci_m[1],
                 "note": "paired difference, structural minus plain baseline"})
    return {"delta_auroc": d_auroc, "ci": ci_a, "ci_mcc": ci_m, "adds_value": adds_value,
            "features": feat}


################## control 5, the leakage audit ##################
def control_five(d, frozen, rows, n_splits=200):
    print("")
    print("################## control 5, the leakage audit ##################")
    from sklearn.linear_model import LogisticRegression

    features = frozen["features"]
    full = d[d["split"].isin(("discovery",) + TRANSFER_SPLITS)]
    full = full.dropna(subset=["transition_state"]).reset_index(drop=True)

    # part one, what a careless random split would have told us
    # the discovery clade has seven species, so each random training set gets seven too
    rng = np.random.default_rng(RANDOM_SEED)
    k = len(frozen["discovery_species"])
    naive_aurocs = []
    X_all = full[features].astype(float).fillna(pd.Series(frozen["fill_values"]))
    y_all = full["transition_state"].values
    for _ in range(n_splits):
        pos = np.where(y_all == 1)[0]
        neg = np.where(y_all == 0)[0]
        train_idx = np.concatenate([rng.choice(pos, 2, replace=False),
                                    rng.choice(neg, k - 2, replace=False)])
        test_idx = np.setdiff1d(np.arange(len(full)), train_idx)
        Xtr, ytr = X_all.iloc[train_idx], y_all[train_idx]
        m, s = Xtr.mean(), Xtr.std(ddof=0).replace(0, 1.0)
        mod = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                                 random_state=RANDOM_SEED)
        try:
            mod.fit((Xtr - m) / s, ytr)
        except ValueError:
            continue
        sc = mod.predict_proba((X_all.iloc[test_idx] - m) / s)[:, 1]
        a = auroc(y_all[test_idx], sc)
        if a == a:
            naive_aurocs.append(a)
    naive_mean = float(np.mean(naive_aurocs)) if naive_aurocs else np.nan
    naive_lo, naive_hi = (np.percentile(naive_aurocs, [2.5, 97.5]) if naive_aurocs
                          else (np.nan, np.nan))
    transfer = d[d["split"].isin(TRANSFER_SPLITS)]
    clade_auroc = auroc(transfer["transition_state"].values, transfer["frozen_score"].values)
    print("  random species split, mean AUROC over %d splits: %.3f" % (len(naive_aurocs), naive_mean))
    print("  strict clade split, the one the benchmark reports: %.3f" % clade_auroc)
    print("  inflation from ignoring shared ancestry: %+.3f" % (naive_mean - clade_auroc))

    # part two, can assembly quality predict the label on its own
    sp = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    rep = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    qual = sp.merge(rep, on="accession", how="left")
    qual = qual[["species", "contig_n50", "number_of_contigs", "genome_size", "gc_percent",
                 "assembly_level"]].drop_duplicates("species")
    level_rank = {"Contig": 0, "Scaffold": 1, "Chromosome": 2, "Complete Genome": 3}
    qual["assembly_rank"] = qual["assembly_level"].map(level_rank)
    q = full.merge(qual, on="species", how="left")

    qcols = ["contig_n50", "number_of_contigs", "genome_size", "gc_percent", "assembly_rank"]
    Xq = q[qcols].astype(float)
    Xq["contig_n50"] = np.log10(Xq["contig_n50"].clip(lower=1))
    Xq["number_of_contigs"] = np.log10(Xq["number_of_contigs"].clip(lower=1))
    Xq = Xq.fillna(Xq.mean())
    mq, sq = Xq.mean(), Xq.std(ddof=0).replace(0, 1.0)
    mod = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                             random_state=RANDOM_SEED)
    mod.fit((Xq - mq) / sq, q["transition_state"].values)
    q_auroc = auroc(q["transition_state"].values, mod.predict_proba((Xq - mq) / sq)[:, 1])
    print("  a model built only from assembly quality reaches AUROC %.3f in sample" % q_auroc)

    # and does any feature track assembly quality more than it tracks the label
    from scipy.stats import spearmanr

    audit = []
    for f in features:
        v = q[f].astype(float)
        with np.errstate(all="ignore"):
            r_label = spearmanr(v, q["transition_state"], nan_policy="omit").statistic
            worst, worst_name = 0.0, ""
            for qc in qcols:
                r = spearmanr(v, Xq[qc], nan_policy="omit").statistic
                if abs(r) > abs(worst):
                    worst, worst_name = r, qc
        flag = abs(worst) > abs(r_label)
        audit.append({"feature": f, "spearman_with_label": r_label,
                      "worst_assembly_metric": worst_name,
                      "spearman_with_assembly": worst, "fail_flagged": bool(flag)})
        print("  %-26s label r %+.3f, %s r %+.3f %s"
              % (f, r_label, worst_name, worst, "FAIL FLAG" if flag else ""))

    a = pd.DataFrame(audit)
    a.to_csv(path("results", "control_leakage.tsv"), sep="\t", index=False)
    pd.DataFrame([{
        "naive_random_split_auroc": naive_mean,
        # the middle 95 per cent of the 200 random splits, a spread and not a confidence interval
        "naive_split_auroc_p2_5": float(naive_lo), "naive_split_auroc_p97_5": float(naive_hi),
        "clade_split_auroc": clade_auroc,
        "phylogenetic_inflation": naive_mean - clade_auroc,
        "assembly_only_auroc": q_auroc,
        "features_fail_flagged": int(a["fail_flagged"].sum()),
    }]).to_csv(path("results", "control_leakage_summary.tsv"), sep="\t", index=False)
    rows.append({"analysis": "control5 phylogenetic leakage", "n_species": len(full),
                 "n_positive": int(full["transition_state"].sum()),
                 "auroc": naive_mean, "auroc_lo": np.nan, "auroc_hi": np.nan,
                 "pr_auc": np.nan, "pr_auc_lo": np.nan, "pr_auc_hi": np.nan,
                 "mcc": np.nan, "mcc_lo": np.nan, "mcc_hi": np.nan,
                 "note": "random split %.3f against clade split %.3f, inflation %+.3f"
                         % (naive_mean, clade_auroc, naive_mean - clade_auroc)})
    rows.append({"analysis": "control5 assembly quality only", "n_species": len(q),
                 "n_positive": int(q["transition_state"].sum()), "auroc": q_auroc,
                 "auroc_lo": np.nan, "auroc_hi": np.nan, "pr_auc": np.nan,
                 "pr_auc_lo": np.nan, "pr_auc_hi": np.nan, "mcc": np.nan,
                 "mcc_lo": np.nan, "mcc_hi": np.nan,
                 "note": "%d of %d features track assembly quality more than the label"
                         % (int(a["fail_flagged"].sum()), len(a))})
    return {"naive": naive_mean, "clade": clade_auroc, "assembly_auroc": q_auroc,
            "flagged": int(a["fail_flagged"].sum())}


################## the verdict ##################
def verdict(c1, c2, c3, c4, c5):
    print("")
    print("################## what the controls say ##################")
    tests = []
    a = c1.get("transfer")
    if a is not None:
        # the whole interval has to clear chance, the single number on its own is no use
        lo, hi = a[2]
        tests.append(("transfer AUROC interval clears chance", lo > 0.5,
                      "AUROC %.3f, interval %.3f to %.3f" % (a[0], lo, hi)))
    # the plan's phylogeny aware null is the sister clade one
    strict = [r for r in c2 if r["null"] == "sister clade swap"]
    if strict:
        tests.append(("beats the sister clade permutation null", strict[0]["empirical_p"] < 0.05,
                      "p = %.4f" % strict[0]["empirical_p"]))
    if c3:
        tests.append(("beats 1000 random surface patches", bool(c3["observed"] > c3["p95"]),
                      "AUROC %.3f against 95th percentile %.3f" % (c3["observed"], c3["p95"])))
        if c3["h3"] == c3["h3"]:
            tests.append(("canonical H3 stays inside the random patch null",
                          bool(c3["h3"] <= c3["p95"]),
                          "H3 AUROC %.3f against 95th percentile %.3f" % (c3["h3"], c3["p95"])))
    if c4:
        tests.append(("adds value over the plain baseline", bool(c4["adds_value"]),
                      "delta AUROC %+.3f, lower bound %+.3f, delta MCC lower bound %+.3f"
                      % (c4["delta_auroc"], c4["ci"][0], c4["ci_mcc"][0])))
    if c5:
        tests.append(("no feature tracks assembly quality more than the label",
                      c5["flagged"] == 0, "%d features flagged" % c5["flagged"]))
    for name, passed, detail in tests:
        print("  %-48s %-4s %s" % (name, "pass" if passed else "FAIL", detail))
    n_pass = sum(1 for _n, p, _d in tests if p)
    print("")
    print("  %d of %d controls passed" % (n_pass, len(tests)))
    if n_pass < len(tests):
        print("  the claim that the frozen signature transfers is refuted by the controls above")
        print("  that is the result, and it is reported as it stands")
    return tests


def main():
    ap = argparse.ArgumentParser(description="run the four mandatory controls")
    ap.add_argument("--permutations", type=int, default=1000)
    ap.add_argument("--patches", type=int, default=1000)
    ap.add_argument("--naive-splits", type=int, default=200)
    args = ap.parse_args()
    started = time.time()

    frozen = json.load(open(path("models", "frozen_signature.json")))
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    ensure_dir(path("results"))

    rows = []
    d, c1 = control_one(scores, frozen, rows)
    c2 = control_two(d, args.permutations, rows)
    c3 = control_three(d, args.patches, rows)
    c4 = control_four(d, frozen, rows)
    c5 = control_five(d, frozen, rows, args.naive_splits)
    tests = verdict(c1, c2, c3, c4, c5)

    summary = pd.DataFrame(rows)
    summary.to_csv(path("results", "benchmark_summary.tsv"), sep="\t", index=False)
    pd.DataFrame([{"control": n, "passed": p, "detail": dd} for n, p, dd in tests]).to_csv(
        path("results", "control_verdicts.tsv"), sep="\t", index=False)
    print("")
    print("  everything is in results/benchmark_summary.tsv")
    log_resources("04_run_control_suite", started,
                  "%d permutations, %d patches" % (args.permutations, args.patches))


if __name__ == "__main__":
    main()
