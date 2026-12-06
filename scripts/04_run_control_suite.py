#!/usr/bin/env python3
# runs the four controls the benchmark stands or falls on, about ten minutes
#
# the frozen model is only interesting if it survives all of these
#   1  does it work at all on clades it was never fitted on
#   2  label permutation, 1000 plain shuffles and 1000 shuffles kept inside each genus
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
import math
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import (
    RADICAL_CUTOFF,
    TARGETS,
    commonest,
    ensure_dir,
    grantham,
    log_resources,
    nei_gojobori,
    path,
    patristic_to,
    read_fasta,
    read_tree_newick,
)

DISCOVERY_GENUS = "Jamesozyma"
RANDOM_SEED = 20261206
BOOTSTRAPS = 2000
OUTGROUPS = {"Wickerhamomyces anomalus", "Candida albicans", "Pichia kudriavzevii",
             "Yarrowia lipolytica"}
H3_GENES = ("HHT1", "HHT2")
MIN_RSA = 0.20
# how many similarly exposed pool residues a drawn residue is chosen from
RSA_NEIGHBOURS = 10


################## the measures ##################
def auroc(y, s):
    y = np.asarray(y)
    s = np.asarray(s, dtype=float)
    pos, neg = s[y == 1], s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    # rank based, ties counted as a half
    order = np.argsort(np.concatenate([pos, neg]), kind="mergesort")
    ranks = np.empty(len(order), dtype=float)
    ranks[order] = np.arange(1, len(order) + 1)
    allv = np.concatenate([pos, neg])
    # average the ranks of tied values
    for v in np.unique(allv):
        m = allv == v
        if m.sum() > 1:
            ranks[m] = ranks[m].mean()
    r_pos = ranks[: len(pos)].sum()
    return (r_pos - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))


def pr_auc(y, s):
    y = np.asarray(y)
    s = np.asarray(s, dtype=float)
    if y.sum() == 0:
        return np.nan
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    tp = np.cumsum(y)
    fp = np.cumsum(1 - y)
    prec = tp / np.maximum(tp + fp, 1)
    rec = tp / y.sum()
    # average precision, the usual step wise estimate
    out, prev = 0.0, 0.0
    for p, r in zip(prec, rec):
        out += p * (r - prev)
        prev = r
    return out


def mcc(y, pred):
    y = np.asarray(y)
    pred = np.asarray(pred)
    tp = int(((pred == 1) & (y == 1)).sum())
    tn = int(((pred == 0) & (y == 0)).sum())
    fp = int(((pred == 1) & (y == 0)).sum())
    fn = int(((pred == 0) & (y == 1)).sum())
    den = math.sqrt(float((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)))
    if den == 0:
        return 0.0
    return (tp * tn - fp * fn) / den


def bootstrap_ci(y, score, pred, n=BOOTSTRAPS, seed=RANDOM_SEED):
    # resampling is done inside each class, so that a draw never loses the positives
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    score = np.asarray(score, dtype=float)
    pred = np.asarray(pred)
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    if len(idx_pos) == 0 or len(idx_neg) == 0:
        return {}
    out = {"auroc": [], "pr_auc": [], "mcc": []}
    for _ in range(n):
        take = np.concatenate([
            rng.choice(idx_pos, len(idx_pos), replace=True),
            rng.choice(idx_neg, len(idx_neg), replace=True),
        ])
        out["auroc"].append(auroc(y[take], score[take]))
        out["pr_auc"].append(pr_auc(y[take], score[take]))
        out["mcc"].append(mcc(y[take], pred[take]))
    ci = {}
    for k, v in out.items():
        v = np.asarray([x for x in v if x == x])
        ci[k] = (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) if len(v) else (np.nan, np.nan)
    return ci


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


def control_one(scores, frozen, rows):
    print("")
    print("################## control 1, transfer to clades it never saw ##################")
    discovery = set(frozen["discovery_species"])
    d = scores.copy()
    d["split"] = [split_of(s, discovery) for s in d["species"]]
    out = {}
    for name in ("discovery", "held_out_budding_yeast", "cross_clade"):
        g = d[d["split"] == name]
        if len(g) == 0 or g["transition_state"].nunique() < 2:
            print("  %-38s n=%3d, only one class present, no measure possible"
                  % (name, len(g)))
            continue
        out[name] = describe("control1 " + name, g["transition_state"].values,
                             g["frozen_score"].values, g["frozen_call"].values, rows)
    transfer = d[d["split"] != "discovery"]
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
    transfer = d[d["split"] != "discovery"].reset_index(drop=True)
    y = transfer["transition_state"].values
    s = transfer["frozen_score"].values
    observed = auroc(y, s)
    rng = np.random.default_rng(RANDOM_SEED)

    naive = []
    for _ in range(n_perm):
        naive.append(auroc(rng.permutation(y), s))

    # the second null keeps every genus with the same number of positives as it really has
    # and only moves the label between the species inside that genus
    # this is the stricter test, because the features are measured against the genus consensus
    genus = transfer["genus"].values
    within = []
    groups = {g: np.where(genus == g)[0] for g in np.unique(genus)}
    for _ in range(n_perm):
        yy = y.copy()
        for g, idx in groups.items():
            if len(idx) > 1:
                yy[idx] = rng.permutation(y[idx])
        within.append(auroc(yy, s))

    # the individual draws are kept so that the figures can show the whole null, not a summary
    keep = []
    for name, null in (("naive tip shuffle", naive), ("shuffle inside each genus", within)):
        for v in null:
            if v == v:
                keep.append({"null_type": name, "auroc": v})
    pd.DataFrame(keep).to_csv(path("results", "null_permutation_draws.tsv"),
                              sep="\t", index=False)

    res = []
    for name, null in (("naive tip shuffle", naive), ("shuffle inside each genus", within)):
        null = np.asarray([v for v in null if v == v])
        p = (1.0 + float((null >= observed).sum())) / (1.0 + len(null))
        res.append({"null": name, "permutations": len(null), "observed_auroc": observed,
                    "null_mean": float(null.mean()), "null_p95": float(np.percentile(null, 95)),
                    "empirical_p": p})
        print("  %-28s observed %.3f, null mean %.3f, 95th %.3f, p = %.4f"
              % (name, observed, null.mean(), np.percentile(null, 95), p))
        rows.append({"analysis": "control2 %s" % name, "n_species": len(y),
                     "n_positive": int(y.sum()), "auroc": observed,
                     "auroc_lo": np.nan, "auroc_hi": np.nan, "pr_auc": np.nan,
                     "pr_auc_lo": np.nan, "pr_auc_hi": np.nan, "mcc": np.nan,
                     "mcc_lo": np.nan, "mcc_hi": np.nan,
                     "note": "null mean %.3f, empirical p %.4f over %d permutations"
                             % (null.mean(), p, len(null))})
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
        column = mat[:, col]
        letters = [c for c in column if c != "-"]
        if not letters:
            continue
        family = commonest(letters)
        for i in range(n_sp):
            here = column[i]
            if here == "-":
                continue
            mates = [column[j] for j in members[genus[i]] if j != i and column[j] != "-"]
            anc = commonest(mates) if len(mates) >= 2 else family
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


def control_three(d, n_patches, rows):
    print("")
    print("################## control 3, random surface patches and H3 ##################")
    sres = pd.read_csv(path("data", "interim", "structure_residues.tsv"), sep="\t")
    transfer = d[d["split"] != "discovery"].reset_index(drop=True)
    species_order = transfer["species"].tolist()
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
        far = g[(g["min_dna_distance"] > 5.0) & (g["rsa"] >= MIN_RSA)]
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
    real_rsa = float(np.nanmean([e["interface_mean_rsa"] for e in exposure.values()]))         if exposure else float("nan")
    if drawn_rsa:
        print("  exposure check: the real interface averages %.3f, the drawn patches %.3f"
              % (real_rsa, float(np.mean(drawn_rsa))))
    null = np.asarray([v for v in null if v == v])
    pd.DataFrame({"null_type": "random surface patch", "auroc": null}).to_csv(
        path("results", "null_patch_draws.tsv"), sep="\t", index=False)
    p95 = float(np.percentile(null, 95)) if len(null) else np.nan
    p_emp = (1.0 + float((null >= observed).sum())) / (1.0 + len(null)) if len(null) else np.nan
    print("  %d random patches, null mean %.3f, 95th percentile %.3f, p = %.4f"
          % (len(null), null.mean() if len(null) else np.nan, p95, p_emp))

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
        "interface_mean_rsa": real_rsa,
        "random_patch_mean_rsa": float(np.mean(drawn_rsa)) if drawn_rsa else np.nan,
        "beats_random_patches": bool(observed > p95) if p95 == p95 else False,
        "h3_below_interface": bool(h3_auroc < observed) if h3_auroc == h3_auroc else None,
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
                gw[name.replace("_", " ")] = (pn / ps) if (ps and ps > 0 and pn == pn) else np.nan
    feat["genome_wide_dnds"] = [gw.get(s, np.nan) for s in feat["species"]]

    # the mean length of the five kinetochore proteins in that species
    lengths = {}
    for gene in TARGETS:
        f = path("data", "interim", "orthologs", "%s.faa" % gene)
        if not os.path.exists(f):
            continue
        for name, seq in read_fasta(f).items():
            lengths.setdefault(name.replace("_", " "), []).append(len(seq))
    feat["protein_length"] = [float(np.mean(lengths[s])) if s in lengths else np.nan
                              for s in feat["species"]]

    # the GC content of the genome, straight from the NCBI assembly record
    sp = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    rep = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    gc = sp.merge(rep, on="accession", how="left").set_index("species")["gc_percent"].to_dict()
    feat["genomic_gc"] = [gc.get(s, np.nan) for s in feat["species"]]
    return feat


BASELINE_FEATURES = ["phylo_distance", "genome_wide_dnds", "protein_length", "genomic_gc"]


def control_four(d, frozen, rows):
    print("")
    print("################## control 4, a plain model with no structure in it ##################")
    from sklearn.linear_model import LogisticRegression

    feat = build_baseline_features(d)
    train = feat[feat["genus"] == DISCOVERY_GENUS]
    if train["transition_state"].nunique() < 2:
        print("  the discovery clade has only one class, the baseline cannot be fitted")
        return None

    X = train[BASELINE_FEATURES].astype(float)
    fill = X.mean()
    X = X.fillna(fill)
    mean, sd = X.mean(), X.std(ddof=0).replace(0, 1.0)
    model = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                               random_state=RANDOM_SEED)
    model.fit((X - mean) / sd, train["transition_state"].values)

    base = {
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "features": BASELINE_FEATURES,
        "scaler_mean": {k: float(v) for k, v in mean.items()},
        "scaler_sd": {k: float(v) for k, v in sd.items()},
        "fill_values": {k: float(v) for k, v in fill.items()},
        "coefficients": {f: float(c) for f, c in zip(BASELINE_FEATURES, model.coef_[0])},
        "intercept": float(model.intercept_[0]),
        "note": "fitted on the same discovery clade as the structural model",
    }
    with open(path("models", "baseline_signature.json"), "w") as fh:
        json.dump(base, fh, indent=1)

    Xa = feat[BASELINE_FEATURES].astype(float).fillna(pd.Series(base["fill_values"]))
    Za = (Xa - pd.Series(base["scaler_mean"])) / pd.Series(base["scaler_sd"])
    lin = base["intercept"] + sum(Za[f] * base["coefficients"][f] for f in BASELINE_FEATURES)
    feat["baseline_score"] = 1.0 / (1.0 + np.exp(-lin))
    feat["baseline_call"] = (feat["baseline_score"] >= 0.5).astype(int)

    merged = d.merge(feat[["species", "baseline_score", "baseline_call"]], on="species")
    transfer = merged[merged["split"] != "discovery"].reset_index(drop=True)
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
    adds_value = ci_a[0] > 0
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
    return {"delta_auroc": d_auroc, "ci": ci_a, "adds_value": adds_value, "features": feat}


################## control 5, the leakage audit ##################
def control_five(d, frozen, rows, n_splits=200):
    print("")
    print("################## control 5, the leakage audit ##################")
    from sklearn.linear_model import LogisticRegression

    features = frozen["features"]
    full = d.dropna(subset=["transition_state"]).reset_index(drop=True)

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
    transfer = d[d["split"] != "discovery"]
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
        "naive_random_split_auroc": naive_mean, "clade_split_auroc": clade_auroc,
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
    strict = [r for r in c2 if r["null"] == "shuffle inside each genus"]
    if strict:
        tests.append(("beats the permutation null", strict[0]["empirical_p"] < 0.05,
                      "p = %.4f" % strict[0]["empirical_p"]))
    if c3:
        tests.append(("beats 1000 random surface patches", bool(c3["observed"] > c3["p95"]),
                      "AUROC %.3f against 95th percentile %.3f" % (c3["observed"], c3["p95"])))
        if c3["h3"] == c3["h3"]:
            tests.append(("canonical H3 does worse than the real interface",
                          bool(c3["h3"] < c3["observed"]), "H3 AUROC %.3f" % c3["h3"]))
    if c4:
        tests.append(("adds value over the plain baseline", bool(c4["adds_value"]),
                      "delta AUROC %+.3f, lower bound %+.3f" % (c4["delta_auroc"], c4["ci"][0])))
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
