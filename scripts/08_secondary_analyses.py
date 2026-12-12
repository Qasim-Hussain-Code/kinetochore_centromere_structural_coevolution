#!/usr/bin/env python3
# seven further analyses, about 20 s on our laptop
#
# none of these replaces the main result in results/benchmark_summary.tsv, and none of
# them was run until that result was already written down. each is labelled for what it is
#
#   A  confirmatory. the second endpoint, which was written into the plan before anything
#      was fitted: does a genome carry more than one CDEII length class at all
#   B  sensitivity. the leakage audit found four of five features tracking assembly quality
#      more closely than the biology, so here each feature has the assembly numbers
#      regressed out of it and the whole frozen pipeline is run again on what is left
#   C  exploratory. the discovery clade is widened, because seven species with two
#      positives is too thin to fit on. the clade is picked by a rule fixed below and not
#      by trying clades until one works
#   D  sensitivity. the frozen scores, unchanged, measured against the labels the other
#      ancestral states give, and against the main label worked out on the published tree.
#      in Lachancea the main one sits between the 94 and 163 bp groups and makes all 13
#      species positive, the other two do not
#   E  sensitivity. the frozen model, unchanged, on features built from the alignments with
#      the proteins a second search in step 02 recovered, so the species the first search
#      left incomplete can be scored
#   G  exploratory. the same model fitted on every genus but one, scoring the one left out,
#      to see whether the features carry any signal across genera at all
#   H  exploratory. the Cbf1 tail, where Helsen et al. place their selection signal, scored
#      as it is with nothing fitted
#
# the same discipline holds throughout: fit on the discovery clade, freeze, never refit,
# score the species that were held out
#
# usage:
#   python scripts/08_secondary_analyses.py
#   python scripts/08_secondary_analyses.py --only B

import argparse
import json
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import (
    BOOTSTRAPS,
    RANDOM_SEED,
    TARGETS,
    read_fasta,
    auroc,
    bootstrap_ci,
    ensure_dir,
    log_resources,
    mcc,
    path,
    read_tree_newick,
    rotated_tip_order,
    tip_names,
)

FEATURES = ["radical_frac", "net_charge_shift", "conserved_site_shift",
            "indel_burden", "interface_dnds_ratio"]
BASELINE_FEATURES = ["phylo_distance", "genome_wide_dnds", "protein_length", "genomic_gc"]
ASSEMBLY_COLUMNS = ["contig_n50", "number_of_contigs", "genome_size", "gc_percent"]
DISCOVERY_GENUS = "Jamesozyma"

# the rule for analysis C, fixed before it was run
# take whole genera, largest first, until the discovery set holds at least this many of
# each class. whole genera only, so that no genus is split across the two sides
MIN_POSITIVES = 5
MIN_NEGATIVES = 5


################## fit once, freeze, score the rest ##################
def fit_freeze_score(data, discovery, label_col, features, tag):
    from sklearn.linear_model import LogisticRegression

    train = data[data["species"].isin(discovery)]
    if train[label_col].nunique() < 2:
        return None, "the discovery clade holds only one class, nothing can be fitted"

    X = train[features].astype(float)
    fill = X.mean()
    X = X.fillna(fill)
    mean, sd = X.mean(), X.std(ddof=0).replace(0, 1.0)
    model = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                               random_state=RANDOM_SEED)
    model.fit((X - mean) / sd, train[label_col].values)

    # fitted again on every run, so no date, and a run on the same data writes the same file
    frozen = {
        "analysis": tag,
        "label": label_col,
        "features": features,
        "discovery_species": sorted(discovery),
        "scaler_mean": {k: float(v) for k, v in mean.items()},
        "scaler_sd": {k: float(v) for k, v in sd.items()},
        "fill_values": {k: float(v) for k, v in fill.items()},
        "coefficients": {f: float(c) for f, c in zip(features, model.coef_[0])},
        "intercept": float(model.intercept_[0]),
    }
    ensure_dir(path("models"))
    with open(path("models", "frozen_%s.json" % tag), "w") as fh:
        json.dump(frozen, fh, indent=1)

    Xa = data[features].astype(float).fillna(pd.Series(frozen["fill_values"]))
    Za = (Xa - pd.Series(frozen["scaler_mean"])) / pd.Series(frozen["scaler_sd"])
    lin = frozen["intercept"] + sum(Za[f] * frozen["coefficients"][f] for f in features)
    out = data.copy()
    out["score"] = 1.0 / (1.0 + np.exp(-lin))
    # the threshold stays at the middle, these runs are about ranking rather than a call
    out["call"] = (out["score"] >= 0.5).astype(int)
    out["in_discovery"] = out["species"].isin(discovery)
    return out, frozen


def sister_clade_p(y, score, species, n=1000):
    # the null control 2 uses: every inner node of the rooted tree puts its two sides in a
    # random order and the labels go back onto the tips in their old order, so a run of
    # positive sister species stays a run and only lands on another clade
    rng = np.random.default_rng(RANDOM_SEED)
    tree = read_tree_newick(path("results", "species_tree.treefile"))
    tip = [sp.replace(" ", "_") for sp in species]
    on_tree = set(tip_names(tree)) & set(tip)
    order = [t for t in tip_names(tree) if t in on_tree]
    label_of = dict(zip(tip, y))
    in_order = [label_of[t] for t in order]
    where = {t: i for i, t in enumerate(tip)}
    observed = auroc(y, score)
    null = []
    for _ in range(n):
        yy = y.copy()
        spun = [t for t in rotated_tip_order(tree, rng) if t in on_tree]
        for t, lab in zip(spun, in_order):
            yy[where[t]] = lab
        a = auroc(yy, score)
        if a == a:
            null.append(a)
    null = np.asarray(null)
    return (1.0 + float((null >= observed).sum())) / (1.0 + len(null))


def permutation_within_genus(y, score, genus, n=1000):
    rng = np.random.default_rng(RANDOM_SEED)
    observed = auroc(y, score)
    groups = {g: np.where(genus == g)[0] for g in np.unique(genus)}
    null = []
    for _ in range(n):
        yy = y.copy()
        for _g, idx in groups.items():
            if len(idx) > 1:
                yy[idx] = rng.permutation(y[idx])
        a = auroc(yy, score)
        if a == a:
            null.append(a)
    null = np.asarray(null)
    p = (1.0 + float((null >= observed).sum())) / (1.0 + len(null))
    return observed, float(null.mean()), p


def report(tag, kind, question, scored, label_col, rows, baseline=None):
    held = scored[~scored["in_discovery"]]
    if held[label_col].nunique() < 2:
        print("  %s: the held out species are all one class, nothing to measure" % tag)
        return
    y = held[label_col].values
    s = held["score"].values
    c = held["call"].values
    a = auroc(y, s)
    ci = bootstrap_ci(y, s, c)
    lo, hi = ci.get("auroc", (np.nan, np.nan))
    obs, null_mean, p = permutation_within_genus(y, s, held["genus"].values)
    p_sister = sister_clade_p(y, s, held["species"].values)

    delta = np.nan
    delta_lo = np.nan
    if baseline is not None:
        bheld = baseline[~baseline["in_discovery"]].set_index("species")["score"]
        b = bheld.reindex(held["species"]).values
        rng = np.random.default_rng(RANDOM_SEED)
        pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
        diffs = []
        for _ in range(BOOTSTRAPS):
            take = np.concatenate([rng.choice(pos, len(pos), replace=True),
                                   rng.choice(neg, len(neg), replace=True)])
            a1, a0 = auroc(y[take], s[take]), auroc(y[take], b[take])
            if a1 == a1 and a0 == a0:
                diffs.append(a1 - a0)
        delta = a - auroc(y, b)
        delta_lo = float(np.percentile(diffs, 2.5)) if diffs else np.nan

    rows.append({
        "analysis": tag, "kind": kind, "question": question,
        "discovery_species": int(scored["in_discovery"].sum()),
        "discovery_positive": int(scored.loc[scored["in_discovery"], label_col].sum()),
        "held_out_species": len(held), "held_out_positive": int(y.sum()),
        "auroc": a, "auroc_lo": lo, "auroc_hi": hi, "mcc": mcc(y, c),
        "within_genus_null_mean": null_mean, "within_genus_p": p,
        "sister_clade_p": p_sister,
        "delta_auroc_against_baseline": delta, "delta_auroc_lo": delta_lo,
        "clears_chance": bool(lo > 0.5) if lo == lo else False,
        # judged on the sister clade null, as control 2 is
        "beats_permutation_null": bool(p_sister < 0.05),
    })
    print("  %-26s AUROC %.3f [%.3f, %.3f]  sister clade p = %.3f, within genus p = %.3f%s"
          % (tag, a, lo, hi, p_sister, p,
             "  delta vs baseline %+.3f" % delta if delta == delta else ""))


################## A, the second endpoint ##################
def analysis_a(data, rows):
    print("")
    print("################## A, the endpoint written into the plan beforehand ##################")
    print("  does the genome carry more than one CDEII length class at all")
    n_pos = int(data.loc[data["genus"] == DISCOVERY_GENUS, "length_tolerance"].sum())
    print("  the discovery clade has %d of 7 species positive on this endpoint" % n_pos)
    if n_pos < 1:
        print("  no positives to fit on, so this endpoint cannot be tested")
        return
    discovery = set(data.loc[data["genus"] == DISCOVERY_GENUS, "species"])
    scored, frozen = fit_freeze_score(data, discovery, "length_tolerance", FEATURES,
                                      "endpoint_tolerance")
    if scored is None:
        print("  %s" % frozen)
        return
    base, _ = fit_freeze_score(data, discovery, "length_tolerance", BASELINE_FEATURES,
                               "endpoint_tolerance_baseline")
    report("A second endpoint", "confirmatory",
           "does a genome hold more than one CDEII length class",
           scored, "length_tolerance", rows, base)


################## B, with assembly quality taken out ##################
def residualise(data):
    # take out of each feature whatever a straight line on the assembly numbers can explain
    # what is left is the part that cannot be put down to how well the genome was assembled
    sp = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    rep = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    q = sp.merge(rep, on="accession", how="left").drop_duplicates("species")
    d = data.merge(q[["species"] + ASSEMBLY_COLUMNS], on="species", how="left")

    A = d[ASSEMBLY_COLUMNS].astype(float).copy()
    A["contig_n50"] = np.log10(A["contig_n50"].clip(lower=1))
    A["number_of_contigs"] = np.log10(A["number_of_contigs"].clip(lower=1))
    A["genome_size"] = np.log10(A["genome_size"].clip(lower=1))
    A = A.fillna(A.mean())
    A = (A - A.mean()) / A.std(ddof=0).replace(0, 1.0)
    design = np.column_stack([np.ones(len(A))] + [A[c].values for c in ASSEMBLY_COLUMNS])

    out = d.copy()
    kept = []
    for f in FEATURES:
        v = d[f].astype(float)
        ok = v.notna().values
        if ok.sum() < 20:
            kept.append(f)
            continue
        coef, *_ = np.linalg.lstsq(design[ok], v.values[ok], rcond=None)
        resid = v.values.copy()
        resid[ok] = v.values[ok] - design[ok] @ coef
        out[f] = resid
        kept.append(f)
    return out, kept


def analysis_b(data, rows):
    print("")
    print("################## B, with assembly quality regressed out ##################")
    print("  each feature keeps only the part a line on N50, contig count, genome size")
    print("  and GC cannot account for")
    cleaned, _kept = residualise(data)
    discovery = set(cleaned.loc[cleaned["genus"] == DISCOVERY_GENUS, "species"])
    scored, frozen = fit_freeze_score(cleaned, discovery, "transition_state", FEATURES,
                                      "assembly_residualised")
    if scored is None:
        print("  %s" % frozen)
        return
    base, _ = fit_freeze_score(cleaned, discovery, "transition_state", BASELINE_FEATURES,
                               "assembly_residualised_baseline")
    report("B assembly removed", "sensitivity",
           "does the signal survive once assembly quality is taken out",
           scored, "transition_state", rows, base)

    # and the same check the leakage audit made, to see whether the flags have gone
    from scipy.stats import spearmanr

    still = 0
    for f in FEATURES:
        r_label = spearmanr(cleaned[f], cleaned["transition_state"], nan_policy="omit").statistic
        worst = 0.0
        for qc in ASSEMBLY_COLUMNS:
            r = spearmanr(cleaned[f], cleaned[qc], nan_policy="omit").statistic
            if abs(r) > abs(worst):
                worst = r
        if abs(worst) > abs(r_label):
            still += 1
    print("  features still tracking assembly quality more than the label: %d of %d"
          % (still, len(FEATURES)))


################## C, a wider discovery clade ##################
def pick_discovery(data, label_col):
    # whole genera, largest first, until both classes are well enough represented
    counts = data.groupby("genus").agg(n=("species", "size"), pos=(label_col, "sum"))
    counts["neg"] = counts["n"] - counts["pos"]
    counts = counts.sort_values(["n", "pos"], ascending=False)
    chosen, pos, neg = [], 0, 0
    for genus, r in counts.iterrows():
        chosen.append(genus)
        pos += int(r["pos"])
        neg += int(r["neg"])
        if pos >= MIN_POSITIVES and neg >= MIN_NEGATIVES:
            break
    return chosen, pos, neg


def analysis_c(data, rows):
    print("")
    print("################## C, a wider discovery clade ##################")
    genera, pos, neg = pick_discovery(data, "transition_state")
    print("  the rule takes whole genera, largest first, until there are at least %d of each"
          % MIN_POSITIVES)
    print("  that gives %s: %d positive and %d negative" % (", ".join(genera), pos, neg))
    if pos < MIN_POSITIVES or neg < MIN_NEGATIVES:
        print("  the dataset cannot meet the rule, so this analysis is not run")
        return
    discovery = set(data.loc[data["genus"].isin(genera), "species"])
    scored, frozen = fit_freeze_score(data, discovery, "transition_state", FEATURES,
                                      "wide_discovery")
    if scored is None:
        print("  %s" % frozen)
        return
    base, _ = fit_freeze_score(data, discovery, "transition_state", BASELINE_FEATURES,
                               "wide_discovery_baseline")
    report("C wider discovery", "exploratory",
           "does a bigger and more balanced discovery clade transfer",
           scored, "transition_state", rows, base)


################## D, the same scores against labels worked out other ways ##################
def analysis_d(rows):
    # a species is labelled against an ancestral CDEII length, and step 03 works that
    # length out four ways. the frozen model stays the one model and only the labels move
    print("")
    print("################## D, the frozen scores against labels worked out other ways ##################")
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")
    alt = ["transition_state_whole_tree", "transition_state_genus_median",
           "transition_state_genus_root_without_self", "transition_state_discrete_model"]
    if not set(alt) <= set(labels.columns):
        print("  results/labels.tsv has no alternative labels yet, run step 03 again")
        return
    d = scores[["species", "genus", "frozen_score", "frozen_call", "split"]].merge(
        labels[["species", "transition_state"] + alt], on="species", how="left")
    d = d.rename(columns={"frozen_score": "score", "frozen_call": "call"})
    # the species step 03 could not score, because a protein is missing, stay out here too
    d = d[d["split"] != "missing_protein"]
    d["in_discovery"] = d["split"] == "discovery"
    sets = [("transition_state", "D genus root",
             "the main label, ancestral length at each genus root"),
            ("transition_state_genus_root_without_self", "D genus root, species left out",
             "the genus root worked out without the species being labelled"),
            ("transition_state_discrete_model", "D 10 bp classes",
             "the genus root as a 10 bp length class reconstructed on the whole tree"),
            ("transition_state_whole_tree", "D whole tree",
             "ancestral length from the whole tree, the species left out"),
            ("transition_state_genus_median", "D genus median",
             "ancestral length taken as the genus median")]
    # and the main rule again on the tree Helsen et al. published, which step 07 writes
    paper_file = path("results", "labels_on_paper_tree.tsv")
    if os.path.exists(paper_file):
        p = pd.read_csv(paper_file, sep="\t")[["species", "transition_state_paper_tree"]]
        d = d.merge(p, on="species", how="left")
        sets.append(("transition_state_paper_tree", "D their tree",
                     "the main label, with the genus roots taken on the published tree"))
    for col, tag, question in sets:
        y = d[col]
        print("  %-15s %d positive in Jamesozyma, %d among the held out, %d of them Lachancea"
              % (tag[2:], int(y[d["in_discovery"]].sum()), int(y[~d["in_discovery"]].sum()),
                 int(y[~d["in_discovery"] & (d["genus"] == "Lachancea")].sum())))
        report(tag, "sensitivity", question, d, col, rows)


################## E, with the proteins a second search recovered ##################
def plain_baseline_scores():
    # the frozen plain baseline of control 4, on every species step 04 built features for
    base = json.load(open(path("models", "baseline_signature.json")))
    f = pd.read_csv(path("results", "baseline_features.tsv"), sep="\t")
    X = f[base["features"]].astype(float).fillna(pd.Series(base["fill_values"]))
    Z = (X - pd.Series(base["scaler_mean"])) / pd.Series(base["scaler_sd"])
    lin = base["intercept"] + sum(Z[c] * base["coefficients"][c] for c in base["features"])
    out = f[["species"]].copy()
    out["score"] = 1.0 / (1.0 + np.exp(-lin))
    out["in_discovery"] = (f["genus"] == DISCOVERY_GENUS).values
    return out


def analysis_e(rows):
    # step 02 searched again for the proteins the first search missed and aligned the genes
    # that gained any. the features are built here from those alignments, the frozen model
    # scores them as it is, and the held out species with all four interface proteins are
    # measured as before. the alignments moved, so the discovery features move a little too,
    # and how far is printed
    print("")
    print("################## E, with the proteins a second search recovered ##################")
    aln_dir = path("data", "interim", "alignments_recovered")
    if not os.path.isdir(aln_dir):
        print("  there is no second search yet, run step 02 with --stage recover")
        return
    import importlib

    step03 = importlib.import_module("03_interface_and_frozen_model")
    iface = pd.read_csv(path("results", "interface_residues.tsv"), sep="\t")
    labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")
    feat = step03.stage_features(iface, labels, aln_dir=aln_dir,
                                 out_file=path("data", "interim", "features_recovered.tsv"))
    frozen = json.load(open(path("models", "frozen_signature.json")))
    feat["score"] = step03.score_with_frozen(frozen, feat)
    feat["call"] = (feat["score"] >= frozen["threshold"]).astype(int)
    feat["in_discovery"] = feat["species"].isin(set(frozen["discovery_species"]))

    # how far the alignments of the second search move the clade the model was fitted on
    first = pd.read_csv(path("data", "interim", "features.tsv"), sep="\t").set_index("species")
    disc = feat[feat["in_discovery"]].set_index("species")
    sd = pd.Series(frozen["scaler_sd"])
    moved = ((disc[frozen["features"]] - first.loc[disc.index, frozen["features"]]).abs() / sd)
    print("  the discovery features move by at most %.3f of their spread in the frozen model"
          % float(moved.max().max()))
    old_scores = step03.score_with_frozen(frozen, first.loc[disc.index].reset_index())
    print("  and the discovery scores by at most %.3f"
          % float(np.max(np.abs(disc["score"].values - old_scores.values))))

    with_iface = [g for g in sorted(TARGETS) if "%s_radical_frac" % g in feat.columns]
    complete = feat[["%s_radical_frac" % g for g in with_iface]].notna().all(axis=1)
    feat["proteins_missing"] = [
        ",".join(g for g in with_iface if r["%s_radical_frac" % g] != r["%s_radical_frac" % g])
        for _i, r in feat.iterrows()]
    scored = feat[feat["in_discovery"] | complete].reset_index(drop=True)
    still = feat.loc[~(feat["in_discovery"] | complete), ["species", "proteins_missing"]]
    for r in still.itertuples():
        print("  %-34s still lacks %s, not scored" % (r.species, r.proteins_missing))
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    before = set(scores.loc[scores["split"] == "missing_protein", "species"])
    back = sorted(before & set(scored["species"]))
    print("  back in: %s" % ", ".join(back))

    feat[["species", "genus", "transition_state", "proteins_missing", "score", "call",
          "in_discovery"]].to_csv(path("results", "frozen_scores_second_search.tsv"),
                                  sep="\t", index=False)
    report("E second search", "sensitivity",
           "does the result hold once the missing proteins are found",
           scored, "transition_state", rows, plain_baseline_scores())


################## G, every genus left out in turn ##################
# the frozen model was fitted on seven species with one or two positives, so its failure could
# come from that thin start rather than from the features. here the same kind of model is fitted
# on every genus but one and scores the genus left out, for every genus in turn, and the plain
# baseline is treated the same way. no model sees the genus it scores, so none can learn a
# genus by name. this is exploratory, nothing like it is in the plan
def leave_one_genus_out(data, features):
    from sklearn.linear_model import LogisticRegression

    out = np.full(len(data), np.nan)
    for g in sorted(data["genus"].unique()):
        test = (data["genus"] == g).values
        train = data[~test]
        if train["transition_state"].nunique() < 2:
            continue
        X = train[features].astype(float)
        fill = X.mean()
        X = X.fillna(fill)
        mean, sd = X.mean(), X.std(ddof=0).replace(0, 1.0)
        model = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                                   random_state=RANDOM_SEED)
        model.fit((X - mean) / sd, train["transition_state"].values)
        Xt = data.loc[test, features].astype(float).fillna(fill)
        out[test] = model.predict_proba((Xt - mean) / sd)[:, 1]
    return out


def analysis_g(data, rows):
    print("")
    print("################## G, every genus left out in turn ##################")
    d = data.copy()
    d["score"] = leave_one_genus_out(d, FEATURES)
    d["call"] = (d["score"] >= 0.5).astype(int)
    # every species is scored by a model that never saw its genus, so all of them count
    d["in_discovery"] = False
    base = d[["species"]].copy()
    base["score"] = leave_one_genus_out(d, BASELINE_FEATURES)
    base["in_discovery"] = False
    print("  %d species in %d genera, %d of them positive"
          % (len(d), d["genus"].nunique(), int(d["transition_state"].sum())))
    report("G every genus left out", "exploratory",
           "do the five features predict a transition in a genus no model has seen",
           d, "transition_state", rows, base)
    b = base.copy()
    b["genus"], b["transition_state"] = d["genus"].values, d["transition_state"].values
    b["call"] = (b["score"] >= 0.5).astype(int)
    report("G every genus left out, plain baseline", "exploratory",
           "does the plain baseline predict a transition in a genus no model has seen",
           b, "transition_state", rows)


################## H, the Cbf1 tail where Helsen et al. place their signal ##################
# the five features measure change at residues that touch DNA, and Helsen et al. place most
# of the Cbf1 signal in its N-terminal tail, with a new acidic patch in J. spencerorum. so two
# measures of that tail are scored here as they are, with nothing fitted, an acidic gain
# counting as a transition
#   the whole tail before the DNA contacts, S. cerevisiae residues 1 to 218, from the paper's
#   description alone
#   the sites where aBSREL finds the most evidence of selection on the J. spencerorum branch,
#   an evidence ratio of at least 10, picked from the discovery genus alone
#   the net charge of the 40 residues just before the DNA contacts, against the rest of the
#   genus. the first two compare column by column, and in J. spencerorum the patch sits where
#   the alignment is full of gaps, so the first two cannot see it, this one reads the sequence
# all three were fixed after the discovery genus was looked at and before any held out species
# was scored. this is exploratory, nothing like it is in the plan
TAIL_END = 218
EVIDENCE_RATIO_MIN = 10.0
WINDOW = 40


def cbf1_columns():
    # the tail and the high evidence sites, as columns of the alignment of all species
    import math
    import subprocess

    aln = read_fasta(path("data", "interim", "alignments", "CBF1.aln.faa"))
    sc = aln["Saccharomyces_cerevisiae"]
    pos, tail = 0, []
    for col, ch in enumerate(sc):
        if ch != "-":
            pos += 1
            if pos <= TAIL_END:
                tail.append(col)

    # the evidence ratio of each site is the ratio of its likelihood with the branch free to
    # the likelihood with the branch held to neutral, as in Fig. 4e of the paper
    res = json.load(open(path("results", "selection", "CBF1_absrel.json")))
    free = res["Site Log Likelihood"]["unconstrained"][0]
    held = res["Site Log Likelihood"]["tested"]["Jamesozyma_spencerorum"][0]
    ratio = [math.exp(min(a - b, 700)) for a, b in zip(free, held)]
    # which codons of the genus alignment trimAl kept, so a site can be traced back
    out = subprocess.run(["trimal", "-in", path("data", "interim", "selection", "CBF1.aln.fna"),
                          "-gappyout", "-colnumbering"], capture_output=True, text=True).stdout
    kept = sorted({int(x) // 3 for x in out.split("#ColumnsMap")[1].replace(",", " ").split()})
    genus_sp = read_fasta(path("data", "interim", "selection", "CBF1.aln.faa"))["Jamesozyma_spencerorum"]
    residue_of, k = {}, 0
    for col, ch in enumerate(genus_sp):
        if ch != "-":
            residue_of[col] = k
            k += 1
    column_of, k = {}, 0
    for col, ch in enumerate(aln["Jamesozyma_spencerorum"]):
        if ch != "-":
            column_of[k] = col
            k += 1
    strong = sorted({column_of[residue_of[g]] for g, r in zip(kept, ratio)
                     if r >= EVIDENCE_RATIO_MIN and g in residue_of})
    return aln, tail, strong


def charge_shift(aln, cols):
    # the net change in side chain charge over the given columns against the commonest residue
    # of the rest of the genus, the rule step 03 uses for net_charge_shift
    from lib_kcsc import CHARGE, commonest

    names = list(aln)
    genus = {n: n.split("_")[0] for n in names}
    family = {c: commonest([aln[n][c] for n in names]) for c in cols}
    out = {}
    for n in names:
        mates = [m for m in names if genus[m] == genus[n] and m != n]
        total = 0.0
        for c in cols:
            here = aln[n][c]
            if here == "-":
                continue
            anc = commonest([aln[m][c] for m in mates]) if len(mates) >= 2 else family[c]
            if anc == "-":
                anc = family[c]
            if here != anc:
                total += CHARGE.get(here, 0) - CHARGE.get(anc, 0)
        out[n] = total
    return out


def window_charge(aln):
    # the net charge of the last WINDOW residues before the column of S. cerevisiae residue
    # TAIL_END + 1, the first that touches DNA, minus the median of the rest of the genus
    import statistics
    from lib_kcsc import CHARGE

    sc = aln["Saccharomyces_cerevisiae"]
    pos, start = 0, None
    for col, ch in enumerate(sc):
        if ch != "-":
            pos += 1
            if pos == TAIL_END + 1:
                start = col
                break
    own = {}
    for n, seq in aln.items():
        before = seq[:start].replace("-", "")[-WINDOW:]
        if len(before) == WINDOW:
            own[n] = sum(CHARGE.get(ch, 0) for ch in before)
    genus = {}
    for n in own:
        genus.setdefault(n.split("_")[0], []).append(n)
    out = {}
    for n, v in own.items():
        others = [own[m] for m in genus[n.split("_")[0]] if m != n]
        if others:
            out[n] = v - statistics.median(others)
    return out


def analysis_h(rows):
    print("")
    print("################## H, the Cbf1 tail where Helsen et al. place their signal ##################")
    if not os.path.exists(path("results", "selection", "CBF1_absrel.json")):
        print("  there are no selection results yet, run step 02 first")
        return
    aln, tail, strong = cbf1_columns()
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    d = scores[scores["split"].isin(["discovery", "held_out_budding_yeast"])][
        ["species", "genus", "transition_state", "split"]].copy()
    d["in_discovery"] = d["split"] == "discovery"
    key = d["species"].str.replace(" ", "_")
    print("  the tail is %d alignment columns, and %d sites have an evidence ratio of %.0f or more"
          % (len(tail), len(strong), EVIDENCE_RATIO_MIN))
    for tag, cols, question in (
            ("H Cbf1 tail", tail, "does an acidic shift in the Cbf1 tail predict a transition"),
            ("H Cbf1 selected sites", strong,
             "does an acidic shift at the Cbf1 sites under selection in J. spencerorum predict a transition"),
            ("H Cbf1 next to the bHLH", None,
             "is the stretch just before the Cbf1 DNA contacts more acidic than in the rest of the genus")):
        shift = charge_shift(aln, cols) if cols is not None else window_charge(aln)
        d["score"] = [-shift.get(k, np.nan) for k in key]
        # an acidic gain of any size is called a transition, these are rankings and not a model
        d["call"] = (d["score"] > 0).astype(int)
        disc = d[d["in_discovery"]].set_index("species")["score"]
        print("  %-22s in Jamesozyma, acidic shift per species: %s"
              % (tag[2:], ", ".join("%s %+.1f" % (n.split()[1], v) for n, v in disc.items())))
        report(tag, "exploratory", question, d.dropna(subset=["score"]), "transition_state", rows)


################## how much of this is one genus ##################
def lachancea_check(rows):
    # half the positives of the main endpoint are Lachancea, and every species of that
    # genus is positive, so the model may be doing nothing more than recognising the genus
    print("")
    print("################## how much rides on a single genus ##################")
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    held = scores[scores["split"] == "held_out_budding_yeast"]
    y = held["transition_state"].values
    s = held["frozen_score"].values
    full = auroc(y, s)
    biggest = held.loc[held["transition_state"] == 1, "genus"].value_counts()
    top = biggest.index[0]
    share = int(biggest.iloc[0])
    without = held[held["genus"] != top]
    a_without = auroc(without["transition_state"].values, without["frozen_score"].values)
    print("  %s supplies %d of the %d positives among the held out species"
          % (top, share, int(y.sum())))
    print("  AUROC with it %.3f, without it %.3f" % (full, a_without))
    rows.append({"analysis": "one genus check", "kind": "diagnostic",
                 "question": "how much of the result is %s" % top,
                 "discovery_species": np.nan, "discovery_positive": np.nan,
                 "held_out_species": len(without),
                 "held_out_positive": int(without["transition_state"].sum()),
                 "auroc": a_without, "auroc_lo": np.nan, "auroc_hi": np.nan,
                 "mcc": np.nan, "within_genus_null_mean": np.nan, "within_genus_p": np.nan,
                 "delta_auroc_against_baseline": np.nan, "delta_auroc_lo": np.nan,
                 "clears_chance": False, "beats_permutation_null": False})

    # the species that are alone in their genus are labelled against the whole tree, which
    # can put a species level with its sister clade, Hagleromyces at 133 bp among genera
    # near 133 bp, against an estimate of about 109 bp. how much do they carry
    labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")
    alone = set(labels.loc[labels["only_species_in_genus"], "species"])
    rest = held[~held["species"].isin(alone)]
    gone = held[held["species"].isin(alone)]
    a_rest = auroc(rest["transition_state"].values, rest["frozen_score"].values)
    print("  the %d held out species alone in their genus, %d of them positive, are labelled"
          % (len(gone), int(gone["transition_state"].sum())))
    print("  against the whole tree. without them the AUROC is %.3f" % a_rest)
    rows.append({"analysis": "one species genera check", "kind": "diagnostic",
                 "question": "how much of the result is the species alone in their genus",
                 "discovery_species": np.nan, "discovery_positive": np.nan,
                 "held_out_species": len(rest),
                 "held_out_positive": int(rest["transition_state"].sum()),
                 "auroc": a_rest, "auroc_lo": np.nan, "auroc_hi": np.nan,
                 "mcc": np.nan, "within_genus_null_mean": np.nan, "within_genus_p": np.nan,
                 "delta_auroc_against_baseline": np.nan, "delta_auroc_lo": np.nan,
                 "clears_chance": False, "beats_permutation_null": False})


def main():
    ap = argparse.ArgumentParser(description="the seven further analyses")
    ap.add_argument("--only", choices=["A", "B", "C", "D", "E", "G", "H"], default=None)
    args = ap.parse_args()
    started = time.time()

    data = pd.read_csv(path("data", "interim", "features.tsv"), sep="\t")
    # the four plain baseline numbers come from step 04, so both scripts compare against
    # the same model rather than two slightly different ones
    base_file = path("results", "baseline_features.tsv")
    if not os.path.exists(base_file):
        raise SystemExit("run step 04 first, results/baseline_features.tsv is not there")
    base = pd.read_csv(base_file, sep="\t")
    data = data.merge(base[["species"] + BASELINE_FEATURES], on="species", how="left")
    # a species without one of the interface proteins is left out, as in steps 03 and 04,
    # so no feature is pooled over the proteins that happen to be left
    scores = pd.read_csv(path("results", "frozen_scores.tsv"), sep="\t")
    lacking = set(scores.loc[scores["split"] == "missing_protein", "species"])
    data = data[~data["species"].isin(lacking)].reset_index(drop=True)
    print("  %d species without one of the interface proteins are left out" % len(lacking))
    rows = []
    if args.only in (None, "A"):
        analysis_a(data, rows)
    if args.only in (None, "B"):
        analysis_b(data, rows)
    if args.only in (None, "C"):
        analysis_c(data, rows)
    if args.only in (None, "D"):
        analysis_d(rows)
    if args.only in (None, "E"):
        analysis_e(rows)
    if args.only in (None, "G"):
        analysis_g(data, rows)
    if args.only in (None, "H"):
        analysis_h(rows)
    if args.only is None:
        lachancea_check(rows)

    if rows:
        d = pd.DataFrame(rows)
        d.to_csv(path("results", "secondary_analyses.tsv"), sep="\t", index=False)
        print("")
        print("  written to results/secondary_analyses.tsv")
        print("  the main result in results/benchmark_summary.tsv is untouched")
    log_resources("08_secondary_analyses", started)


if __name__ == "__main__":
    main()
