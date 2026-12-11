#!/usr/bin/env python3
# reads whatever the GPU runs sent back and turns it into one table
#
# it looks in data/predictions for one folder per bundle and understands both
# the AlphaFold 3 output layout and the Boltz-1 one
# what it pulls out is ipTM, pTM, the ranking score and the interface PAE,
# which is the mean predicted aligned error between the protein chains and the DNA chains
# that last number is the one that matters, it says how sure the model is about
# where the DNA sits against the protein
#
# with no predictions in place the script says so and stops, it never invents a number
#
# usage:
#   python scripts/06_score_complexes.py
#   python scripts/06_score_complexes.py --predictions data/predictions

import argparse
import glob
import json
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import log_resources, path

DNA_CHAIN_IDS = ["I", "J"]


def mean_interface_pae(pae, chain_of_token, protein_ids, dna_ids):
    # the mean error between every protein token and every DNA token, both ways round
    pae = np.asarray(pae, dtype=float)
    chains = np.asarray(chain_of_token)
    if pae.ndim != 2 or pae.shape[0] != len(chains):
        return np.nan
    p = np.isin(chains, list(protein_ids))
    d = np.isin(chains, list(dna_ids))
    if p.sum() == 0 or d.sum() == 0:
        return np.nan
    block = np.concatenate([pae[np.ix_(p, d)].ravel(), pae[np.ix_(d, p)].ravel()])
    return float(np.nanmean(block))


def read_af3(folder):
    # alphafold 3 writes a summary file and a full confidences file
    out = {}
    summary = None
    for pattern in ("*summary_confidences*.json", "*summary*.json"):
        hits = sorted(glob.glob(os.path.join(folder, pattern)))
        if hits:
            summary = hits[0]
            break
    if summary:
        with open(summary) as fh:
            s = json.load(fh)
        out["iptm"] = s.get("iptm")
        out["ptm"] = s.get("ptm")
        out["ranking_score"] = s.get("ranking_score")
        out["fraction_disordered"] = s.get("fraction_disordered")
        out["has_clash"] = s.get("has_clash")

    full = None
    for pattern in ("*confidences*.json", "*full_data*.json"):
        hits = sorted([h for h in glob.glob(os.path.join(folder, pattern))
                       if "summary" not in os.path.basename(h)])
        if hits:
            full = hits[0]
            break
    if full:
        with open(full) as fh:
            c = json.load(fh)
        pae = c.get("pae")
        chains = c.get("token_chain_ids") or c.get("token_chain_id")
        if pae is not None and chains is not None:
            prot = sorted({c0 for c0 in chains if c0 not in DNA_CHAIN_IDS})
            out["interface_pae"] = mean_interface_pae(pae, chains, prot, DNA_CHAIN_IDS)
            out["tokens"] = len(chains)
    return out


def chains_from_yaml(yaml_file):
    # boltz puts its tokens in the order the chains are listed in the input, one token per
    # residue or base, so the chain of every token can be read back from the bundle itself
    chains, ids = [], None
    if not os.path.exists(yaml_file):
        return chains
    for line in open(yaml_file):
        s = line.strip()
        if s.startswith("id:"):
            ids = [x.strip() for x in s[3:].strip().strip("[]").split(",")]
        elif s.startswith("sequence:") and ids:
            n = len(s.split(":", 1)[1].strip())
            for cid in ids:
                chains.extend([cid] * n)
            ids = None
    return chains


def read_boltz(folder, chains):
    out = {}
    hits = sorted(glob.glob(os.path.join(folder, "confidence*.json")))
    if hits:
        with open(hits[0]) as fh:
            c = json.load(fh)
        out["iptm"] = c.get("iptm")
        out["ptm"] = c.get("ptm")
        out["ranking_score"] = c.get("confidence_score")
        out["complex_plddt"] = c.get("complex_plddt")
    npz = sorted(glob.glob(os.path.join(folder, "pae*.npz")))
    if npz:
        z = np.load(npz[0])
        pae = z[list(z.keys())[0]]
        prot = sorted({c0 for c0 in chains if c0 not in DNA_CHAIN_IDS})
        # if the token count does not match the bundle, mean_interface_pae gives nan
        out["interface_pae"] = mean_interface_pae(pae, chains, prot, DNA_CHAIN_IDS)
        out["tokens"] = len(chains)
    return out


def main():
    ap = argparse.ArgumentParser(description="read the returned predictions and score the interfaces")
    ap.add_argument("--predictions", default=None, help="where the returned folders live")
    args = ap.parse_args()
    started = time.time()

    pred_root = args.predictions or path("data", "predictions")
    bundles_file = path("results", "prediction_bundles.tsv")
    if not os.path.exists(bundles_file):
        raise SystemExit("run step 05 first, there is no list of bundles to look for")
    bundles = pd.read_csv(bundles_file, sep="\t")

    print("")
    print("################## reading the returned predictions ##################")
    if not os.path.isdir(pred_root):
        print("  there is nothing in %s yet" % os.path.relpath(pred_root, path()))
        print("  %d bundles are waiting to be run on a GPU" % len(bundles))
        print("  put one folder per bundle in that directory and run this again")
        log_resources("06_score_complexes", started, "no predictions present")
        return

    # AlphaFold 3 names its output folder after the job name in lower case, so the folders
    # are matched without regard to case
    folders = {f.lower(): os.path.join(pred_root, f) for f in os.listdir(pred_root)
               if os.path.isdir(os.path.join(pred_root, f))}
    rows = []
    for r in bundles.itertuples():
        folder = folders.get(r.bundle.lower())
        if folder is None:
            continue
        got = read_af3(folder)
        source = "alphafold3"
        if not got:
            got = read_boltz(folder, chains_from_yaml(
                path("results", "boltz_inputs", r.bundle + ".yaml")))
            source = "boltz1"
        if not got:
            continue
        got.update({"bundle": r.bundle, "species": r.species, "variant": r.variant,
                    "dna_length": r.dna_length, "source": source})
        rows.append(got)

    if not rows:
        print("  %s exists but holds no readable prediction output" % pred_root)
        print("  %d bundles are still waiting" % len(bundles))
        log_resources("06_score_complexes", started, "nothing readable")
        return

    d = pd.DataFrame(rows)
    d.to_csv(path("results", "complex_scores.tsv"), sep="\t", index=False)
    print("  read %d predictions for %d species" % (len(d), d["species"].nunique()))

    # the comparison the bundles were built for
    if "interface_pae" in d.columns or "iptm" in d.columns:
        has_pae = "interface_pae" in d.columns and d["interface_pae"].notna().any()
        col = "interface_pae" if has_pae else "iptm"
        print("")
        print("  mean %s by variant" % col)
        for variant, g in d.groupby("variant"):
            v = pd.to_numeric(g[col], errors="coerce").dropna()
            if len(v):
                print("    %-18s %.2f over %d predictions" % (variant, v.mean(), len(v)))
        print("")
        print("  the scrambled variant is the control, it should score worse than the real ones")
    log_resources("06_score_complexes", started, "%d predictions" % len(d))


if __name__ == "__main__":
    main()
