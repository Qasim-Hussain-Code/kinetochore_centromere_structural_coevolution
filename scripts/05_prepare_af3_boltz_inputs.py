#!/usr/bin/env python3
# writes the input files for AlphaFold 3 and Boltz-1, a few seconds
#
# these two programs need a GPU that this laptop does not have, so nothing is predicted here
# what this script does is build the exact input bundles, so the predictions can be run
# somewhere else and brought back for step 06 to read
#
# for every species we pair its own Cse4 nucleosome with three pieces of DNA
#   the ancestral centromere, meaning the shorter CDEII class
#   the longer centromere, the one the lineage moved to
#   the same longer sequence scrambled, keeping its length and its AT content
# the scrambled one is the negative control, it should not form a proper complex
#
# H2A and H2B were not collected per species, so the S. cerevisiae copies are used for
# every bundle and each file records which chains were substituted
#
# usage:
#   python scripts/05_prepare_af3_boltz_inputs.py
#   python scripts/05_prepare_af3_boltz_inputs.py --species "Jamesozyma spencerorum"

import argparse
import json
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import ensure_dir, log_resources, path, read_fasta

RANDOM_SEED = 20261206
DISCOVERY_GENUS = "Jamesozyma"
MODEL_SEEDS = [1]

# the eight chains of a nucleosome, two copies of each histone
CHAIN_IDS = {
    "CSE4": ["A", "E"],
    "HHF1": ["B", "F"],
    "HTA1": ["C", "G"],
    "HTB1": ["D", "H"],
}
DNA_CHAIN_IDS = ["I", "J"]


def revcomp(dna):
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return dna.translate(table)[::-1]


def scramble_keeping_at(seq, seed):
    # a shuffle of the same letters, so length and base composition are untouched
    rng = np.random.default_rng(seed)
    letters = list(seq.upper())
    rng.shuffle(letters)
    return "".join(letters)


def pick_centromeres(atlas, species):
    # the shortest and the longest CDEII class this genome carries
    g = atlas[atlas["Species"] == species].dropna(subset=["CDEII_Length"])
    if g.empty:
        return None
    g = g.sort_values("CDEII_Length")
    short = g.iloc[0]
    long_ = g.iloc[-1]
    return short, long_


def load_histones():
    ref = read_fasta(path("data", "interim", "queries.faa"))
    return ref


def species_sequence(gene, species):
    f = path("data", "interim", "orthologs", "%s.faa" % gene)
    if not os.path.exists(f):
        return None
    seqs = read_fasta(f)
    return seqs.get(species.replace(" ", "_"))


def build_bundle(species, variant, dna_seq, proteins, substituted):
    name = "%s__%s" % (species.replace(" ", "_"), variant)
    sequences = []
    for gene, ids in CHAIN_IDS.items():
        seq = proteins.get(gene)
        if not seq:
            continue
        sequences.append({"protein": {"id": ids, "sequence": seq}})
    sequences.append({"dna": {"id": DNA_CHAIN_IDS[0], "sequence": dna_seq.upper()}})
    sequences.append({"dna": {"id": DNA_CHAIN_IDS[1], "sequence": revcomp(dna_seq).upper()}})

    af3 = {
        "name": name,
        "modelSeeds": MODEL_SEEDS,
        "sequences": sequences,
        "dialect": "alphafold3",
        "version": 1,
    }
    # a few notes of our own, so the bundle can be read on its own in a year
    af3["userMetadata"] = {
        "species": species,
        "variant": variant,
        "dna_length": len(dna_seq),
        "dna_at_fraction": round((dna_seq.upper().count("A") + dna_seq.upper().count("T"))
                                 / max(1, len(dna_seq)), 4),
        "substituted_chains": substituted,
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    return name, af3


def write_boltz(name, af3, out_dir):
    # boltz reads the same information as yaml, one entry per chain
    lines = ["version: 1", "sequences:"]
    for entry in af3["sequences"]:
        if "protein" in entry:
            ids = entry["protein"]["id"]
            lines.append("  - protein:")
            lines.append("      id: [%s]" % ", ".join(ids))
            lines.append("      sequence: %s" % entry["protein"]["sequence"])
        else:
            lines.append("  - dna:")
            lines.append("      id: %s" % entry["dna"]["id"])
            lines.append("      sequence: %s" % entry["dna"]["sequence"])
    out = os.path.join(out_dir, name + ".yaml")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return out


def main():
    ap = argparse.ArgumentParser(description="write the AlphaFold 3 and Boltz-1 input bundles")
    ap.add_argument("--species", action="append", default=None,
                    help="only this species, can be given more than once")
    args = ap.parse_args()
    started = time.time()

    atlas = pd.read_csv(path("data", "interim", "centromeres.tsv"), sep="\t")
    labels_file = path("results", "labels.tsv")
    ref = load_histones()

    if args.species:
        wanted = args.species
    else:
        wanted = sorted({s for s in atlas["Species"] if s.startswith(DISCOVERY_GENUS)})
        if os.path.exists(labels_file):
            lab = pd.read_csv(labels_file, sep="\t")
            moved = sorted(lab.loc[lab["label_class"] != "ancestral", "species"])
            wanted = sorted(set(wanted) | set(moved))
    print("")
    print("################## building the prediction bundles ##################")
    print("  %d species: the %s genus plus every species that moved or sits mid transition"
          % (len(wanted), DISCOVERY_GENUS))

    af3_dir = ensure_dir(path("results", "af3_inputs"))
    boltz_dir = ensure_dir(path("results", "boltz_inputs"))
    rows = []
    for species in wanted:
        picked = pick_centromeres(atlas, species)
        if picked is None:
            print("  %-34s no centromere in the atlas, skipped" % species)
            continue
        short, long_ = picked

        proteins, substituted = {}, []
        for gene in CHAIN_IDS:
            seq = species_sequence(gene, species)
            if seq is None:
                seq = ref.get(gene)
                if seq is None:
                    continue
                substituted.append(gene)
            proteins[gene] = seq
        if "CSE4" not in proteins:
            print("  %-34s no Cse4 sequence, skipped" % species)
            continue
        if "CSE4" in substituted:
            print("  %-34s its own Cse4 is missing, skipped" % species)
            continue

        variants = {
            "ancestral_cdeii": str(short["CEN"]),
            "elongated_cdeii": str(long_["CEN"]),
        }
        variants["scrambled_cdeii"] = scramble_keeping_at(
            str(long_["CEN"]), RANDOM_SEED + abs(hash(species)) % 10000)

        for variant, dna in variants.items():
            if not isinstance(dna, str) or len(dna) < 40:
                continue
            name, af3 = build_bundle(species, variant, dna, proteins, substituted)
            with open(os.path.join(af3_dir, name + ".json"), "w") as fh:
                json.dump(af3, fh, indent=1)
            write_boltz(name, af3, boltz_dir)
            rows.append({
                "species": species, "variant": variant, "bundle": name,
                "dna_length": len(dna),
                "cdeii_length": float(short["CDEII_Length"]) if variant == "ancestral_cdeii"
                else float(long_["CDEII_Length"]),
                "dna_at_fraction": af3["userMetadata"]["dna_at_fraction"],
                "substituted_chains": ",".join(substituted),
                "protein_chains": len([e for e in af3["sequences"] if "protein" in e]) * 2,
            })
        print("  %-34s short %3d bp, long %3d bp, three bundles written"
              % (species, int(short["CDEII_Length"]), int(long_["CDEII_Length"])))

    d = pd.DataFrame(rows)
    d.to_csv(path("results", "prediction_bundles.tsv"), sep="\t", index=False)
    print("")
    print("  %d bundles for %d species" % (len(d), d["species"].nunique() if len(d) else 0))
    print("  AlphaFold 3 json in results/af3_inputs, Boltz-1 yaml in results/boltz_inputs")
    if len(d) and d["substituted_chains"].str.len().gt(0).any():
        n = int(d["substituted_chains"].str.len().gt(0).sum())
        print("  %d bundles use S. cerevisiae histones for at least one chain, each one says which" % n)
    print("")
    print("  these need a GPU, so run them elsewhere and put the results in")
    print("  data/predictions/<bundle name>/ for step 06 to read")
    log_resources("05_prepare_af3_boltz_inputs", started, "%d bundles" % len(d))


if __name__ == "__main__":
    main()
