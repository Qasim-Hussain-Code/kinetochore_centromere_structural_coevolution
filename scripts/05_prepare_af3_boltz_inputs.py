#!/usr/bin/env python3
# writes the input files for AlphaFold 3 and Boltz-1, a few seconds
#
# these two programs need a GPU that this laptop does not have, so nothing is predicted here
# what this script does is build the exact input bundles, so the predictions can be run
# somewhere else and brought back for step 06 to read
#
# for every species we pair its own Cse4 nucleosome and its own Cbf1 dimer with three
# pieces of DNA
#   the ancestral centromere, meaning the shorter CDEII class
#   the longer centromere, the one the lineage moved to
#   the same longer sequence scrambled, keeping its length and its AT content
# the scrambled one is the negative control, it should not form a proper complex
# Cbf1 is in because it binds CDEI and is the protein Helsen et al. found under selection
#
# two limits to keep in mind when the predictions come back
# the centromere sequences in the atlas run from CDEI to CDEIII and are 80 to 100 bp long
# in Jamesozyma, well short of the 147 bp a nucleosome wraps
# and the elongated DNA is longer than the ancestral one, which by itself can raise a score
#
# H2A and H2B are searched for in every genome like the other proteins
# where a genome has no usable copy we use the S. cerevisiae one, and the bundle table
# records which chains were substituted
#
# AlphaFold 3 refuses any top level key it does not know, so the json files hold only the
# fields it reads, and the notes on each bundle are in results/prediction_bundles.tsv
#
# the species are the discovery genus plus every species whose label is not ancestral,
# so step 03 has to have written results/labels.tsv first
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

# the eight chains of a nucleosome, two copies of each histone, then the Cbf1 dimer
CHAIN_IDS = {
    "CSE4": ["A", "E"],
    "HHF1": ["B", "F"],
    "HTA1": ["C", "G"],
    "HTB1": ["D", "H"],
    "CBF1": ["K", "L"],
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


def pick_clade_centromeres(atlas, genus):
    # one ancestral and one elongated centromere for the whole genus, not one per species
    # holding the DNA still and swapping the protein is the comparison Helsen et al. made
    # when they put Jamesozyma Cbf1 variants into S. cerevisiae against a short and a long
    # centromere, and it is the comparison this benchmark is about
    g = atlas[atlas["Species"].str.startswith(genus)].dropna(subset=["CDEII_Length"])
    if g.empty:
        return None
    # the cut comes from one value per species, its median
    # pooling every centromere of every species smears the boundary, because each species
    # sits a base pair or two away from its neighbours, and the step between the two
    # classes then looks smaller than it is
    medians = np.sort(g.groupby("Species")["CDEII_Length"].median().values)
    gaps = np.diff(medians)
    big = np.where(gaps >= 8)[0]
    if len(big) == 0:
        return None
    cut = medians[big[int(np.argmax(gaps[big]))]]
    # individual centromeres are then sorted by that cut, so a genome carrying both
    # classes contributes to both pools
    short_pool = g[g["CDEII_Length"] <= cut]
    long_pool = g[g["CDEII_Length"] > cut]
    if short_pool.empty or long_pool.empty:
        return None
    # the one closest to the middle of its own class, so neither is an oddity
    def middle(pool):
        target = pool["CDEII_Length"].median()
        return pool.loc[(pool["CDEII_Length"] - target).abs().idxmin()]

    return middle(short_pool), middle(long_pool)


def load_histones():
    ref = read_fasta(path("data", "interim", "queries.faa"))
    return ref


def species_sequence(gene, species):
    f = path("data", "interim", "orthologs", "%s.faa" % gene)
    if not os.path.exists(f):
        return None
    seq = read_fasta(f).get(species.replace(" ", "_"))
    # an X comes from a run of N in the assembly, which the reading frame was read straight
    # through, so the protein is pieced together across a gap and is treated as missing
    # (J. rosinii H2A came out as two H2A halves with seven X between them)
    if seq is not None and "X" in seq:
        return None
    return seq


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
    at = (dna_seq.upper().count("A") + dna_seq.upper().count("T")) / max(1, len(dna_seq))
    return name, af3, round(at, 4)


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
    # the two real centromeres of the discovery genus, used for every species in it
    clade = pick_clade_centromeres(atlas, DISCOVERY_GENUS)
    if clade is None:
        raise SystemExit("the %s genus does not hold two CDEII length classes, so there is "
                         "no ancestral and elongated pair to test" % DISCOVERY_GENUS)
    anc_row, long_row = clade
    print("  the DNA is held still for every bundle, both sequences are real centromeres")
    print("    ancestral  %3d bp CDEII, from %s" % (anc_row["CDEII_Length"], anc_row["Species"]))
    print("    elongated  %3d bp CDEII, from %s" % (long_row["CDEII_Length"], long_row["Species"]))
    variants = {
        "ancestral_cdeii": (str(anc_row["CEN"]), float(anc_row["CDEII_Length"]), anc_row["Species"]),
        "elongated_cdeii": (str(long_row["CEN"]), float(long_row["CDEII_Length"]), long_row["Species"]),
    }
    variants["scrambled_cdeii"] = (
        scramble_keeping_at(str(long_row["CEN"]), RANDOM_SEED),
        float(long_row["CDEII_Length"]),
        "%s, letters shuffled" % long_row["Species"],
    )

    rows = []
    for species in wanted:
        proteins, substituted = {}, []
        for gene in CHAIN_IDS:
            seq = species_sequence(gene, species)
            if seq is None:
                seq = ref.get(gene)
                if seq is None:
                    continue
                substituted.append(gene)
            proteins[gene] = seq
        if "CSE4" not in proteins or "CSE4" in substituted:
            print("  %-34s no Cse4 sequence of its own, skipped" % species)
            continue

        for variant, (dna, cdeii_len, origin) in variants.items():
            if not isinstance(dna, str) or len(dna) < 40:
                continue
            name, af3, at = build_bundle(species, variant, dna, proteins, substituted)
            with open(os.path.join(af3_dir, name + ".json"), "w") as fh:
                json.dump(af3, fh, indent=1)
            write_boltz(name, af3, boltz_dir)
            rows.append({
                "species": species, "variant": variant, "bundle": name,
                "dna_length": len(dna), "cdeii_length": cdeii_len, "dna_from": origin,
                "dna_at_fraction": at,
                "substituted_chains": ",".join(substituted),
                "protein_chains": len([e for e in af3["sequences"] if "protein" in e]) * 2,
            })
        print("  %-34s three bundles with its own Cse4%s"
              % (species, ", Cbf1 borrowed from S. cerevisiae" if "CBF1" in substituted else ""))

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
    print("  the yaml files carry no alignments, so run boltz with --use_msa_server")
    log_resources("05_prepare_af3_boltz_inputs", started, "%d bundles" % len(d))


if __name__ == "__main__":
    main()
