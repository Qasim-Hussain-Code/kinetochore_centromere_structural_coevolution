#!/usr/bin/env python3
# works out which residues of each kinetochore protein touch centromeric DNA,
# turns that into a few numbers per species, fits them on one genus and then freezes them
# runs in about 20 s on our laptop
#
# the order of work matters here and is the whole point of the benchmark
#   the DNA contacts come from experimental structures, not from predictions
#   the model is fitted on the Jamesozyma genus and nothing else
#   the fitted model is written to models/frozen_signature.json and never fitted again
#   every other clade is scored by loading that file
#
# usage:
#   python scripts/03_interface_and_frozen_model.py --stage all
#   python scripts/03_interface_and_frozen_model.py --stage interface

import argparse
import gzip
import hashlib
import json
import os
import time

import numpy as np
import pandas as pd

from lib_kcsc import (
    AA3,
    CHARGE,
    MAX_ASA,
    RADICAL_CUTOFF,
    TARGETS,
    ancestral_lengths,
    discrete_genus_roots,
    ensure_dir,
    genus_root_without_self,
    entropy_of,
    grantham,
    log_resources,
    commonest,
    nei_gojobori,
    path,
    read_fasta,
    read_tree_newick,
)

CONTACT_CUTOFF = 5.0
# every template is a budding yeast complex, so the right chain matches almost exactly
# these two bars keep an unrelated chain from being taken for one of our proteins
MIN_CHAIN_IDENTITY = 0.90
MIN_CHAIN_COVERAGE = 0.70
# Mif2 is only modelled as a 22 residue peptide in 6QLD, so the shortest chain we accept
# has to be short enough to let that through
MIN_CHAIN_LENGTH = 15
SENSITIVITY_CUTOFFS = [4.0, 6.0]
DISCOVERY_GENUS = "Jamesozyma"
LENGTH_JUMP = 8.0
MINOR_CLASS_MIN = 0.15
RANDOM_SEED = 20261206

# which structures to look in for which protein, decided before any of this was run
# the reasons are written out in docs/analysis_plan.md
TEMPLATES = {
    "CSE4": ["6qld", "8ow0", "6uph", "7k78"],
    "MIF2": ["6qld"],
    "CBF1": ["8ow0", "8ovw", "8ow1"],
    "NDC10": ["6gys", "8ow1"],
    "CEP3": ["6gys", "8ow1"],
    "HHT1": ["7k7g"],
    "HHT2": ["7k7g"],
}

################## reading the structures ##################
def load_structure(cif_gz):
    import gemmi

    with gzip.open(cif_gz, "rt") as fh:
        text = fh.read()
    st = gemmi.read_structure_string(text)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    st.remove_waters()
    return st


def chain_sequence(chain):
    letters, numbers = [], []
    for res in chain:
        if res.name in AA3:
            letters.append(AA3[res.name])
            numbers.append(res.seqid.num)
    return "".join(letters), numbers


def is_dna_residue(name):
    return name in ("DA", "DT", "DG", "DC", "DU", "DI")


def map_to_reference(struct_seq, ref_seq):
    # line the chain up with the reference protein so that a residue in the structure
    # can be given its number in the S. cerevisiae sequence
    # every template here is a S. cerevisiae complex, so a real match is almost exact
    # we report identity over the aligned part and how much of the chain was aligned at all,
    # and both have to be high before a chain is accepted as this protein
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    try:
        aln = aligner.align(struct_seq, ref_seq)[0]
    except (ValueError, IndexError, KeyError):
        return {}, 0.0, 0.0
    mapping = {}
    same = aligned = 0
    for (s0, s1), (r0, r1) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(s1 - s0):
            mapping[s0 + k] = r0 + k
            aligned += 1
            if struct_seq[s0 + k] == ref_seq[r0 + k]:
                same += 1
    identity = same / max(1, aligned)
    coverage = aligned / max(1, len(struct_seq))
    return mapping, identity, coverage


def stage_interface(ref_proteins):
    print("")
    print("################## DNA contacts in the experimental structures ##################")
    import gemmi

    rows, surface_rows = [], []
    for gene, pdb_ids in TEMPLATES.items():
        ref = ref_proteins[gene]
        for pdb_id in pdb_ids:
            cif = path("data", "structures", "%s.cif.gz" % pdb_id)
            if not os.path.exists(cif):
                print("  %s is missing, skipped" % pdb_id)
                continue
            st = load_structure(cif)
            model = st[0]

            # find the chains that are this protein, by how well they match the reference
            best = []
            for chain in model:
                seq, _nums = chain_sequence(chain)
                if len(seq) < MIN_CHAIN_LENGTH:
                    continue
                mapping, ident, cover = map_to_reference(seq, ref)
                if ident >= MIN_CHAIN_IDENTITY and cover >= MIN_CHAIN_COVERAGE:
                    best.append((chain.name, ident, mapping))
            if not best:
                print("  %-6s %s no chain matches, skipped" % (gene, pdb_id.upper()))
                continue

            n_dna = sum(1 for chain in model for res in chain if is_dna_residue(res.name))
            if n_dna == 0:
                print("  %-6s %s holds no DNA, skipped" % (gene, pdb_id.upper()))
                continue

            # a neighbour search rather than every atom against every other atom
            # these complexes have tens of thousands of atoms, so the direct way is far too slow
            search_radius = max(SENSITIVITY_CUTOFFS + [CONTACT_CUTOFF]) + 0.5
            ns = gemmi.NeighborSearch(st, search_radius).populate()
            # relative solvent accessibility, computed on the protein chains only
            rsa = sasa_by_residue(model, [c for c, _i, _m in best])

            for chain_name, ident, mapping in best:
                chain = model[chain_name]
                seq, nums = chain_sequence(chain)
                res_index = -1
                for res in chain:
                    if res.name not in AA3:
                        continue
                    res_index += 1
                    ref_pos = mapping.get(res_index)
                    if ref_pos is None:
                        continue
                    # the closest this residue gets to any DNA atom
                    dmin = 1e9
                    for atom in res:
                        if atom.element == gemmi.Element("H"):
                            continue
                        for mark in ns.find_atoms(atom.pos, "\0", radius=search_radius):
                            cra = mark.to_cra(model)
                            if not is_dna_residue(cra.residue.name):
                                continue
                            d = atom.pos.dist(cra.atom.pos)
                            if d < dmin:
                                dmin = d
                    aa = AA3[res.name]
                    key = (chain_name, res.seqid.num)
                    # where the residue sits, so control 3 can draw connected surface patches
                    ca = res.find_atom("CA", "*")
                    at = ca.pos if ca else res[0].pos
                    rows.append({
                        "gene": gene, "pdb": pdb_id.upper(), "chain": chain_name,
                        "struct_resnum": res.seqid.num, "ref_pos": ref_pos + 1,
                        "residue": aa, "min_dna_distance": round(min(dmin, 99.9), 2),
                        "rsa": round(rsa.get(key, float("nan")), 3) if key in rsa else np.nan,
                        "chain_identity": round(ident, 3),
                        "x": round(at.x, 2), "y": round(at.y, 2), "z": round(at.z, 2),
                    })
            print("  %-6s %s %d chain(s): %s"
                  % (gene, pdb_id.upper(), len(best),
                     ", ".join("%s at %.0f%%" % (c, i * 100) for c, i, _m in best)))

    d = pd.DataFrame(rows)
    if d.empty:
        raise SystemExit("no structural contacts were found at all, something is wrong")
    d.to_csv(path("data", "interim", "structure_residues.tsv"), sep="\t", index=False)

    # the frozen interface is the union over templates, per protein
    out = []
    for gene, g in d.groupby("gene"):
        contact = sorted(set(g.loc[g["min_dna_distance"] <= CONTACT_CUTOFF, "ref_pos"]))
        covered = sorted(set(g["ref_pos"]))
        out.append({"gene": gene, "interface_positions": len(contact),
                    "positions_resolved": len(covered),
                    "reference_length": len(ref_proteins[gene]),
                    "positions": ",".join(str(p) for p in contact)})
        print("  %-6s %3d contacting residues out of %3d resolved, protein is %d long"
              % (gene, len(contact), len(covered), len(ref_proteins[gene])))
    iface = pd.DataFrame(out)
    iface.to_csv(path("results", "interface_residues.tsv"), sep="\t", index=False)

    # the same count at a tighter and a looser cutoff, for the record only
    sens = []
    for cut in SENSITIVITY_CUTOFFS + [CONTACT_CUTOFF]:
        for gene, g in d.groupby("gene"):
            sens.append({"cutoff_angstrom": cut, "gene": gene,
                         "interface_positions": int(g.loc[g["min_dna_distance"] <= cut, "ref_pos"].nunique())})
    pd.DataFrame(sens).sort_values(["gene", "cutoff_angstrom"]).to_csv(
        path("results", "interface_cutoff_sensitivity.tsv"), sep="\t", index=False)
    return iface


VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}
PROBE = 1.4
SPHERE_POINTS = 96


def unit_sphere(n=SPHERE_POINTS):
    # points spread evenly over a sphere, the golden spiral arrangement
    k = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1.0 - 2.0 * k / n)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * k
    return np.stack([np.cos(theta) * np.sin(phi),
                     np.sin(theta) * np.sin(phi),
                     np.cos(phi)], axis=1)


def sasa_by_residue(model, chain_names):
    # Shrake and Rupley rolling ball, one chain at a time
    # each chain is measured on its own, so a residue buried in the fold of that chain
    # counts as buried and a residue facing the solvent counts as exposed
    # the DNA and the other subunits are left out on purpose, otherwise every residue
    # we care about would look buried by the very DNA we are measuring against
    from scipy.spatial import cKDTree

    sphere = unit_sphere()
    out = {}
    for chain_name in chain_names:
        chain = model[chain_name]
        coords, radii, owner = [], [], []
        for res in chain:
            if res.name not in AA3:
                continue
            for atom in res:
                el = atom.element.name.upper()
                if el == "H":
                    continue
                coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                radii.append(VDW.get(el, 1.70))
                owner.append(res.seqid.num)
        if not coords:
            continue
        coords = np.asarray(coords)
        radii = np.asarray(radii)
        owner = np.asarray(owner)
        tree = cKDTree(coords)
        reach = float(radii.max() + radii.max() + 2 * PROBE)
        per_atom = np.zeros(len(coords))
        for i in range(len(coords)):
            ri = radii[i] + PROBE
            test = coords[i] + ri * sphere
            near = [j for j in tree.query_ball_point(coords[i], reach) if j != i]
            free = np.ones(len(test), dtype=bool)
            for j in near:
                rj = radii[j] + PROBE
                d2 = ((test - coords[j]) ** 2).sum(axis=1)
                free &= d2 > rj * rj
            per_atom[i] = 4.0 * np.pi * ri * ri * free.mean()
        for num in np.unique(owner):
            area = per_atom[owner == num].sum()
            res_name = None
            for res in chain:
                if res.seqid.num == num and res.name in AA3:
                    res_name = AA3[res.name]
                    break
            if res_name is None:
                continue
            out[(chain_name, int(num))] = area / MAX_ASA.get(res_name, 200.0)
    return out


################## labels from the centromere atlas ##################
def length_classes(values, gap=LENGTH_JUMP):
    v = np.sort(np.asarray(values, dtype=float))
    cuts = np.where(np.diff(v) >= gap)[0]
    return [grp for grp in np.split(v, cuts + 1) if len(grp)]


def stage_labels():
    print("")
    print("################## the centromere labels ##################")
    atlas = pd.read_csv(path("data", "interim", "centromeres.tsv"), sep="\t")
    rows = []
    for sp, g in atlas.groupby("Species"):
        lengths = g["CDEII_Length"].dropna().values
        if len(lengths) == 0:
            continue
        cl = length_classes(lengths)
        cl_by_size = sorted(cl, key=lambda a: -len(a))
        minor = sum(len(a) for a in cl_by_size[1:]) / len(lengths)
        rows.append({
            "species": sp, "genus": sp.split()[0], "centromeres": len(lengths),
            "cdeii_median": float(np.median(lengths)),
            "cdeii_classes": len(cl), "minor_class_fraction": round(minor, 3),
            "cdeii_at": float(g["CDEII_AT"].median()) if "CDEII_AT" in g else np.nan,
        })
    d = pd.DataFrame(rows)

    # what CDEII length the genus started from, one number per genus
    #
    # the comparison stays inside the genus on purpose. across the whole family CDEII runs
    # from 30 to 193 bp, so an estimate drawn from the whole tree gets pulled around by
    # distant relatives. inside a genus the length barely moves, which is what makes a
    # species that has moved stand out.
    #
    # the nearest relatives alone are not enough either. J. spencerorum sits next to
    # J. jinghongensis, which is itself halfway through the same transition, so a
    # comparison with the sister branch alone would hide exactly what we are looking for.
    #
    # the genus root is worked out from every species of the genus, the one being labelled
    # among them, so a species that moved pulls the root a little towards itself.
    # the same root with each species left out is written next to it, and the labels it
    # would give are counted in results/label_sensitivity.tsv
    #
    # length is handled on a log scale, which is how a brownian walk on a size behaves
    tree_file = path("results", "species_tree.treefile")
    if os.path.exists(tree_file):
        # one ancestral length per genus, taken at the node where that genus last shared
        # an ancestor, and every species in the genus is compared with that same number
        # step 07 calls the same function on the tree Helsen et al. published
        tree = read_tree_newick(tree_file)
        key = [s.replace(" ", "_") for s in d["species"]]
        whole_tree, genus_root = ancestral_lengths(tree, dict(zip(key, d["cdeii_median"])))
        without_self = genus_root_without_self(tree, dict(zip(key, d["cdeii_median"])))

        # a genus with one species has no ancestral state of its own, so the whole tree
        # has to answer for it, and those species are marked so a reader can see which
        # ones could not be checked against a relative in the same genus
        whole = [whole_tree.get(k, np.nan) for k in key]
        d["ancestral_median_whole_tree"] = whole
        d["ancestral_from_genus_root"] = [genus_root.get(k, np.nan) for k in key]
        d["only_species_in_genus"] = d["ancestral_from_genus_root"].isna()
        # a genus of one falls back on the whole tree here too, as it does for the label
        d["ancestral_from_genus_root_without_self"] = [
            without_self.get(k, w if r.only_species_in_genus else np.nan)
            for k, w, r in zip(key, whole, d.itertuples())]

        # a second reading of the genus roots, for the sensitivity table only. CDEII length
        # falls into 10 bp classes and the class at each genus root is reconstructed on the
        # whole tree, once with lineages that step one class at a time and once with lineages
        # that may jump to any class. the brownian root averages a genus, and in Lachancea it
        # lands between the two regimes. the model that fits the data better is used
        medians = dict(zip(key, d["cdeii_median"]))
        fits = {}
        for name, jumps in (("steps", False), ("jumps", True)):
            fits[name] = discrete_genus_roots(tree, medians, jumps=jumps)
        better = max(fits, key=lambda m: fits[m][2])
        roots = fits[better][0]
        d["ancestral_discrete_model"] = d["genus"].map(lambda g: roots.get(g, (np.nan, 0))[0])
        # the brownian root the main label uses, the whole tree for a genus of one
        brownian = {}
        for g, r, w in zip(d["genus"], d["ancestral_from_genus_root"], whole):
            brownian.setdefault(g, r if r == r else w)
        pd.DataFrame([{"genus": g, "brownian_genus_root": brownian.get(g, np.nan),
                       "steps_root": fits["steps"][0][g][0], "steps_probability": fits["steps"][0][g][1],
                       "jumps_root": fits["jumps"][0][g][0], "jumps_probability": fits["jumps"][0][g][1]}
                      for g in sorted(fits["jumps"][0])]).to_csv(
            path("results", "genus_roots_discrete.tsv"), sep="\t", index=False)
        print("  the discrete models fit with log likelihood %.1f in steps and %.1f with jumps,"
              % (fits["steps"][2], fits["jumps"][2]))
        print("  so the %s model gives the second set of genus roots" % better)
        outside = [r.ancestral_from_genus_root if r.ancestral_from_genus_root ==
                   r.ancestral_from_genus_root else w
                   for r, w in zip(d.itertuples(), whole)]

        d["ancestral_median"] = outside
        missing = int(pd.isna(d["ancestral_median"]).sum())
        if missing:
            print("  %d species are not in the tree, their genus median is used instead" % missing)
            fallback = d.groupby("genus")["cdeii_median"].transform("median")
            d["ancestral_median"] = d["ancestral_median"].fillna(fallback)
        source = "brownian motion on log length, the state at each genus root"
    else:
        print("  there is no species tree yet, so the genus median stands in for the ancestor")
        d["ancestral_median"] = d.groupby("genus")["cdeii_median"].transform("median")
        d["ancestral_median_whole_tree"] = np.nan
        d["ancestral_from_genus_root"] = np.nan
        d["only_species_in_genus"] = False
        source = "genus median"

    d["delta_from_ancestral"] = d["cdeii_median"] - d["ancestral_median"]
    bimodal = (d["cdeii_classes"] > 1) & (d["minor_class_fraction"] >= MINOR_CLASS_MIN)
    shifted = d["delta_from_ancestral"].abs() >= LENGTH_JUMP
    d["label_class"] = np.where(bimodal, "bimodal", np.where(shifted, "transitioned", "ancestral"))
    d["transition_state"] = (d["label_class"] != "ancestral").astype(int)
    # the second endpoint, any within genome length variation at all
    d["length_tolerance"] = (d["cdeii_classes"] > 1).astype(int)

    # how much the label depends on which ancestral state is used
    # the three estimates answer slightly different questions and they disagree, so the
    # counts are written out rather than left for a reader to wonder about
    # each species' label under the other two is kept as well, so step 08 can score the
    # same frozen model against them
    sens = []
    for name, col, keep_as in (
            ("genus root, used for the label", "ancestral_median", None),
            ("whole tree, species left out", "ancestral_median_whole_tree",
             "transition_state_whole_tree"),
            ("genus root, species left out", "ancestral_from_genus_root_without_self",
             "transition_state_genus_root_without_self"),
            ("genus root, 10 bp classes on the whole tree", "ancestral_discrete_model",
             "transition_state_discrete_model"),
            ("plain genus median", None, "transition_state_genus_median")):
        if col is None:
            anc = d.groupby("genus")["cdeii_median"].transform("median")
        elif col in d.columns:
            anc = d[col]
        else:
            continue
        shifted = (d["cdeii_median"] - anc).abs() >= LENGTH_JUMP
        positive = bimodal | shifted
        if keep_as:
            d[keep_as] = positive.astype(int)
        sens.append({"ancestral_state": name,
                     "species_shifted": int(shifted.sum()),
                     "species_bimodal": int(bimodal.sum()),
                     "species_positive": int(positive.sum()),
                     "positive_in_discovery_clade":
                         int(positive[d["genus"] == DISCOVERY_GENUS].sum())})
    pd.DataFrame(sens).to_csv(path("results", "label_sensitivity.tsv"), sep="\t", index=False)

    d.to_csv(path("results", "labels.tsv"), sep="\t", index=False)
    print("  ancestral state taken from the %s" % source)
    print("  how the count moves with the ancestral state used:")
    for r in sens:
        print("    %-30s %3d positive, %d of them in the discovery clade"
              % (r["ancestral_state"], r["species_positive"],
                 r["positive_in_discovery_clade"]))
    print("  %d species: %s" % (len(d), ", ".join(
        "%d %s" % (int(v), k) for k, v in d["label_class"].value_counts().items())))
    print("  the second endpoint, genomes holding more than one length class: %d of %d"
          % (int(d["length_tolerance"].sum()), len(d)))
    print("  discovery clade %s: %d species, %d of them positive"
          % (DISCOVERY_GENUS, int((d["genus"] == DISCOVERY_GENUS).sum()),
             int(d.loc[d["genus"] == DISCOVERY_GENUS, "transition_state"].sum())))
    return d


################## features ##################
def stage_features(iface, labels, aln_dir=None, out_file=None):
    # analysis E of step 08 calls this again on the alignments of the second search,
    # with its own folder and output file. the run itself uses the defaults
    aln_dir = aln_dir or path("data", "interim", "alignments")
    out_file = out_file or path("data", "interim", "features.tsv")
    print("")
    print("################## turning the interface into numbers ##################")
    # Mif2 has no contacting residue at all, so its position list comes back empty
    iface_pos = {r.gene: [int(x) for x in str(r.positions).split(",") if x.strip().isdigit()]
                 for r in iface.itertuples()}
    label_name = {sp.replace(" ", "_"): sp for sp in labels["species"]}

    per_species = {}
    for gene in sorted(set(list(TARGETS) + ["HHT1", "HHT2"])):
        faa = os.path.join(aln_dir, "%s.aln.faa" % gene)
        fna = os.path.join(aln_dir, "%s.aln.fna" % gene)
        if not os.path.exists(faa):
            print("  %-6s no alignment, skipped" % gene)
            continue
        aln = read_fasta(faa)
        codon_aln = read_fasta(fna) if os.path.exists(fna) else {}
        if "Saccharomyces_cerevisiae" not in aln:
            print("  %-6s S. cerevisiae is not in the alignment, skipped" % gene)
            continue

        # where does each reference position sit in the alignment
        sc = aln["Saccharomyces_cerevisiae"]
        col_of_ref = {}
        ref_pos = 0
        for col, ch in enumerate(sc):
            if ch != "-":
                ref_pos += 1
                col_of_ref[ref_pos] = col
        want = [p for p in iface_pos.get(gene, []) if p in col_of_ref]
        iface_cols = [col_of_ref[p] for p in want]
        other_cols = [c for c in range(len(sc)) if c not in set(iface_cols)]
        if not iface_cols:
            print("  %-6s none of its interface residues map into the alignment, skipped" % gene)
            continue

        # the ancestral residue at each column is the commonest one in the genus
        # labels are never used for this, so no label information can leak into a feature
        species_list = [s for s in aln if s != ""]
        genus_of = {s: s.split("_")[0] for s in species_list}
        by_genus = {}
        for s in species_list:
            by_genus.setdefault(genus_of[s], []).append(s)
        family_consensus = {}
        for col in iface_cols:
            column = [aln[s][col] for s in species_list]
            family_consensus[col] = commonest(column)

        entropies = {}
        for col in iface_cols:
            entropies[col] = entropy_of([aln[s][col] for s in species_list])

        for s in species_list:
            genus = genus_of[s]
            mates = [m for m in by_genus[genus] if m != s]
            radical = charge = n_used = 0
            conserved_hits = 0.0
            for col in iface_cols:
                here = aln[s][col]
                if here == "-":
                    continue
                if len(mates) >= 2:
                    column = [aln[m][col] for m in mates]
                    anc = commonest(column)
                else:
                    anc = family_consensus[col]
                if anc == "-":
                    anc = family_consensus[col]
                n_used += 1
                if here != anc:
                    if grantham(anc, here) >= RADICAL_CUTOFF:
                        radical += 1
                    charge += CHARGE.get(here, 0) - CHARGE.get(anc, 0)
                    # a change at a position the rest of the clade holds still counts for
                    # more than a change at a position that moves about anyway
                    conserved_hits += 1.0 - entropies[col]
            if n_used == 0:
                continue

            gaps = 0
            for col in iface_cols:
                lo, hi = max(0, col - 5), min(len(sc), col + 6)
                window = aln[s][lo:hi]
                gaps += window.count("-") > 0
            conserved_shift = conserved_hits / n_used

            # dN/dS at the interface against the rest of the same protein
            # the comparison is against the commonest codon among the other species of the
            # genus rather than against one picked relative, so the number does not depend
            # on which relative happens to come first in the file
            ratio = np.nan
            mates_with_codons = [m for m in mates if m in codon_aln]
            if s in codon_aln and mates_with_codons:
                def consensus(cols):
                    mine, theirs = [], []
                    for c in cols:
                        my_codon = codon_aln[s][c * 3 : c * 3 + 3]
                        their = [codon_aln[m][c * 3 : c * 3 + 3] for m in mates_with_codons]
                        their = [t for t in their if "-" not in t and len(t) == 3]
                        if len(my_codon) != 3 or "-" in my_codon or not their:
                            continue
                        mine.append(my_codon)
                        theirs.append(commonest(their))
                    return "".join(mine), "".join(theirs)

                try:
                    a1, b1 = consensus(iface_cols)
                    a2, b2 = consensus(other_cols)
                    pn1, ps1 = nei_gojobori(a1, b1)
                    pn2, ps2 = nei_gojobori(a2, b2)
                    r1 = pn1 / ps1 if ps1 and ps1 > 0 else np.nan
                    r2 = pn2 / ps2 if ps2 and ps2 > 0 else np.nan
                    if r1 == r1 and r2 == r2 and r2 > 0:
                        ratio = r1 / r2
                except (ValueError, ZeroDivisionError):
                    ratio = np.nan

            # the name goes back through the label table, because turning every underscore
            # into a space breaks names that carry one of their own, like Arxiozyma sp. VP_05
            name = label_name.get(s, s.replace("_", " "))
            rec = per_species.setdefault(name, {"species": name})
            rec["%s_radical_frac" % gene] = radical / n_used
            rec["%s_net_charge_shift" % gene] = charge
            rec["%s_conserved_site_shift" % gene] = conserved_shift
            rec["%s_indel_burden" % gene] = gaps / len(iface_cols)
            rec["%s_interface_dnds_ratio" % gene] = ratio

        print("  %-6s %d species, %d interface residues in the alignment"
              % (gene, len(species_list), len(iface_cols)))

    feat = pd.DataFrame(list(per_species.values()))

    # the five features of the frozen model are the kinetochore proteins pooled together
    for base in ("radical_frac", "net_charge_shift", "conserved_site_shift",
                 "indel_burden", "interface_dnds_ratio"):
        cols = ["%s_%s" % (g, base) for g in TARGETS if "%s_%s" % (g, base) in feat.columns]
        if cols:
            feat[base] = feat[cols].mean(axis=1, skipna=True)
    # the same five numbers for canonical H3, which is the negative control protein
    for base in ("radical_frac", "net_charge_shift", "conserved_site_shift",
                 "indel_burden", "interface_dnds_ratio"):
        cols = ["%s_%s" % (g, base) for g in ("HHT1", "HHT2") if "%s_%s" % (g, base) in feat.columns]
        if cols:
            feat["h3_%s" % base] = feat[cols].mean(axis=1, skipna=True)

    merged = labels.merge(feat, on="species", how="inner")
    merged.to_csv(out_file, sep="\t", index=False)
    print("  %d species have both a label and a full set of features" % len(merged))
    lost = sorted(set(labels["species"]) - set(merged["species"]))
    if lost:
        print("  %d labelled species have no orthologues to build features from: %s"
              % (len(lost), ", ".join(lost)))
    return merged


################## fitting once, then freezing ##################
FEATURES = ["radical_frac", "net_charge_shift", "conserved_site_shift",
            "indel_burden", "interface_dnds_ratio"]


def discovery_matrix(data):
    # the discovery clade with every feature filled in and standardised
    train = data[data["genus"] == DISCOVERY_GENUS].copy()
    X = train[FEATURES].astype(float)
    # a missing feature is filled with the clade mean, and the value used is written down
    fill = X.mean(numeric_only=True)
    X = X.fillna(fill)
    mean, sd = X.mean(), X.std(ddof=0).replace(0, 1.0)
    Z = (X - mean) / sd
    return train, fill, mean, sd, Z


def matrix_sha256(Z):
    return hashlib.sha256(Z.round(6).to_csv(index=False).encode()).hexdigest()


def stage_fit(data):
    print("")
    print("################## fitting on the discovery clade and freezing ##################")
    from sklearn.linear_model import LogisticRegression

    out_file = path("models", "frozen_signature.json")
    if os.path.exists(out_file):
        frozen = json.load(open(out_file))
        print("  models/frozen_signature.json is already here, so nothing is refitted")
        print("  delete that file by hand if you really mean to fit again")
        # check that the discovery features built on this run are the ones the model was fitted on
        if matrix_sha256(discovery_matrix(data)[4]) == frozen.get("training_matrix_sha256"):
            print("  the discovery features built on this run match the ones the model was fitted on")
        else:
            print("  warning: the discovery features built on this run differ from the ones the "
                  "model was fitted on, so the scores will not match ours exactly")
        return frozen

    train, fill, mean, sd, Z = discovery_matrix(data)
    print("  the discovery clade has %d species and %d of them are positive"
          % (len(train), int(train["transition_state"].sum())))
    if train["transition_state"].nunique() < 2:
        raise SystemExit("the discovery clade has only one class, nothing can be fitted")

    y = train["transition_state"].values

    model = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000,
                               random_state=RANDOM_SEED)
    model.fit(Z, y)
    scores = model.predict_proba(Z)[:, 1]

    # the threshold is the one that works best on the discovery clade, by Youden's J
    # the candidates are the scores themselves, unrounded. rounded to four places, the
    # lowest positive score went up past itself and the best cut was never tried
    best_t, best_j = 0.5, -1.0
    for t in np.unique(scores):
        pred = (scores >= t).astype(int)
        tp = int(((pred == 1) & (y == 1)).sum())
        fn = int(((pred == 0) & (y == 1)).sum())
        fp = int(((pred == 1) & (y == 0)).sum())
        tn = int(((pred == 0) & (y == 0)).sum())
        sens = tp / max(1, tp + fn)
        spec = tn / max(1, tn + fp)
        if sens + spec - 1 > best_j:
            best_j, best_t = sens + spec - 1, float(t)

    frozen = {
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "discovery_genus": DISCOVERY_GENUS,
        "discovery_species": sorted(train["species"].tolist()),
        "features": FEATURES,
        "contact_cutoff_angstrom": CONTACT_CUTOFF,
        "scaler_mean": {k: float(v) for k, v in mean.items()},
        "scaler_sd": {k: float(v) for k, v in sd.items()},
        "fill_values": {k: float(v) for k, v in fill.items()},
        "coefficients": {f: float(c) for f, c in zip(FEATURES, model.coef_[0])},
        "intercept": float(model.intercept_[0]),
        "threshold": best_t,
        "youden_j_on_discovery": float(best_j),
        "random_seed": RANDOM_SEED,
        "training_matrix_sha256": matrix_sha256(Z),
        "note": "fitted once on the discovery clade, never refitted",
    }
    ensure_dir(path("models"))
    with open(out_file, "w") as fh:
        json.dump(frozen, fh, indent=1)
    print("  written to models/frozen_signature.json")
    print("  threshold %.3f, Youden J %.2f on the clade it was fitted on" % (best_t, best_j))
    for f, c in frozen["coefficients"].items():
        print("    %-26s %+.3f" % (f, c))
    return frozen


def score_with_frozen(frozen, data):
    X = data[frozen["features"]].astype(float)
    for f in frozen["features"]:
        X[f] = X[f].fillna(frozen["fill_values"].get(f, 0.0))
    Z = (X - pd.Series(frozen["scaler_mean"])) / pd.Series(frozen["scaler_sd"])
    lin = frozen["intercept"] + sum(
        Z[f] * frozen["coefficients"][f] for f in frozen["features"])
    return 1.0 / (1.0 + np.exp(-lin))


def stage_score(frozen, data):
    print("")
    print("################## scoring the clades it never saw ##################")
    d = data.copy()
    d["frozen_score"] = score_with_frozen(frozen, d)
    d["frozen_call"] = (d["frozen_score"] >= frozen["threshold"]).astype(int)

    discovery = set(frozen["discovery_species"])
    outgroups = {"Wickerhamomyces anomalus", "Candida albicans", "Pichia kudriavzevii",
                 "Yarrowia lipolytica"}
    def split_of(sp):
        if sp in discovery:
            return "discovery"
        if sp in outgroups or sp.startswith("Hanseniaspora"):
            return "cross_clade"
        return "held_out_budding_yeast"
    d["split"] = [split_of(s) for s in d["species"]]

    # a held out species that lacks one of the proteins with a DNA interface is not scored
    # the plan says an orthologue that cannot be recovered is not imputed, and pooling the
    # features over the proteins that are left is a way of imputing it. its score is still
    # written down, so the table shows what the model would have said
    with_interface = [g for g in TARGETS if "%s_radical_frac" % g in d.columns]
    d["proteins_missing"] = [
        ",".join(g for g in with_interface if r["%s_radical_frac" % g] != r["%s_radical_frac" % g])
        for _i, r in d.iterrows()]
    lacking = (d["proteins_missing"] != "") & (d["split"] != "discovery")
    d.loc[lacking, "split"] = "missing_protein"
    d.to_csv(path("results", "frozen_scores.tsv"), sep="\t", index=False)
    for name, g in d.groupby("split"):
        print("  %-24s %3d species, %2d positive" % (name, len(g), int(g["transition_state"].sum())))
    if not (d["split"] == "cross_clade").any():
        print("  cross_clade                0 species")
        print("")
        print("  there is no cross clade test to run, and this is a limit of the published data")
        print("  rather than of the pipeline. CDEII length is only annotated for the 133")
        print("  Saccharomycetaceae of the centromere atlas, so the outgroup species and the")
        print("  Hanseniaspora and Mucor genomes have nothing to be scored against. many of")
        print("  them have few of the five proteins anyway, data/interim/ortholog_table.tsv")
        print("  lists what was found in each genome")
    return d


def main():
    ap = argparse.ArgumentParser(description="map the DNA interface, build the features and freeze the model")
    ap.add_argument("--stage", default="all",
                    choices=["all", "interface", "labels", "features", "fit", "score"])
    args = ap.parse_args()
    started = time.time()

    ref = read_fasta(path("data", "interim", "queries.faa"))
    iface = None
    if args.stage in ("all", "interface"):
        iface = stage_interface(ref)
    if iface is None and os.path.exists(path("results", "interface_residues.tsv")):
        iface = pd.read_csv(path("results", "interface_residues.tsv"), sep="\t")

    labels = None
    if args.stage in ("all", "labels"):
        labels = stage_labels()
    if labels is None and os.path.exists(path("results", "labels.tsv")):
        labels = pd.read_csv(path("results", "labels.tsv"), sep="\t")

    data = None
    if args.stage in ("all", "features"):
        data = stage_features(iface, labels)
    if data is None and os.path.exists(path("data", "interim", "features.tsv")):
        data = pd.read_csv(path("data", "interim", "features.tsv"), sep="\t")

    if args.stage in ("all", "fit", "score"):
        frozen = stage_fit(data)
        if args.stage in ("all", "score"):
            stage_score(frozen, data)

    log_resources("03_interface_and_frozen_model", started, "stage %s" % args.stage)


if __name__ == "__main__":
    main()
