#!/usr/bin/env python3
# collects everything the benchmark starts from, which took 35 s on our home connection
# four kinds of input come down here
#   the centromere tables published with Helsen et al. 2026
#   the assembly records of every species from NCBI, including the quality numbers
#   the cryo-EM and crystal structures from the PDB that place a protein against DNA
#   the species tree and aBSREL results Helsen et al. put on figshare, for comparison only
# every file is checksummed and written into data/manifest.tsv as it arrives
# the genome assemblies themselves are not fetched here, step 02 pulls them one at a time
#
# usage:
#   python scripts/01_fetch_data.py
#   python scripts/01_fetch_data.py --force

import argparse
import os
import time

import pandas as pd

from lib_kcsc import (
    download,
    ensure_dir,
    get_json,
    log_resources,
    manifest_add,
    path,
)

################## the published tables ##################
# the supplementary files of Helsen et al., Nature 651:1012-1019 (2026)
# doi 10.1038/s41586-025-09779-1
# MOESM3 is Supplementary Data 2, 1,562 centromeres in 137 species
# 45 of those rows carry no CDEII length (the three Naumovozyma species and Grigorovia
# jiainica), so 1,517 centromeres in 133 species can be labelled
# MOESM6 is Supplementary Data 5, the species names with their GenBank assembly accessions
# the colon and the slash in the doi are escaped in the link, so we fill the number in with format
ESM_BASE = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1038%2Fs41586-025-09779-1/MediaObjects/41586_2025_9779_MOESM{num}_ESM.xlsx"
)
SUPP_FILES = {
    3: ("centromere_atlas", "Supplementary Data 2, centromere sequences across Saccharomycetaceae"),
    6: ("species_assemblies", "Supplementary Data 5, species names and GenBank assembly identifiers"),
}

# the reference proteome, used as the blast query set and as the reciprocal best hit target
SGD_PROTEOME = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/"
    "GCF_000146045.2_R64/GCF_000146045.2_R64_protein.faa.gz"
)
SGD_CDS = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/"
    "GCF_000146045.2_R64/GCF_000146045.2_R64_cds_from_genomic.fna.gz"
)

################## the structures ##################
# only experimental structures, and only ones that hold the protein and DNA together
# the four entries first suggested for this project did not work out, see docs/analysis_plan.md
# 6QLD  CCAN with a Cse4 nucleosome and 125 bp of DNA, has Mif2 and Cse4
# 8OW0  Cbf1 and the CCAN on centromeric CEN3 DNA
# 8OVW  the same complex, a second copy
# 8OW1  the whole inner kinetochore on a Cse4 nucleosome, has Cep3 but no Ndc10 chain
# 6GYS  CBF3 on CEN3 DNA, the only structure that puts both Ndc10 and Cep3 against DNA
# 6UPH  centromeric nucleosome at 2.7 A, the sharpest view of Cse4 on DNA
# 7K78  Cse4 nucleosome with 136 bp of DNA
# 7K7G  an ordinary H3 nucleosome, this is the negative control structure
STRUCTURES = ["6QLD", "8OW0", "8OVW", "8OW1", "6GYS", "6UPH", "7K78", "7K7G"]

NCBI_DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/%s/dataset_report"

################## what Helsen et al. deposited on figshare ##################
# their species tree from 1,270 protein markers, their aBSREL results for the genus
# Jamesozyma and their protein sequences, collection doi 10.6084/m9.figshare.c.7630151
# step 07 sets our tree, our orthologues and our selection tests against these, nothing
# else reads them
# CBF3A is Ndc10, CBF3B is Cep3, CENPA is Cse4 and CENPC is Mif2 in their file names
FIGSHARE = {
    "paper_species_tree.contree": "https://ndownloader.figshare.com/files/51725921",
    "paper_absrel_CBF1.json": "https://ndownloader.figshare.com/files/58587577",
    "paper_absrel_NDC10.json": "https://ndownloader.figshare.com/files/58587583",
    "paper_absrel_CEP3.json": "https://ndownloader.figshare.com/files/58587586",
    "paper_absrel_CSE4.json": "https://ndownloader.figshare.com/files/58587592",
    "paper_absrel_MIF2.json": "https://ndownloader.figshare.com/files/58587595",
    # the five proteins as they found them in each genome
    "paper_proteins_CBF1.fasta": "https://ndownloader.figshare.com/files/51725861",
    "paper_proteins_NDC10.fasta": "https://ndownloader.figshare.com/files/51725864",
    "paper_proteins_CEP3.fasta": "https://ndownloader.figshare.com/files/51725867",
    "paper_proteins_CSE4.fasta": "https://ndownloader.figshare.com/files/51725873",
    "paper_proteins_MIF2.fasta": "https://ndownloader.figshare.com/files/51725876",
    # their aBSREL runs on the other 15 inner kinetochore proteins, under their own names
    # CBF3C is Ctf13, CENPH Mcm16, CENPI Ctf3, CENPK Mcm22, CENPL Iml3, CENPN Chl4,
    # CENPP Ctf19, CENPQ Okp1, CENPT Cnn1, CENPU Ame1 and CENPW Wip1
    "paper_absrel_other_CBF3C.json": "https://ndownloader.figshare.com/files/58587589",
    "paper_absrel_other_CENPH.json": "https://ndownloader.figshare.com/files/58587598",
    "paper_absrel_other_CENPI.json": "https://ndownloader.figshare.com/files/58587601",
    "paper_absrel_other_CENPK.json": "https://ndownloader.figshare.com/files/58587604",
    "paper_absrel_other_CENPL.json": "https://ndownloader.figshare.com/files/58587607",
    "paper_absrel_other_CENPN.json": "https://ndownloader.figshare.com/files/58587610",
    "paper_absrel_other_CENPP.json": "https://ndownloader.figshare.com/files/58587613",
    "paper_absrel_other_CENPQ.json": "https://ndownloader.figshare.com/files/58587616",
    "paper_absrel_other_CENPT.json": "https://ndownloader.figshare.com/files/58587619",
    "paper_absrel_other_CENPU.json": "https://ndownloader.figshare.com/files/58587622",
    "paper_absrel_other_CENPW.json": "https://ndownloader.figshare.com/files/58587625",
    "paper_absrel_other_NKP1.json": "https://ndownloader.figshare.com/files/58587628",
    "paper_absrel_other_NKP2.json": "https://ndownloader.figshare.com/files/58587631",
    "paper_absrel_other_SCM3.json": "https://ndownloader.figshare.com/files/58587634",
    "paper_absrel_other_SKP1.json": "https://ndownloader.figshare.com/files/58587637",
}


def fetch_supplementary(force):
    print("")
    print("################## published centromere tables ##################")
    out = {}
    for num, (name, note) in SUPP_FILES.items():
        url = ESM_BASE.format(num=num)
        dest = path("data", "raw", "helsen2026_%s.xlsx" % name)
        if os.path.exists(dest) and not force:
            print("  %s is already here" % os.path.basename(dest))
        else:
            print("  getting %s" % note)
            download(url, dest)
        manifest_add("supplementary", name, url, dest)
        out[name] = dest
    return out


def fetch_figshare(force):
    print("")
    print("################## the paper's own tree and selection results ##################")
    ensure_dir(path("data", "raw", "figshare"))
    for name, url in FIGSHARE.items():
        dest = path("data", "raw", "figshare", name)
        if os.path.exists(dest) and not force:
            print("  %s is already here" % name)
        else:
            print("  getting %s" % name)
            download(url, dest)
        manifest_add("figshare", name, url, dest)


def read_atlas(xlsx):
    # the sheet has one blank column on the left and its real header on the second row
    d = pd.read_excel(xlsx, header=1).iloc[:, 1:]
    d = d.dropna(subset=["Species"]).copy()
    d["CDEII_Length"] = pd.to_numeric(d["CDEII_Length"], errors="coerce")
    d["CDEII_AT"] = pd.to_numeric(d["CDEII_AT"], errors="coerce")
    no_length = d[d["CDEII_Length"].isna()]
    if len(no_length):
        print("  %d centromeres have no CDEII length and are left out, from %s"
              % (len(no_length), ", ".join(sorted(no_length["Species"].unique()))))
    d = d.dropna(subset=["CDEII_Length"])
    d["genus"] = d["Species"].str.split().str[0]
    return d, len(no_length) + len(d)


def read_species(xlsx):
    d = pd.read_excel(xlsx, header=1).iloc[:, 1:]
    d = d.dropna(subset=["Species_Name"]).copy()
    d = d.rename(columns={"Species_Name": "species", "Genbank_Assembly": "accession"})
    # four of the Hanseniaspora accessions are typed with a space where the underscore belongs
    # the underscore versions all resolve at NCBI, so we put the underscore back
    d["accession"] = d["accession"].astype(str).str.strip().str.replace(" ", "_", regex=False)
    d["species"] = d["species"].astype(str).str.strip()
    return d[["species", "accession"]]


def fetch_assembly_reports(accessions, force):
    # the assembly quality numbers are needed later to test whether a patchy assembly
    # can predict the centromere label on its own, so we keep N50, contig counts and GC
    print("")
    print("################## assembly records from NCBI ##################")
    dest = path("data", "interim", "assembly_reports.tsv")
    if os.path.exists(dest) and not force:
        print("  assembly_reports.tsv is already here")
        return dest

    rows = []
    # the api takes a list of accessions, we send them in small batches to be kind to it
    batch = 40
    for i in range(0, len(accessions), batch):
        chunk = accessions[i : i + batch]
        url = (NCBI_DATASETS % ",".join(chunk)) + "?page_size=%d" % (batch + 5)
        rep = get_json(url)
        for r in rep.get("reports", []):
            info = r.get("assembly_info", {}) or {}
            stats = r.get("assembly_stats", {}) or {}
            rows.append(
                {
                    "accession": r.get("accession"),
                    "organism": (r.get("organism", {}) or {}).get("organism_name"),
                    "tax_id": (r.get("organism", {}) or {}).get("tax_id"),
                    "assembly_level": info.get("assembly_level"),
                    "submitter": info.get("submitter"),
                    "release_date": info.get("release_date"),
                    "has_annotation": bool(r.get("annotation_info")),
                    "genome_size": stats.get("total_sequence_length"),
                    "contig_n50": stats.get("contig_n50"),
                    "scaffold_n50": stats.get("scaffold_n50"),
                    "number_of_contigs": stats.get("number_of_contigs"),
                    "number_of_scaffolds": stats.get("number_of_scaffolds"),
                    "gc_percent": stats.get("gc_percent"),
                }
            )
        print("  %d of %d accessions done" % (min(i + batch, len(accessions)), len(accessions)))
        time.sleep(0.4)

    d = pd.DataFrame(rows)
    d.to_csv(dest, sep="\t", index=False)
    print("  wrote %d assembly records" % len(d))
    missing = sorted(set(accessions) - set(d["accession"]))
    if missing:
        print("  %d accessions came back with no record and are left out: %s"
              % (len(missing), ", ".join(missing)))
    return dest


def fetch_reference_proteome(force):
    print("")
    print("################## S. cerevisiae reference ##################")
    out = {}
    for name, url in (("protein", SGD_PROTEOME), ("cds", SGD_CDS)):
        dest = path("data", "raw", "GCF_000146045.2_R64_%s.%s.gz" % (name, "faa" if name == "protein" else "fna"))
        if os.path.exists(dest) and not force:
            print("  %s is already here" % os.path.basename(dest))
        else:
            print("  getting the reference %s set" % name)
            download(url, dest)
        manifest_add("reference", "GCF_000146045.2_R64_%s" % name, url, dest)
        out[name] = dest
    return out


def fetch_structures(force):
    # mmCIF rather than the old pdb format, a few of these complexes have more chains
    # than the pdb format can label
    print("")
    print("################## structures from the PDB ##################")
    ensure_dir(path("data", "structures"))
    for pdb_id in STRUCTURES:
        dest = path("data", "structures", "%s.cif.gz" % pdb_id.lower())
        url = "https://files.rcsb.org/download/%s.cif.gz" % pdb_id.lower()
        if os.path.exists(dest) and not force:
            print("  %s is already here" % pdb_id)
        else:
            print("  getting %s" % pdb_id)
            download(url, dest)
        manifest_add("structure", pdb_id, url, dest)
    return [path("data", "structures", "%s.cif.gz" % p.lower()) for p in STRUCTURES]


def main():
    ap = argparse.ArgumentParser(description="fetch the published tables, assembly records and structures")
    ap.add_argument("--force", action="store_true", help="download everything again even if it is already here")
    args = ap.parse_args()

    started = time.time()
    ensure_dir(path("data", "raw"))
    ensure_dir(path("data", "interim"))

    supp = fetch_supplementary(args.force)

    print("")
    atlas, rows_in_table = read_atlas(supp["centromere_atlas"])
    species = read_species(supp["species_assemblies"])
    print("  the atlas has %d centromeres with a CDEII length, in %d species and %d genera"
          % (len(atlas), atlas["Species"].nunique(), atlas["genus"].nunique()))
    print("  the species table lists %d assemblies" % species["accession"].nunique())

    # the two tables do not always use the same name for the same genome
    # Supplementary Data 5 calls GCA_041380205.1 Vanderwaltozyma yanomamii, the atlas calls it
    # Vanderwaltozyma sp. UFMG-CM-Y7006, so the genome takes the atlas name through its accession
    atlas_name = (atlas.dropna(subset=["Genbank_Assembly"])
                  .drop_duplicates("Genbank_Assembly")
                  .set_index("Genbank_Assembly")["Species"])
    for i, r in species.iterrows():
        other = atlas_name.get(r["accession"])
        if isinstance(other, str) and other != r["species"]:
            print("  %s is called %s in the atlas, the atlas name is used" % (r["species"], other))
            species.loc[i, "species"] = other

    # keep a tidy copy of both, every later step reads these and not the spreadsheets
    atlas_out = path("data", "interim", "centromeres.tsv")
    atlas.to_csv(atlas_out, sep="\t", index=False)
    species_out = path("data", "interim", "species.tsv")
    species.to_csv(species_out, sep="\t", index=False)

    # species that have centromeres annotated but no assembly accession cannot be used later
    with_cen = set(atlas["Species"])
    listed = set(species["species"])
    orphans = sorted(with_cen - listed)
    if orphans:
        print("  %d species in the atlas are not in the species table: %s"
              % (len(orphans), ", ".join(orphans[:5]) + (" ..." if len(orphans) > 5 else "")))

    # two of the Mucoromycota genomes in the species table are JGI links rather than NCBI
    # accessions, we leave those two out because the rest of the pipeline reads from NCBI
    accessions = sorted(a for a in species["accession"].dropna().unique() if a.startswith(("GCA_", "GCF_")))
    not_ncbi = sorted(a for a in species["accession"].dropna().unique() if not a.startswith(("GCA_", "GCF_")))
    if not_ncbi:
        print("  %d entries are not NCBI accessions and are skipped" % len(not_ncbi))
    fetch_assembly_reports(accessions, args.force)
    fetch_reference_proteome(args.force)
    fetch_structures(args.force)
    fetch_figshare(args.force)

    # a small table of what the inputs add up to, so the counts quoted anywhere else
    # can be checked against a file
    rep = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    summary = pd.DataFrame([{
        "centromere_rows_in_table": rows_in_table,
        "centromeres_in_atlas": len(atlas),
        "species_in_atlas": int(atlas["Species"].nunique()),
        "genera_in_atlas": int(atlas["genus"].nunique()),
        "genomes_listed": int(species["accession"].nunique()),
        "genomes_not_on_ncbi": len(not_ncbi),
        "genomes_with_records": len(rep),
        "genomes_annotated": int(rep["has_annotation"].sum()),
        "total_assembly_bases": int(rep["genome_size"].sum()),
        "total_assembly_gb": round(float(rep["genome_size"].sum()) / 1e9, 2),
        "largest_assembly_mb": round(float(rep["genome_size"].max()) / 1e6, 1),
        "structures_downloaded": len(STRUCTURES),
    }])
    ensure_dir(path("results"))
    summary.to_csv(path("results", "dataset_summary.tsv"), sep="\t", index=False)
    print("")
    print("  %d genomes holding %.2f Gb of sequence, %d of them annotated"
          % (len(rep), summary["total_assembly_gb"].iloc[0], int(rep["has_annotation"].sum())))
    print("  everything is listed in data/manifest.tsv with its sha256")
    log_resources("01_fetch_data", started, "atlas %d centromeres" % len(atlas))


if __name__ == "__main__":
    main()
