#!/usr/bin/env python3
# finds the five proteins in every genome, builds the species tree and runs aBSREL

import argparse
import glob
import json
import multiprocessing as mp
import os
import shutil
import time

import pandas as pd

from lib_kcsc import (
    all_proteins,
    download,
    ensure_dir,
    log_resources,
    need,
    path,
    read_fasta,
    revcomp,
    root_newick,
    run,
    scratch_dir,
    translate,
    write_fasta,
    CODON_TABLE,
    TARGETS,
)

MARKERS = {
    "ACT1": "YFL039C", "TUB1": "YML085C", "TUB2": "YFL037W", "RPB1": "YDL140C",
    "RPB2": "YOR151C", "RPL3": "YOR063W", "RPS3": "YNL178W", "EFT1": "YOR133W",
    "TEF1": "YPR080W", "CDC19": "YAL038W", "PGK1": "YCR012W", "TDH3": "YGR192C",
    "ENO2": "YHR174W", "SSC1": "YJR045C", "SSA1": "YAL005C", "SEC61": "YLR378C",
    "ATP1": "YBL099W", "ATP2": "YJR121W", "ILV5": "YLR355C", "MET6": "YER091C",
    "GUK1": "YDR454C", "ERG11": "YHR007C", "GLN1": "YPR035W", "PFK1": "YGR240C",
    "FBA1": "YKL060C", "TPI1": "YDR050C", "GPM1": "YKL152C", "PMA1": "YGL008C",
    "KAR2": "YJL034W", "CDC48": "YDL126C",
}

# genes S. cerevisiae kept in two copies after its genome doubled, a hit to either copy counts
PARALOGUES = {
    "HTA1": ["YBL003C"],                        # HTA2
    "HTB1": ["YBL002W"],                        # HTB2
    "ENO2": ["YGR254W"],                        # ENO1
    "TDH3": ["YJL052W", "YJR009C"],             # TDH1, TDH2
    "SSA1": ["YLL024C", "YBL075C", "YER103W"],  # SSA2, SSA3, SSA4
    "TUB1": ["YML124C"],                        # TUB3
    "CDC19": ["YOR347C"],                       # PYK2
    "PMA1": ["YPL036W"],                        # PMA2
}

MIN_ORF_NT = 210
WINDOW = 5000
EVALUE = 1e-10
LOCI_PER_QUERY = 4
LOCUS_GAP = 2000
OUTGROUP = ("Mucor", "Parasitella")
DISCOVERY_GENUS = "Jamesozyma"
TREE_SEED = 20261206


def build_queries():
    print("")
    print("################## building the query set ##################")
    prot = read_fasta(path("data", "raw", "GCF_000146045.2_R64_protein.faa.gz"))
    cds = read_fasta(path("data", "raw", "GCF_000146045.2_R64_cds.fna.gz"))

    by_protein_id = {}
    for head, seq in prot.items():
        by_protein_id[head.split()[0]] = seq

    tag_to_protein, tag_to_cds, tag_to_pid = {}, {}, {}
    for head, seq in cds.items():
        tag = pid = None
        for field in head.split("["):
            if field.startswith("locus_tag="):
                tag = field.split("=", 1)[1].rstrip("] ")
            elif field.startswith("protein_id="):
                pid = field.split("=", 1)[1].rstrip("] ")
        if tag and pid and pid in by_protein_id:
            if tag not in tag_to_cds or len(seq) > len(tag_to_cds[tag]):
                tag_to_protein[tag] = by_protein_id[pid]
                tag_to_cds[tag] = seq
                tag_to_pid[tag] = pid

    wanted = dict(all_proteins())
    wanted.update(MARKERS)
    prot_out, cds_out, missing = {}, {}, []
    for name, tag in wanted.items():
        if tag in tag_to_protein:
            prot_out[name] = tag_to_protein[tag].rstrip("*")
            cds_out[name] = tag_to_cds[tag]
        else:
            missing.append("%s (%s)" % (name, tag))
    if missing:
        raise SystemExit("these genes are not in the reference: %s" % ", ".join(missing))

    EXPECTED_LENGTH = {"CSE4": 229, "MIF2": 549, "CBF1": 351, "NDC10": 956, "CEP3": 608,
                       "HHT1": 136, "HHT2": 136, "HHF1": 103}
    for name, want in EXPECTED_LENGTH.items():
        got = len(prot_out.get(name, ""))
        if got != want:
            raise SystemExit(
                "%s came out %d residues long but should be %d, so %s is the wrong locus tag"
                % (name, got, want, wanted[name]))
    print("  the five target proteins are the expected lengths")

    ensure_dir(path("data", "interim"))
    write_fasta(prot_out, path("data", "interim", "queries.faa"))
    write_fasta(cds_out, path("data", "interim", "queries_cds.fna"))
    print("  %d query proteins, of which %d kinetochore and control genes and %d markers"
          % (len(prot_out), len(all_proteins()), len(MARKERS)))

    ref = path("data", "interim", "sc_proteome.faa")
    write_fasta({h.split()[0]: s.rstrip("*") for h, s in prot.items()}, ref)
    run(["makeblastdb", "-in", ref, "-dbtype", "prot", "-out", ref])
    print("  reference proteome database ready, %d proteins" % len(prot))

    accept = {}
    for name, tag in wanted.items():
        target = tag_to_protein[tag]
        same = {h.split()[0] for h, s in prot.items() if s.rstrip("*") == target}
        if len(same) > 1:
            print("  %s has %d identical copies in the reference, all of them count as %s"
                  % (name, len(same), name))
        for other in PARALOGUES.get(name, []):
            if other not in tag_to_pid:
                raise SystemExit("the paralogue %s of %s is not in the reference" % (other, name))
            same.add(tag_to_pid[other])
        if name in PARALOGUES:
            print("  %s and %s count as one gene" % (name, ", ".join(PARALOGUES[name])))
        accept[name] = sorted(same)
    with open(path("data", "interim", "query_protein_ids.json"), "w") as fh:
        json.dump(accept, fh, indent=1)
    return prot_out


def orfs_in(seq, min_nt=MIN_ORF_NT):
    found = []
    n = len(seq)
    for strand in (1, -1):
        s = seq if strand == 1 else revcomp(seq)
        for frame in range(3):
            i = frame
            while i < n - 2:
                if s[i : i + 3] == "ATG":
                    j = i
                    while j < n - 2:
                        if CODON_TABLE.get(s[j : j + 3], "X") == "*":
                            break
                        j += 3
                    if j - i >= min_nt:
                        nt = s[i:j]
                        if strand == 1:
                            start, end = i, j
                        else:
                            start, end = n - j, n - i
                        found.append((start, end, strand, nt))
                        i = j + 3
                        continue
                i += 3
    return found


def best_orf_for_hit(window_seq, hit_mid, strand, first_base):
    best = None
    for start, end, orf_strand, nt in orfs_in(window_seq):
        if orf_strand != strand:
            continue
        if not (start <= hit_mid <= end):
            continue
        phase = (first_base - start) if strand == 1 else (end - 1 - first_base)
        if phase % 3:
            continue
        if best is None or (end - start) > (best[1] - best[0]):
            best = (start, end, orf_strand, nt)
    return best


def genome_url(accession):
    acc = accession
    digits = acc.split("_")[1].split(".")[0]
    parts = [digits[i : i + 3] for i in range(0, 9, 3)]
    return (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/%s/%s/%s/%s/"
        % (acc.split("_")[0], parts[0], parts[1], parts[2])
    ), acc


def resolve_genome_fasta_url(accession):
    base, acc = genome_url(accession)
    listing = ""
    try:
        import urllib.request

        req = urllib.request.Request(base, headers={"User-Agent": "kcsc-benchmark/1.0"})
        with urllib.request.urlopen(req, timeout=120) as r:
            listing = r.read().decode("utf-8", "replace")
    except Exception:
        return None
    for line in listing.splitlines():
        if 'href="%s_' % acc in line:
            name = line.split('href="')[1].split('"')[0].strip("/")
            if name.startswith(acc):
                return base + name + "/" + name + "_genomic.fna.gz"
    return None


def search_one_genome(job):
    species, accession, force = job
    tag = accession.replace(".", "_")
    out_dir = ensure_dir(path("data", "interim", "hits"))
    out_file = os.path.join(out_dir, tag + ".tsv")
    if os.path.exists(out_file) and not force:
        return species, accession, "already done", 0

    work = ensure_dir(os.path.join(scratch_dir(), tag))
    started = time.time()
    try:
        url = resolve_genome_fasta_url(accession)
        if url is None:
            return species, accession, "no genome fasta on the ftp site", 0
        gz = os.path.join(work, "genome.fna.gz")
        download(url, gz)
        fna = os.path.join(work, "genome.fna")
        run(["bash", "-c", "gunzip -c '%s' > '%s'" % (gz, fna)])
        os.remove(gz)

        run(["makeblastdb", "-in", fna, "-dbtype", "nucl", "-out", os.path.join(work, "db")])
        tsv = os.path.join(work, "tblastn.tsv")
        run([
            "tblastn",
            "-query", path("data", "interim", "queries.faa"),
            "-db", os.path.join(work, "db"),
            "-outfmt", "6 qseqid sseqid pident length evalue bitscore sstart send",
            "-evalue", str(EVALUE),
            "-max_target_seqs", "20",
            "-num_threads", "2",
            "-out", tsv,
        ])

        hsps = []
        with open(tsv) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 8:
                    continue
                hsps.append((f[0], float(f[5]), f[1], int(f[6]), int(f[7])))
        hsps.sort(key=lambda h: -h[1])
        loci = {}
        for q, bits, contig, sstart, send in hsps:
            kept = loci.setdefault(q, [])
            lo, hi = min(sstart, send), max(sstart, send)
            if len(kept) >= LOCI_PER_QUERY:
                continue
            if any(c == contig and lo < khi + LOCUS_GAP and hi > klo - LOCUS_GAP
                   for _b, c, klo, khi, _s, _e in kept):
                continue
            kept.append((bits, contig, lo, hi, sstart, send))

        contigs = read_fasta(fna)
        by_id = {h.split()[0]: seq for h, seq in contigs.items()}

        rows = []
        for q, kept in loci.items():
            for rank, (bits, contig, lo, hi, sstart, send) in enumerate(kept, 1):
                seq = by_id.get(contig)
                if seq is None:
                    continue
                strand = 1 if sstart <= send else -1
                w_start = max(0, lo - 1 - WINDOW)
                w_end = min(len(seq), hi + WINDOW)
                window = seq[w_start:w_end].upper()
                hit_mid = ((lo + hi) // 2) - 1 - w_start
                orf = best_orf_for_hit(window, hit_mid, strand, sstart - 1 - w_start)
                if orf is None:
                    rows.append({"query": q, "locus": rank,
                                 "status": "no reading frame around the hit",
                                 "contig": contig, "bitscore": bits, "protein": "", "cds": ""})
                    continue
                nt = orf[3]
                rows.append({"query": q, "locus": rank, "status": "found", "contig": contig,
                             "bitscore": bits, "protein": translate(nt), "cds": nt})

        d = pd.DataFrame(rows)
        if len(d):
            d.insert(0, "species", species)
            d.insert(1, "accession", accession)
        d.to_csv(out_file, sep="\t", index=False)
        found = d.loc[d["status"] == "found", "query"].nunique() if len(d) else 0
        return species, accession, "%d of %d queries found" % (found, len(loci)), \
            time.time() - started
    except Exception as err:
        return species, accession, "failed: %s" % str(err)[:120], time.time() - started
    finally:
        shutil.rmtree(work, ignore_errors=True)


def stage_search(jobs, force, limit):
    print("")
    print("################## searching every genome ##################")
    species = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    reports = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    ok = set(reports["accession"])
    species = species[species["accession"].isin(ok)].drop_duplicates("accession")
    if limit:
        species = species.head(limit)
    print("  %d genomes to search, %d jobs at a time" % (len(species), jobs))
    print("  each genome is downloaded, searched and then deleted")

    work = [(r.species, r.accession, force) for r in species.itertuples()]
    done, failed = 0, []
    with mp.Pool(jobs) as pool:
        for sp, acc, msg, secs in pool.imap_unordered(search_one_genome, work):
            done += 1
            print("  [%3d/%3d] %-38s %s (%.0fs)" % (done, len(work), sp[:38], msg, secs))
            if msg.startswith(("failed", "no genome fasta")):
                failed.append((sp, acc))

    still_missing = []
    for sp, acc in failed:
        sp, acc, msg, secs = search_one_genome((sp, acc, force))
        print("  again     %-38s %s (%.0fs)" % (sp[:38], msg, secs))
        if msg.startswith(("failed", "no genome fasta")):
            still_missing.append(sp)
    if still_missing:
        raise SystemExit("could not search %d of the genomes: %s\n"
                         "run this stage again, the genomes already done are skipped"
                         % (len(still_missing), ", ".join(still_missing)))


def stage_collect():
    print("")
    print("################## collecting the orthologues ##################")
    need("blastp")
    ref_db = path("data", "interim", "sc_proteome.faa")
    accept = json.load(open(path("data", "interim", "query_protein_ids.json")))
    accept = {k: set(v) if isinstance(v, list) else {v} for k, v in accept.items()}

    frames = []
    for f in sorted(glob.glob(path("data", "interim", "hits", "*.tsv"))):
        try:
            d = pd.read_csv(f, sep="\t")
        except pd.errors.EmptyDataError:
            continue
        if len(d):
            frames.append(d)
    if not frames:
        raise SystemExit("no hit tables found, run the search stage first")
    hits = pd.concat(frames, ignore_index=True)
    hits = hits[hits["status"] == "found"].dropna(subset=["protein"])
    print("  %d candidate sequences from %d genomes" % (len(hits), hits["accession"].nunique()))

    cand = {}
    for i, r in enumerate(hits.itertuples()):
        cand["%d|%s|%s" % (i, r.query, r.accession)] = r.protein
    tmp = os.path.join(scratch_dir(), "candidates.faa")
    write_fasta(cand, tmp)
    out = os.path.join(scratch_dir(), "reciprocal.tsv")
    run([
        "blastp", "-query", tmp, "-db", ref_db,
        "-outfmt", "6 qseqid sseqid bitscore", "-evalue", "1e-5",
        "-max_target_seqs", "5", "-num_threads", "4", "-out", out,
    ])
    top = {}
    with open(out) as fh:
        for line in fh:
            q, s, bits = line.rstrip("\n").split("\t")[:3]
            bits = float(bits)
            if q not in top or bits > top[q][1]:
                top[q] = (s, bits)

    keep = []
    for key in cand:
        idx, qname, acc = key.split("|")
        hit = top.get(key, ("", 0.0))[0]
        keep.append(hit in accept.get(qname, set()))
    hits = hits.assign(reciprocal=keep)
    good = hits[hits["reciprocal"]].copy()
    print("  %d sequences pass the reciprocal best hit check, %d are dropped"
          % (len(good), len(hits) - len(good)))

    out_dir = ensure_dir(path("data", "interim", "orthologs"))
    counts = []
    for gene, g in good.groupby("query"):
        g = g.sort_values("bitscore", ascending=False).drop_duplicates("species")
        write_fasta({r.species.replace(" ", "_"): r.protein for r in g.itertuples()},
                    os.path.join(out_dir, "%s.faa" % gene))
        write_fasta({r.species.replace(" ", "_"): r.cds for r in g.itertuples()},
                    os.path.join(out_dir, "%s.fna" % gene))
        counts.append({"gene": gene, "species_with_ortholog": len(g)})
    cdf = pd.DataFrame(counts).sort_values("species_with_ortholog", ascending=False)
    cdf.to_csv(path("results", "ortholog_counts.tsv"), sep="\t", index=False)
    print("")
    print("  orthologues per gene, the five kinetochore proteins first")
    for r in cdf.itertuples():
        mark = " *" if r.gene in TARGETS else ""
        print("    %-8s %3d%s" % (r.gene, r.species_with_ortholog, mark))
    good.drop(columns=["protein", "cds"]).to_csv(
        path("data", "interim", "ortholog_table.tsv"), sep="\t", index=False)


def codon_align(prot_aln, cds):
    out = {}
    for name, aa in prot_aln.items():
        nt = cds.get(name)
        if nt is None:
            continue
        codons = [nt[i : i + 3] for i in range(0, len(nt) - 2, 3)]
        if codons and CODON_TABLE.get(codons[-1], "X") == "*":
            codons = codons[:-1]
        built, k = [], 0
        for ch in aa:
            if ch == "-":
                built.append("---")
            else:
                built.append(codons[k] if k < len(codons) else "---")
                k += 1
        out[name] = "".join(built)
    return out


def align_one_gene(faa, out_dir=None):
    # mafft puts its working folder wherever TMPDIR points
    os.environ["TMPDIR"] = scratch_dir()
    if out_dir is None:
        out_dir = path("data", "interim", "alignments")
    gene = os.path.basename(faa)[:-4]
    prot = read_fasta(faa)
    if len(prot) < 4:
        return {"gene": gene, "sequences": len(prot), "aligned_codons": 0,
                "trimmed_codons": 0, "status": "too few sequences"}
    aln_faa = os.path.join(out_dir, "%s.aln.faa" % gene)
    txt = run(["mafft", "--auto", "--quiet", "--anysymbol", faa])
    with open(aln_faa, "w") as fh:
        fh.write(txt)

    cds = read_fasta(faa.replace(".faa", ".fna"))
    codon = codon_align(read_fasta(aln_faa), cds)
    aln_fna = os.path.join(out_dir, "%s.aln.fna" % gene)
    write_fasta(codon, aln_fna)

    trimmed = os.path.join(out_dir, "%s.trim.fna" % gene)
    run(["trimal", "-in", aln_fna, "-out", trimmed, "-gappyout", "-fasta"])
    t = read_fasta(trimmed)
    width = len(next(iter(t.values()))) if t else 0
    if width % 3 and t:
        t = {k: v[: width - (width % 3)] for k, v in t.items()}
        write_fasta(t, trimmed)
        width = len(next(iter(t.values())))
    return {"gene": gene, "sequences": len(prot),
            "aligned_codons": len(next(iter(codon.values()))) // 3 if codon else 0,
            "trimmed_codons": width // 3, "status": "done"}


def stage_align(jobs=4):
    print("")
    print("################## aligning each gene ##################")
    need("mafft", "trimal")
    ensure_dir(path("data", "interim", "alignments"))
    files = sorted(glob.glob(path("data", "interim", "orthologs", "*.faa")))
    print("  %d genes to align, %d at a time" % (len(files), jobs))
    rows = []
    with mp.Pool(jobs) as pool:
        for r in pool.imap_unordered(align_one_gene, files):
            rows.append(r)
            print("  %-8s %3d sequences, %4d codons aligned, %4d kept after trimming  %s"
                  % (r["gene"], r["sequences"], r["aligned_codons"], r["trimmed_codons"],
                     "" if r["status"] == "done" else r["status"]))
    pd.DataFrame(sorted(rows, key=lambda x: x["gene"])).to_csv(
        path("results", "alignment_summary.tsv"), sep="	", index=False)


def stage_tree(threads):
    print("")
    print("################## species tree from the marker genes ##################")
    need("iqtree2")
    species_sets, kept = {}, []
    for gene in sorted(MARKERS):
        f = path("data", "interim", "alignments", "%s.trim.fna" % gene)
        if not os.path.exists(f):
            continue
        aln = read_fasta(f)
        species_sets[gene] = aln
        kept.append(gene)
    if not kept:
        raise SystemExit("no marker alignments found, run the align stage first")

    all_species = sorted(set().union(*[set(a) for a in species_sets.values()]))
    use = [g for g in kept if len(species_sets[g]) >= 0.9 * len(all_species)]
    print("  %d of %d markers are present in at least 90 per cent of the %d species"
          % (len(use), len(kept), len(all_species)))

    # on protein, on nucleotides the third codon positions put J. rosinii next to Maudiozyma
    cat, cat_nt, offset = {s: [] for s in all_species}, {s: [] for s in all_species}, 0
    for g in use:
        nt = species_sets[g]
        width = len(next(iter(nt.values())))
        for s in all_species:
            cat_nt[s].append(nt.get(s, "-" * width))
            cat[s].append(to_protein(nt.get(s, "-" * width)))
        offset += width // 3
    cat = {s: "".join(v) for s, v in cat.items()}
    sup = path("data", "interim", "alignments", "markers_concat.faa")
    write_fasta(cat, sup)
    write_fasta({s: "".join(v) for s, v in cat_nt.items()},
                path("data", "interim", "alignments", "markers_concat.fna"))
    print("  supermatrix is %d species by %d amino acids" % (len(cat), offset))

    out_prefix = path("data", "interim", "species_tree")
    # a fixed seed, otherwise iqtree takes one from the clock
    run([
        "iqtree2", "-s", sup, "-m", "LG+G4", "-B", "1000",
        "-T", str(threads), "--seed", str(TREE_SEED),
        "--prefix", out_prefix, "-redo", "--quiet",
    ])
    one_clade = root_newick(out_prefix + ".treefile", path("results", "species_tree.treefile"),
                            lambda name: name.startswith(OUTGROUP))
    if not one_clade:
        print("  the Mucorales do not form one clade, the tree is rooted on their common ancestor")
    print("  tree written to results/species_tree.treefile, rooted on the Mucorales")


def to_protein(codons):
    out = []
    for i in range(0, len(codons) - 2, 3):
        c = codons[i : i + 3]
        if c == "---":
            out.append("-")
        else:
            aa = CODON_TABLE.get(c.upper(), "X")
            out.append("X" if aa == "*" else aa)
    return "".join(out)


def prune_species_tree(keep, out_file):
    import dendropy
    tree = dendropy.Tree.get(path=path("results", "species_tree.treefile"), schema="newick",
                             preserve_underscores=True)
    tree.retain_taxa_with_labels(keep)
    tree.deroot()
    tree.seed_node.edge.length = None
    for node in tree.internal_nodes():
        node.label = None
    tree.write(path=out_file, schema="newick", suppress_rooting=True,
               unquoted_underscores=True)


def branch_species(newick):
    import dendropy
    if not newick.rstrip().endswith(";"):
        newick = newick.rstrip() + ";"
    tree = dendropy.Tree.get(data=newick, schema="newick", preserve_underscores=True)
    out = {}
    for node in tree.internal_nodes():
        if node.label:
            out[node.label] = ",".join(sorted(leaf.taxon.label for leaf in node.leaf_iter()))
    return out


# one thread per fit, on more threads the aBSREL P values move from run to run
CHECK_THREADS = (2, 4, 8)


def run_absrel(job):
    gene, aln_file, tree_file, out_json, cpu, work = job
    ensure_dir(work)
    try:
        txt = run([shutil.which("hyphy"), "CPU=%d" % cpu, "absrel", "--alignment", aln_file,
                   "--tree", tree_file, "--output", out_json, "--branches", "All"],
                  quiet=True, cwd=work)
    except RuntimeError as err:
        return gene, cpu, "aBSREL did not finish: %s" % str(err)[:80]
    with open(os.path.join(work, "%s_absrel.log" % gene), "w") as fh:
        fh.write(txt)
    return gene, cpu, "done"


def stage_selection(threads):
    print("")
    print("################## selection tests on the discovery clade ##################")
    if shutil.which("hyphy") is None:
        print("  hyphy is not on the path, so the selection tests are skipped")
        print("  everything else in this step still runs")
        return

    atlas = pd.read_csv(path("data", "interim", "centromeres.tsv"), sep="\t")
    clade = sorted({s.replace(" ", "_") for s in atlas["Species"]
                    if s.startswith(DISCOVERY_GENUS)})
    print("  the discovery clade is %s with %d species" % (DISCOVERY_GENUS, len(clade)))

    work = ensure_dir(path("data", "interim", "selection"))
    ensure_dir(path("results", "selection"))
    jobs, ready = [], {}
    for gene in sorted(TARGETS):
        faa = path("data", "interim", "orthologs", "%s.faa" % gene)
        if not os.path.exists(faa):
            print("  %-6s no orthologues, skipped" % gene)
            continue
        prot = {k: v for k, v in read_fasta(faa).items() if k in clade}
        cds = {k: v for k, v in read_fasta(faa[:-4] + ".fna").items() if k in prot}
        if len(prot) < 4:
            print("  %-6s only %d of the clade species have this gene, skipped" % (gene, len(prot)))
            continue

        clade_faa = os.path.join(work, "%s.faa" % gene)
        write_fasta(prot, clade_faa)
        write_fasta(cds, clade_faa[:-4] + ".fna")
        aln = align_one_gene(clade_faa, out_dir=work)
        aln_file = os.path.join(work, "%s.trim.fna" % gene)
        tree_file = os.path.join(work, "%s.tree" % gene)
        prune_species_tree(sorted(prot), tree_file)
        out_json = path("results", "selection", "%s_absrel.json" % gene)
        jobs.append((gene, aln_file, tree_file, out_json, 1, os.path.join(work, "run_" + gene)))
        ready[gene] = (prot, aln)

    done = set()
    with mp.Pool(max(1, min(threads, len(jobs)))) as pool:
        for gene, _cpu, msg in pool.imap_unordered(run_absrel, jobs):
            if msg == "done":
                done.add(gene)
            else:
                print("  %-6s %s" % (gene, msg))

    rows, branch_rows = [], []
    for gene in sorted(done):
        prot, aln = ready[gene]
        with open(path("results", "selection", "%s_absrel.json" % gene)) as fh:
            res = json.load(fh)
        tested = res.get("branch attributes", {}).get("0", {})
        below = branch_species(res["input"]["trees"]["0"])
        for branch, attrs in sorted(tested.items()):
            branch_rows.append({
                "gene": gene,
                "branch": branch,
                "tip": branch in prot,
                "species_below": branch if branch in prot else below.get(branch, ""),
                "rate_classes": attrs.get("Rate classes"),
                "baseline_omega": attrs.get("Baseline MG94xREV omega ratio"),
                "uncorrected_p": attrs.get("Uncorrected P-value"),
                "corrected_p": attrs.get("Corrected P-value"),
            })
        pvals = [(float(a["Corrected P-value"]), b) for b, a in tested.items()
                 if a.get("Corrected P-value") is not None]
        best_p, best_branch = min(pvals) if pvals else (1.0, "")
        if best_branch in below:
            best_branch = "%s (%s)" % (best_branch, below[best_branch])
        n_sig = sum(1 for p, _ in pvals if p < 0.05)
        rows.append({"gene": gene, "species_in_clade": len(prot),
                     "trimmed_codons": aln["trimmed_codons"],
                     "branches_in_tree": 2 * len(prot) - 3,
                     "branches_tested": len(tested), "branches_p_below_0.05": n_sig,
                     "lowest_corrected_p": best_p, "branch_with_lowest_p": best_branch})
        print("  %-6s %d codons, %d branches tested, %d with corrected p below 0.05, lowest p %.3g on %s"
              % (gene, aln["trimmed_codons"], len(tested), n_sig, best_p, best_branch))

    if rows:
        pd.DataFrame(rows).to_csv(path("results", "selection_summary.tsv"), sep="\t", index=False)
        pd.DataFrame(branch_rows).to_csv(path("results", "selection_branches.tsv"), sep="\t",
                                         index=False)
        print("  written to results/selection_summary.tsv and results/selection_branches.tsv")


def stage_selection_check():
    print("")
    print("################## the selection tests again, on more threads ##################")
    if shutil.which("hyphy") is None:
        print("  hyphy is not on the path, so this check is skipped")
        return
    work = path("data", "interim", "selection")
    check_dir = ensure_dir(os.path.join(work, "thread_check"))
    jobs = []
    for gene in sorted(TARGETS):
        aln_file = os.path.join(work, "%s.trim.fna" % gene)
        tree_file = os.path.join(work, "%s.tree" % gene)
        if not (os.path.exists(aln_file) and os.path.exists(tree_file)
                and os.path.exists(path("results", "selection", "%s_absrel.json" % gene))):
            continue
        for cpu in CHECK_THREADS:
            out = os.path.join(check_dir, "%s_cpu%d.json" % (gene, cpu))
            jobs.append((gene, aln_file, tree_file, out, cpu,
                         os.path.join(check_dir, "run_%s_cpu%d" % (gene, cpu))))
    print("  %d more fits, two at a time" % len(jobs))
    with mp.Pool(2) as pool:
        for gene, cpu, msg in pool.imap_unordered(run_absrel, jobs):
            print("  %-6s on %d threads: %s" % (gene, cpu, msg))

    rows = []
    for gene in sorted(TARGETS):
        fits = [(1, path("results", "selection", "%s_absrel.json" % gene))]
        fits += [(c, os.path.join(check_dir, "%s_cpu%d.json" % (gene, c))) for c in CHECK_THREADS]
        for cpu, f in fits:
            if not os.path.exists(f):
                continue
            res = json.load(open(f))
            below = branch_species(res["input"]["trees"]["0"])
            for branch, attrs in res.get("branch attributes", {}).get("0", {}).items():
                rows.append({"gene": gene, "threads": cpu, "branch": branch,
                             "species_below": below.get(branch, branch),
                             "corrected_p": attrs.get("Corrected P-value"),
                             "log_likelihood": res["fits"]["Full adaptive model"]["Log Likelihood"]})
    if not rows:
        return
    d = pd.DataFrame(rows)
    d.to_csv(path("results", "selection_thread_check.tsv"), sep="\t", index=False)
    s = d.groupby(["gene", "species_below"]).agg(
        fits=("corrected_p", "size"), lowest=("corrected_p", "min"),
        highest=("corrected_p", "max"),
        significant_in=("corrected_p", lambda v: int((v < 0.05).sum()))).reset_index()
    for r in s[(s["lowest"] < 0.05)].itertuples():
        print("  %-6s %-60s p from %.2g to %.2g, below 0.05 in %d of %d fits"
              % (r.gene, r.species_below[:60], r.lowest, r.highest, r.significant_in, r.fits))
    print("  written to results/selection_thread_check.tsv")


RECOVER_EVALUE = 1e-5
FEATURE_GENES = sorted(set(TARGETS) | {"HHT1", "HHT2"})


def recover_one_genome(job):
    species, accession, genes, ref_db, accept = job
    tag = accession.replace(".", "_")
    work = ensure_dir(os.path.join(scratch_dir(), "recover_" + tag))
    rows = []
    try:
        url = resolve_genome_fasta_url(accession)
        if url is None:
            return species, rows, "no genome fasta on the ftp site"
        gz = os.path.join(work, "genome.fna.gz")
        download(url, gz)
        fna = os.path.join(work, "genome.fna")
        run(["bash", "-c", "gunzip -c '%s' > '%s'" % (gz, fna)])
        os.remove(gz)
        run(["makeblastdb", "-in", fna, "-dbtype", "nucl", "-out", os.path.join(work, "db")])
        by_id = {h.split()[0]: seq for h, seq in read_fasta(fna).items()}

        for gene in genes:
            tsv = os.path.join(work, "%s.tsv" % gene)
            run(["tblastn", "-query", path("data", "interim", "orthologs", "%s.faa" % gene),
                 "-db", os.path.join(work, "db"),
                 "-outfmt", "6 qseqid sseqid pident length evalue bitscore sstart send",
                 "-evalue", str(RECOVER_EVALUE), "-max_target_seqs", "20",
                 "-num_threads", "2", "-out", tsv])
            hsps = []
            with open(tsv) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 8:
                        hsps.append((float(f[5]), f[1], int(f[6]), int(f[7]), f[0]))
            hsps.sort(key=lambda h: -h[0])
            loci = []
            for bits, contig, sstart, send, query in hsps:
                lo, hi = min(sstart, send), max(sstart, send)
                if any(c == contig and lo < khi + LOCUS_GAP and hi > klo - LOCUS_GAP
                       for _b, c, klo, khi, _s, _e, _q in loci):
                    continue
                loci.append((bits, contig, lo, hi, sstart, send, query))
                if len(loci) >= LOCI_PER_QUERY:
                    break
            cands = {}
            for i, (bits, contig, lo, hi, sstart, send, query) in enumerate(loci):
                seq = by_id.get(contig)
                if seq is None:
                    continue
                strand = 1 if sstart <= send else -1
                w_start = max(0, lo - 1 - WINDOW)
                window = seq[w_start:min(len(seq), hi + WINDOW)].upper()
                orf = best_orf_for_hit(window, ((lo + hi) // 2) - 1 - w_start, strand,
                                       sstart - 1 - w_start)
                if orf is not None:
                    cands["cand%d" % i] = (bits, contig, query, orf[3])
            if not cands:
                rows.append({"species": species, "gene": gene, "status": "no locus found"})
                continue

            faa = os.path.join(work, "%s_cand.faa" % gene)
            write_fasta({k: translate(v[3]) for k, v in cands.items()}, faa)
            out = os.path.join(work, "%s_back.tsv" % gene)
            run(["blastp", "-query", faa, "-db", ref_db, "-comp_based_stats", "0",
                 "-outfmt", "6 qseqid sseqid bitscore", "-evalue", "1e-5",
                 "-max_target_seqs", "5", "-out", out])
            top = {}
            with open(out) as fh:
                for line in fh:
                    q, hit, bits = line.rstrip("\n").split("\t")[:3]
                    if q not in top or float(bits) > top[q][1]:
                        top[q] = (hit, float(bits))
            good = [(cands[k][0], k) for k in cands
                    if k in top and (top[k][0] in accept[gene]
                                     or top[k][0].startswith("orth__%s__" % gene))]
            if not good:
                hits = ", ".join("%s" % top[k][0] for k in cands if k in top)
                rows.append({"species": species, "gene": gene,
                             "status": "found loci, none passes the reciprocal check",
                             "reciprocal_hit": hits})
                continue
            _bits, k = max(good)
            bits, contig, query, nt = cands[k]
            rows.append({"species": species, "gene": gene, "status": "recovered",
                         "contig": contig, "found_with": query, "bitscore": bits,
                         "length": len(nt) // 3, "reciprocal_hit": top[k][0],
                         "protein": translate(nt), "cds": nt})
        return species, rows, "done"
    except Exception as err:
        return species, rows, "failed: %s" % str(err)[:120]
    finally:
        shutil.rmtree(work, ignore_errors=True)


def stage_recover(jobs):
    print("")
    print("################## a second search, for the proteins the first one missed ##################")
    need("tblastn", "blastp", "makeblastdb", "mafft", "trimal")
    atlas = pd.read_csv(path("data", "interim", "centromeres.tsv"), sep="\t")
    labelled = set(atlas.dropna(subset=["CDEII_Length"])["Species"])
    species = pd.read_csv(path("data", "interim", "species.tsv"), sep="\t")
    reports = pd.read_csv(path("data", "interim", "assembly_reports.tsv"), sep="\t")
    species = species[species["accession"].isin(set(reports["accession"]))
                      & species["species"].isin(labelled)].drop_duplicates("accession")
    found = {g: set(read_fasta(path("data", "interim", "orthologs", "%s.faa" % g)))
             for g in TARGETS}

    ref = read_fasta(path("data", "interim", "sc_proteome.faa"))
    for g in TARGETS:
        for name, seq in read_fasta(path("data", "interim", "orthologs", "%s.faa" % g)).items():
            ref["orth__%s__%s" % (g, name)] = seq
    ref_db = os.path.join(scratch_dir(), "recover_reference.faa")
    write_fasta(ref, ref_db)
    run(["makeblastdb", "-in", ref_db, "-dbtype", "prot", "-out", ref_db])
    ids = json.load(open(path("data", "interim", "query_protein_ids.json")))
    accept = {g: set(v) if isinstance(v, list) else {v} for g, v in ids.items()}

    work = []
    for r in species.itertuples():
        missing = [g for g in sorted(TARGETS) if r.species.replace(" ", "_") not in found[g]]
        if missing:
            work.append((r.species, r.accession, missing, ref_db, accept))
    print("  %d labelled species lack at least one of the five proteins" % len(work))

    rows = []
    with mp.Pool(jobs) as pool:
        for sp, got, msg in pool.imap_unordered(recover_one_genome, work):
            rows += got
            said = ", ".join("%s %s" % (r["gene"], "recovered" if r["status"] == "recovered"
                                        else "not found") for r in got)
            print("  %-34s %s" % (sp[:34], said if msg == "done" else msg))
    d = pd.DataFrame(rows)
    if not len(d):
        print("  nothing to look for")
        return
    d = d.sort_values(["gene", "species"])
    d.drop(columns=[c for c in ("protein", "cds") if c in d.columns]).to_csv(
        path("results", "recovered_orthologues.tsv"), sep="\t", index=False)

    rec_dir = ensure_dir(path("data", "interim", "recovered"))
    aln_dir = ensure_dir(path("data", "interim", "alignments_recovered"))
    got = d[d["status"] == "recovered"]
    for gene in FEATURE_GENES:
        g = got[got["gene"] == gene]
        if not len(g):
            for ext in (".aln.faa", ".aln.fna"):
                src = path("data", "interim", "alignments", gene + ext)
                if os.path.exists(src):
                    shutil.copy(src, os.path.join(aln_dir, gene + ext))
            continue
        prot = {r.species.replace(" ", "_"): r.protein for r in g.itertuples()}
        cds = {r.species.replace(" ", "_"): r.cds for r in g.itertuples()}
        write_fasta(prot, os.path.join(rec_dir, "%s.faa" % gene))
        write_fasta(cds, os.path.join(rec_dir, "%s.fna" % gene))
        both = read_fasta(path("data", "interim", "orthologs", "%s.faa" % gene))
        both.update(prot)
        both_nt = read_fasta(path("data", "interim", "orthologs", "%s.fna" % gene))
        both_nt.update(cds)
        faa = os.path.join(rec_dir, "%s_with_first_search.faa" % gene)
        write_fasta(both, faa)
        write_fasta(both_nt, faa[:-4] + ".fna")
        a = align_one_gene(faa, out_dir=aln_dir)
        for ext in (".aln.faa", ".aln.fna", ".trim.fna"):
            os.replace(os.path.join(aln_dir, "%s_with_first_search%s" % (gene, ext)),
                       os.path.join(aln_dir, gene + ext))
        print("  %-6s %d recovered, aligned again with the %d of the first search, %d codons"
              % (gene, len(g), len(both) - len(g), a["aligned_codons"]))
    print("  %d of %d missing proteins recovered, listed in results/recovered_orthologues.tsv"
          % (len(got), len(d)))


def main():
    ap = argparse.ArgumentParser(description="find the kinetochore orthologues, align them and test for selection")
    ap.add_argument("--stage", default="all",
                    choices=["all", "queries", "search", "collect", "align", "tree", "selection",
                             "selection_check", "recover"])
    ap.add_argument("--jobs", type=int, default=4, help="how many genomes to search at once")
    ap.add_argument("--threads", type=int, default=4,
                    help="threads for iqtree, and how many selection tests run at once")
    ap.add_argument("--limit", type=int, default=0, help="only the first N genomes, for a quick test")
    ap.add_argument("--force", action="store_true", help="search genomes again even if a hit table exists")
    args = ap.parse_args()

    need("makeblastdb", "tblastn")
    started = time.time()
    if args.stage in ("all", "queries"):
        build_queries()
    if args.stage in ("all", "search"):
        stage_search(args.jobs, args.force, args.limit)
    if args.stage in ("all", "collect"):
        stage_collect()
    if args.stage in ("all", "align"):
        stage_align(args.jobs)
    if args.stage in ("all", "tree"):
        stage_tree(args.threads)
    if args.stage in ("all", "selection"):
        stage_selection(args.threads)
    if args.stage in ("all", "selection_check"):
        stage_selection_check()
    if args.stage in ("all", "recover"):
        stage_recover(args.jobs)
    log_resources("02_orthologs_and_selection", started, "stage %s" % args.stage)


if __name__ == "__main__":
    main()
