#!/usr/bin/env python3
# shared helpers for the centromere and kinetochore benchmark
# downloads, checksums, the manifest, the resource log and a few fasta routines
# every script in this folder imports from here
#
# usage:
#   from lib_kcsc import repo_root, download, sha256_of, manifest_add

import hashlib
import json
import os
import resource
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request


################## where things live ##################
def repo_root():
    # the scripts folder sits directly under the repository root
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def path(*parts):
    return os.path.join(repo_root(), *parts)


def scratch_dir():
    # genome assemblies are downloaded here and deleted again straight away
    # the repository itself sits on a small disk, so we keep the big files somewhere else
    # set KCSC_SCRATCH if you want to choose the place yourself
    d = os.environ.get("KCSC_SCRATCH") or os.path.join(
        os.environ.get("TMPDIR", "/tmp"), "kcsc_scratch"
    )
    os.makedirs(d, exist_ok=True)
    return d


def ensure_dir(d):
    os.makedirs(d, exist_ok=True)
    return d


################## downloads with checksums ##################
def sha256_of(filename, chunk=1 << 20):
    h = hashlib.sha256()
    with open(filename, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            h.update(block)
    return h.hexdigest()


def download(url, out_file, tries=4, timeout=180, headers=None):
    # streams the file to disk so that a large assembly never sits in memory
    # NCBI and the publisher both time out now and then, so we try a few times
    ensure_dir(os.path.dirname(os.path.abspath(out_file)))
    req_headers = {"User-Agent": "kcsc-benchmark/1.0"}
    if headers:
        req_headers.update(headers)
    last = None
    for attempt in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers=req_headers)
            with urllib.request.urlopen(req, timeout=timeout) as r, open(out_file, "wb") as fh:
                shutil.copyfileobj(r, fh, 1 << 20)
            if os.path.getsize(out_file) == 0:
                raise OSError("the server sent an empty file")
            return out_file
        except (urllib.error.URLError, OSError, TimeoutError) as err:
            last = err
            wait = 3 * attempt
            print("    download failed (%s), waiting %ds and trying again" % (err, wait))
            time.sleep(wait)
    raise RuntimeError("could not download %s after %d tries: %s" % (url, tries, last))


def get_json(url, tries=4, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": "kcsc-benchmark/1.0"})
    last = None
    for attempt in range(1, tries + 1):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
        except (urllib.error.URLError, OSError, TimeoutError, ValueError) as err:
            last = err
            time.sleep(3 * attempt)
    raise RuntimeError("could not read %s after %d tries: %s" % (url, tries, last))


################## the manifest ##################
MANIFEST = "data/manifest.tsv"
MANIFEST_COLS = ["kind", "name", "url", "local_file", "bytes", "sha256", "retrieved_utc"]


def manifest_add(kind, name, url, local_file):
    # one row per downloaded file, so that anyone can check they have the same bytes we had
    mf = path(MANIFEST)
    new = not os.path.exists(mf)
    row = [
        kind,
        name,
        url,
        os.path.relpath(local_file, repo_root()) if local_file.startswith(repo_root()) else local_file,
        str(os.path.getsize(local_file)),
        sha256_of(local_file),
        time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    ]
    seen = set()
    if not new:
        with open(mf) as fh:
            for line in fh.read().splitlines()[1:]:
                if line:
                    seen.add(tuple(line.split("\t")[:3]))
    if tuple(row[:3]) in seen:
        return
    with open(mf, "a") as fh:
        if new:
            fh.write("\t".join(MANIFEST_COLS) + "\n")
        fh.write("\t".join(row) + "\n")


################## resource log ##################
def _peak_rss_mb():
    # ru_maxrss is in kilobytes on linux
    me = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    kids = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return max(me, kids) / 1024.0


def log_resources(step, started, extra=""):
    # peak memory and wall clock time for one step, appended to logs/resources.tsv
    out = path("logs", "resources.tsv")
    ensure_dir(os.path.dirname(out))
    new = not os.path.exists(out)
    with open(out, "a") as fh:
        if new:
            fh.write("step\twall_seconds\tpeak_rss_mb\tfinished_utc\tnote\n")
        fh.write(
            "%s\t%.1f\t%.1f\t%s\t%s\n"
            % (
                step,
                time.time() - started,
                _peak_rss_mb(),
                time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                extra,
            )
        )
    print("%s: finished in %.1f s, peak memory %.0f MB" % (step, time.time() - started, _peak_rss_mb()))


def dir_size_mb(d):
    total = 0
    for root, _dirs, files in os.walk(d):
        for f in files:
            fp = os.path.join(root, f)
            if os.path.exists(fp):
                total += os.path.getsize(fp)
    return total / (1024.0 * 1024.0)


################## small fasta routines ##################
def read_fasta(filename):
    # returns a plain dict of name to sequence, the names keep everything after the > sign
    seqs = {}
    name = None
    parts = []
    opener = open
    if filename.endswith(".gz"):
        import gzip

        opener = gzip.open
    with opener(filename, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name = line[1:]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def write_fasta(seqs, filename, width=60):
    ensure_dir(os.path.dirname(os.path.abspath(filename)))
    with open(filename, "w") as fh:
        for name, seq in seqs.items():
            fh.write(">%s\n" % name)
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")
    return filename


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L",
    "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S",
    "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A",
    "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N",
    "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R",
    "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(dna):
    dna = dna.upper().replace("-", "")
    out = []
    for i in range(0, len(dna) - 2, 3):
        out.append(CODON_TABLE.get(dna[i : i + 3], "X"))
    return "".join(out)


def revcomp(dna):
    table = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")
    return dna.translate(table)[::-1]


################## running other programs ##################
def run(cmd, quiet=True, check=True):
    # cmd is a list, never a string, so that species names with spaces cause no trouble
    res = subprocess.run(
        cmd,
        stdout=subprocess.PIPE if quiet else None,
        stderr=subprocess.STDOUT if quiet else None,
        text=True,
    )
    if check and res.returncode != 0:
        tail = (res.stdout or "")[-1500:]
        raise RuntimeError("%s failed with code %d\n%s" % (cmd[0], res.returncode, tail))
    return res.stdout or ""


def have(program):
    return shutil.which(program) is not None


def need(*programs):
    missing = [p for p in programs if not have(p)]
    if missing:
        sys.exit(
            "these programs are not on the path: %s\n"
            "make the environment first with conda env create -f environment.yml "
            "and then activate it" % ", ".join(missing)
        )


################## the five target proteins and the controls ##################
# the inner kinetochore proteins that touch centromeric DNA
# the systematic names are the S. cerevisiae S288C ones, used as blast queries
TARGETS = {
    "CSE4": "YKL049C",
    "MIF2": "YKL089W",
    "CBF1": "YJR060W",
    "NDC10": "YBR275C",
    "CEP3": "YMR168C",
}

# the negative controls go through exactly the same code, start to finish
# canonical H3 and H4 plus two chromatin proteins that bind DNA away from the centromere
CONTROLS = {
    "HHT1": "YBR010W",
    "HHT2": "YNL031C",
    "HHF1": "YBR009C",
    "RAP1": "YNL216W",
    "ABF1": "YKL112W",
}


def all_proteins():
    merged = dict(TARGETS)
    merged.update(CONTROLS)
    return merged
