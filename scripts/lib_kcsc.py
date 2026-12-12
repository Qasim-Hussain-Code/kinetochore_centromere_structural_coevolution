#!/usr/bin/env python3
# helpers shared by the scripts

import hashlib
import json
import math
import os
import resource
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request

import numpy as np


def repo_root():
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def path(*parts):
    return os.path.join(repo_root(), *parts)


def scratch_dir():
    # genomes go to KCSC_SCRATCH if it is set, and are deleted once searched
    d = os.environ.get("KCSC_SCRATCH") or os.path.join(
        os.environ.get("TMPDIR", "/tmp"), "kcsc_scratch"
    )
    os.makedirs(d, exist_ok=True)
    return d


def ensure_dir(d):
    os.makedirs(d, exist_ok=True)
    return d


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


MANIFEST = "data/manifest.tsv"
MANIFEST_COLS = ["kind", "name", "url", "local_file", "bytes", "sha256", "retrieved_utc"]


def manifest_add(kind, name, url, local_file):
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
    seen = {}
    if not new:
        with open(mf) as fh:
            for line in fh.read().splitlines()[1:]:
                if line:
                    f = line.split("\t")
                    seen[tuple(f[:3])] = f[5]
    if tuple(row[:3]) in seen:
        if seen[tuple(row[:3])] != row[5]:
            print("  warning: %s is not the same file we downloaded, its sha256 differs from "
                  "the one in data/manifest.tsv" % name)
        return
    with open(mf, "a") as fh:
        if new:
            fh.write("\t".join(MANIFEST_COLS) + "\n")
        fh.write("\t".join(row) + "\n")


def _peak_rss_mb():
    me = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    kids = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return max(me, kids) / 1024.0


def log_resources(step, started, extra=""):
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


def read_fasta(filename):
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


AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O",
}

# Grantham 1974, a distance of 100 or more counts as radical
GRANTHAM_PROPS = {
    "A": (0.00, 8.1, 31.0), "R": (0.65, 10.5, 124.0), "N": (1.33, 11.6, 56.0),
    "D": (1.38, 13.0, 54.0), "C": (2.75, 5.5, 55.0), "Q": (0.89, 10.5, 85.0),
    "E": (0.92, 12.3, 83.0), "G": (0.74, 9.0, 3.0), "H": (0.58, 10.4, 96.0),
    "I": (0.00, 5.2, 111.0), "L": (0.00, 4.9, 111.0), "K": (0.33, 11.3, 119.0),
    "M": (0.00, 5.7, 105.0), "F": (0.00, 5.2, 132.0), "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32.0), "T": (0.71, 8.6, 61.0), "W": (0.13, 5.4, 170.0),
    "Y": (0.20, 6.2, 136.0), "V": (0.00, 5.9, 84.0),
}
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0.5}

# maximum side chain areas from Tien et al. 2013
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0, "Q": 225.0,
    "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0, "L": 201.0, "K": 236.0,
    "M": 224.0, "F": 240.0, "P": 159.0, "S": 155.0, "T": 172.0, "W": 285.0,
    "Y": 263.0, "V": 174.0,
}

RADICAL_CUTOFF = 100.0


def grantham(a, b):
    if a not in GRANTHAM_PROPS or b not in GRANTHAM_PROPS:
        return 0.0
    c1, p1, v1 = GRANTHAM_PROPS[a]
    c2, p2, v2 = GRANTHAM_PROPS[b]
    return 50.723 * math.sqrt(
        1.833 * (c1 - c2) ** 2 + 0.1018 * (p1 - p2) ** 2 + 0.000399 * (v1 - v2) ** 2
    )


def commonest(items):
    # sorted first, because set order changes between runs
    if not items:
        return None
    return max(sorted(set(items)), key=items.count)


def entropy_of(column):
    letters = [c for c in column if c != "-"]
    if len(letters) < 2:
        return 0.0
    counts = {}
    for c in letters:
        counts[c] = counts.get(c, 0) + 1
    h = 0.0
    for v in counts.values():
        p = v / len(letters)
        h -= p * math.log(p)
    return h / math.log(20)


def nei_gojobori(seq1, seq2):
    nd = sd = n_sites = s_sites = 0.0
    for i in range(0, min(len(seq1), len(seq2)) - 2, 3):
        c1, c2 = seq1[i : i + 3].upper(), seq2[i : i + 3].upper()
        if "-" in c1 or "-" in c2 or "N" in c1 or "N" in c2:
            continue
        if c1 not in CODON_TABLE or c2 not in CODON_TABLE:
            continue
        for codon in (c1, c2):
            syn = 0.0
            aa = CODON_TABLE[codon]
            for p in range(3):
                for base in "ACGT":
                    if base == codon[p]:
                        continue
                    alt = codon[:p] + base + codon[p + 1 :]
                    if CODON_TABLE.get(alt) == aa:
                        syn += 1.0 / 3.0
            s_sites += syn / 2.0
            n_sites += (3.0 - syn) / 2.0
        if c1 == c2:
            continue
        diffs = [p for p in range(3) if c1[p] != c2[p]]
        if CODON_TABLE[c1] == CODON_TABLE[c2]:
            sd += len(diffs)
        elif len(diffs) == 1:
            nd += 1
        else:
            nd += len(diffs) * 0.5
            sd += len(diffs) * 0.5
    pn = nd / n_sites if n_sites > 0 else float("nan")
    ps = sd / s_sites if s_sites > 0 else float("nan")
    return pn, ps


BOOTSTRAPS = 2000
RANDOM_SEED = 20261206


def auroc(y, s):
    y = np.asarray(y)
    s = np.asarray(s, dtype=float)
    # species with no score are dropped, argsort would rank nan highest
    keep = ~np.isnan(s)
    y, s = y[keep], s[keep]
    pos, neg = s[y == 1], s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return np.nan
    order = np.argsort(np.concatenate([pos, neg]), kind="mergesort")
    ranks = np.empty(len(order), dtype=float)
    ranks[order] = np.arange(1, len(order) + 1)
    allv = np.concatenate([pos, neg])
    for v in np.unique(allv):
        m = allv == v
        if m.sum() > 1:
            ranks[m] = ranks[m].mean()
    r_pos = ranks[: len(pos)].sum()
    return (r_pos - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))


def pr_auc(y, s):
    y = np.asarray(y)
    s = np.asarray(s, dtype=float)
    keep = ~np.isnan(s)
    y, s = y[keep], s[keep]
    if y.sum() == 0:
        return np.nan
    order = np.argsort(-s, kind="mergesort")
    y = y[order]
    tp = np.cumsum(y)
    fp = np.cumsum(1 - y)
    prec = tp / np.maximum(tp + fp, 1)
    rec = tp / y.sum()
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


def genus_bootstrap_ci(y, score, genus, n=BOOTSTRAPS, seed=RANDOM_SEED):
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    score = np.asarray(score, dtype=float)
    genus = np.asarray(genus)
    members = [np.where(genus == g)[0] for g in np.unique(genus)]
    vals = []
    for _ in range(n):
        pick = rng.integers(0, len(members), len(members))
        take = np.concatenate([members[i] for i in pick])
        a = auroc(y[take], score[take])
        if a == a:
            vals.append(a)
    if not vals:
        return (np.nan, np.nan)
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def rotated_tip_order(node, rng):
    if not node["children"]:
        return [node["name"]]
    kids = list(node["children"])
    rng.shuffle(kids)
    out = []
    for ch in kids:
        out.extend(rotated_tip_order(ch, rng))
    return out


def read_tree_newick(filename):
    with open(filename) as fh:
        text = fh.read().strip().rstrip(";")
    pos = [0]

    def parse():
        node = {"children": [], "name": "", "length": 0.0}
        if text[pos[0]] == "(":
            pos[0] += 1
            while True:
                node["children"].append(parse())
                if text[pos[0]] == ",":
                    pos[0] += 1
                    continue
                if text[pos[0]] == ")":
                    pos[0] += 1
                    break
        if pos[0] < len(text) and text[pos[0]] == "'":
            pos[0] += 1
            start = pos[0]
            while pos[0] < len(text) and text[pos[0]] != "'":
                pos[0] += 1
            node["name"] = text[start : pos[0]].strip()
            pos[0] += 1
        else:
            start = pos[0]
            while pos[0] < len(text) and text[pos[0]] not in ",):":
                pos[0] += 1
            node["name"] = text[start : pos[0]].strip()
        if pos[0] < len(text) and text[pos[0]] == ":":
            pos[0] += 1
            start = pos[0]
            while pos[0] < len(text) and text[pos[0]] not in ",)":
                pos[0] += 1
            try:
                node["length"] = float(text[start : pos[0]])
            except ValueError:
                node["length"] = 0.0
        return node

    return parse()


def tip_names(node):
    if not node["children"]:
        return [node["name"]]
    out = []
    for ch in node["children"]:
        out.extend(tip_names(ch))
    return out


def root_distances(node, acc=0.0, out=None):
    if out is None:
        out = {}
    d = acc + node.get("length", 0.0)
    if not node["children"]:
        out[node["name"]] = d
    for ch in node["children"]:
        root_distances(ch, d, out)
    return out


def patristic_to(tree, target):
    paths = {}

    def walk(node, path):
        path = path + [node]
        if not node["children"]:
            paths[node["name"]] = path
        for ch in node["children"]:
            walk(ch, path)

    walk(tree, [])
    if target not in paths:
        return {}
    tpath = paths[target]
    tset = {id(n): i for i, n in enumerate(tpath)}
    out = {}
    for name, p in paths.items():
        common = None
        for n in reversed(p):
            if id(n) in tset:
                common = n
                break
        if common is None:
            continue
        d = 0.0
        for n in p[p.index(common) + 1 :]:
            d += n.get("length", 0.0)
        for n in tpath[tset[id(common)] + 1 :]:
            d += n.get("length", 0.0)
        out[name] = d
    return out


def brownian_ancestral(tree, values):
    def up(node):
        if not node["children"]:
            x = values.get(node["name"])
            node["x"], node["v"] = x, 0.0 if x is not None else None
            return
        est, prec = 0.0, 0.0
        for ch in node["children"]:
            up(ch)
            if ch["x"] is None:
                continue
            vv = ch["v"] + max(ch["length"], 1e-9)
            est += ch["x"] / vv
            prec += 1.0 / vv
        if prec == 0:
            node["x"], node["v"] = None, None
        else:
            node["v"] = 1.0 / prec
            node["x"] = est * node["v"]

    def down(node, up_x, up_v):
        parts = []
        if node["x"] is not None:
            parts.append((node["x"], node["v"]))
        if up_x is not None:
            parts.append((up_x, up_v))
        if parts:
            prec = sum(1.0 / max(v, 1e-9) for _x, v in parts)
            node["anc"] = sum(x / max(v, 1e-9) for x, v in parts) / prec
        else:
            node["anc"] = None
        for ch in node["children"]:
            others = [(c["x"], c["v"] + max(c["length"], 1e-9))
                      for c in node["children"] if c is not ch and c["x"] is not None]
            if up_x is not None:
                others.append((up_x, up_v))
            if others:
                prec = sum(1.0 / max(v, 1e-9) for _x, v in others)
                ox = sum(x / max(v, 1e-9) for x, v in others) / prec
                ov = 1.0 / prec + max(ch["length"], 1e-9)
            else:
                ox, ov = None, None
            ch["expected_without_self"] = ox

            sibs = [(c["x"], c["v"] + max(c["length"], 1e-9))
                    for c in node["children"] if c is not ch and c["x"] is not None]
            if sibs:
                prec = sum(1.0 / max(v, 1e-9) for _x, v in sibs)
                ch["expected_from_siblings"] = sum(x / max(v, 1e-9) for x, v in sibs) / prec
            else:
                ch["expected_from_siblings"] = ox
            down(ch, ox, ov)

    up(tree)
    down(tree, None, None)
    return tree


def clade_root_state(tree, values):
    wanted = set(values)

    def count(node):
        if not node["children"]:
            node["_in"] = 1 if node["name"] in wanted else 0
            return node["_in"]
        node["_in"] = sum(count(ch) for ch in node["children"])
        return node["_in"]

    total = count(tree)
    if total == 0:
        return None

    node = tree
    while True:
        deeper = [ch for ch in node["children"] if ch.get("_in", 0) == total]
        if not deeper:
            break
        node = deeper[0]

    def up(n):
        if not n["children"]:
            x = values.get(n["name"])
            n["_x"], n["_v"] = x, 0.0 if x is not None else None
            return
        est, prec = 0.0, 0.0
        for ch in n["children"]:
            up(ch)
            if ch["_x"] is None:
                continue
            vv = ch["_v"] + max(ch["length"], 1e-9)
            est += ch["_x"] / vv
            prec += 1.0 / vv
        if prec == 0:
            n["_x"], n["_v"] = None, None
        else:
            n["_v"] = 1.0 / prec
            n["_x"] = est * n["_v"]

    up(node)
    return node["_x"]


def ancestral_lengths(tree, medians):
    logs = {k: math.log(v) for k, v in medians.items()}
    brownian_ancestral(tree, logs)
    whole = {k: math.exp(v) for k, v in
             collect_parent_states(tree, None, None, "expected_without_self").items()
             if v is not None and k in logs}
    by_genus = {}
    for k, v in logs.items():
        by_genus.setdefault(k.split("_")[0], {})[k] = v
    genus_root = {}
    for tips in by_genus.values():
        if len(tips) >= 2:
            est = clade_root_state(tree, tips)
            if est is not None:
                genus_root.update({k: math.exp(est) for k in tips})
    return whole, genus_root


def genus_root_without_self(tree, medians):
    logs = {k: math.log(v) for k, v in medians.items()}
    by_genus = {}
    for k, v in logs.items():
        by_genus.setdefault(k.split("_")[0], {})[k] = v
    out = {}
    for tips in by_genus.values():
        if len(tips) < 2:
            continue
        for k in tips:
            est = clade_root_state(tree, {o: v for o, v in tips.items() if o != k})
            if est is not None:
                out[k] = math.exp(est)
    return out


def discrete_genus_roots(tree, medians, width=10.0, jumps=False):
    import numpy as np
    from scipy.optimize import minimize_scalar

    idx = {k: int(round(v / width)) for k, v in medians.items()}
    lo, hi = min(idx.values()) - 1, max(idx.values()) + 1
    n = hi - lo + 1
    Q = np.zeros((n, n))
    if jumps:
        Q[:, :] = 1.0 / (n - 1)
        np.fill_diagonal(Q, 0.0)
    for i in range(n - 1):
        if not jumps:
            Q[i, i + 1] = Q[i + 1, i] = 1.0
    Q -= np.diag(Q.sum(axis=1))
    lam, V = np.linalg.eigh(Q)

    nodes, parent = [], {}

    def walk(node, up):
        nodes.append(node)
        parent[id(node)] = up
        for ch in node["children"]:
            walk(ch, node)

    walk(tree, None)

    def leaf_vector(node):
        if node["name"] in idx:
            v = np.zeros(n)
            v[idx[node["name"]] - lo] = 1.0
            return v
        return np.ones(n)

    def transition(t, rate):
        return (V * np.exp(lam * rate * max(t, 0.0))) @ V.T

    def inside(rate):
        L, logscale = {}, 0.0
        for node in reversed(nodes):
            if not node["children"]:
                L[id(node)] = leaf_vector(node)
                continue
            v = np.ones(n)
            for ch in node["children"]:
                v = v * (transition(ch["length"], rate) @ L[id(ch)])
            m = v.max()
            L[id(node)] = v / m
            logscale += np.log(m)
        return L, logscale + np.log(L[id(tree)].mean())

    best = minimize_scalar(lambda x: -inside(10.0 ** x)[1], bounds=(-3, 4), method="bounded")
    rate = 10.0 ** best.x
    L, loglik = inside(rate)

    O = {id(tree): np.ones(n) / n}
    for node in nodes:
        kids = node["children"]
        if not kids:
            continue
        msgs = [transition(ch["length"], rate) @ L[id(ch)] for ch in kids]
        for i, ch in enumerate(kids):
            v = O[id(node)].copy()
            for j, m in enumerate(msgs):
                if j != i:
                    v = v * m
            o = transition(ch["length"], rate).T @ v
            O[id(ch)] = o / o.sum()

    def tips_below(node):
        if not node["children"]:
            return {node["name"]}
        out = set()
        for ch in node["children"]:
            out |= tips_below(ch)
        return out

    below = {id(node): tips_below(node) for node in nodes}
    by_genus = {}
    for k in medians:
        by_genus.setdefault(k.split("_")[0], set()).add(k)
    roots = {}
    for genus, tips in by_genus.items():
        on_tree = tips & below[id(tree)]
        if not on_tree:
            continue
        node = min((nd for nd in nodes if on_tree <= below[id(nd)]), key=lambda nd: len(below[id(nd)]))
        if not node["children"]:
            node = parent[id(node)]
        post = L[id(node)] * O[id(node)]
        post = post / post.sum()
        k = int(np.argmax(post))
        roots[genus] = ((k + lo) * width, float(post[k]))
    return roots, rate, float(loglik)


def root_newick(tree_in, tree_out, is_outgroup):
    import dendropy
    tree = dendropy.Tree.get(path=tree_in, schema="newick", preserve_underscores=True)
    everyone = frozenset(t.label for t in tree.taxon_namespace)

    support = {}
    for node in tree.internal_nodes():
        if node.label:
            below = frozenset(leaf.taxon.label for leaf in node.leaf_iter())
            support[below] = support[everyone - below] = node.label

    out = [t for t in tree.taxon_namespace if is_outgroup(t.label)]
    ingroup = [t for t in tree.taxon_namespace if not is_outgroup(t.label)]
    # split the tip's branch in two, or dendropy leaves it with no length
    first = tree.find_node_with_taxon_label(ingroup[0].label).edge
    half_first = (first.length or 0.0) / 2
    tree.reroot_at_edge(first, length1=half_first, length2=half_first,
                        update_bipartitions=True)
    mrca = tree.mrca(taxa=out)
    one_clade = len(mrca.leaf_nodes()) == len(out)
    half = (mrca.edge.length or 0.0) / 2
    tree.reroot_at_edge(mrca.edge, length1=half, length2=half, update_bipartitions=True)

    for node in tree.internal_nodes():
        below = frozenset(leaf.taxon.label for leaf in node.leaf_iter())
        node.label = support.get(below)
    tree.write(path=tree_out, schema="newick", suppress_rooting=True, unquoted_underscores=True)
    return one_clade


def collect_parent_states(tree, out=None, parent=None, key="expected_from_siblings"):
    if out is None:
        out = {}
    if not tree["children"]:
        if parent is not None:
            out[tree["name"]] = tree.get(key)
        return out
    for ch in tree["children"]:
        collect_parent_states(ch, out, tree, key)
    return out


def run(cmd, quiet=True, check=True, cwd=None):
    res = subprocess.run(
        cmd,
        stdout=subprocess.PIPE if quiet else None,
        stderr=subprocess.STDOUT if quiet else None,
        text=True,
        cwd=cwd,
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


TARGETS = {
    "CSE4": "YKL049C",
    "MIF2": "YKL089W",
    "CBF1": "YJR060W",
    "NDC10": "YGR140W",
    "CEP3": "YMR168C",
}

CONTROLS = {
    "HHT1": "YBR010W",
    "HHT2": "YNL031C",
    "HHF1": "YBR009C",
    "RAP1": "YNL216W",
    "ABF1": "YKL112W",
}


NUCLEOSOME = {
    "HTA1": "YDR225W",
    "HTB1": "YDR224C",
}


def all_proteins():
    merged = dict(TARGETS)
    merged.update(CONTROLS)
    merged.update(NUCLEOSOME)
    return merged
