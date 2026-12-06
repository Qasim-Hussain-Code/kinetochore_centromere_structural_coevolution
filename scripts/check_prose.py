#!/usr/bin/env python3
# checks the writing rules this repository holds itself to
# no emoji, no em dash or en dash, no curly quotes, nothing outside plain ascii
# and none of the filler words that creep into technical prose
# run it before every commit, it takes under a second
#
# usage:
#   python scripts/check_prose.py
#   python scripts/check_prose.py --quiet

import argparse
import os
import re
import sys

CHECKED = (".py", ".md", ".yml", ".yaml", ".sh", ".tsv", ".json")
SKIP_DIRS = {".git", "__pycache__", "data", "logs", ".venv"}

# this file has to skip itself
# it holds the list of words it looks for, and the dash characters it has to recognise
SKIP_FILES = {"check_prose.py"}

# the filler words, as whole words only
FILLER = [
    "delve", "tapestry", "testament", "crucial", "intricate", "meticulous",
    "seamless", "leverage", "showcase", "foster", "transformative",
    "groundbreaking", "comprehensive", "holistic", "multifaceted", "realm",
    "pivotal", "moreover", "furthermore", "in conclusion",
]

# underscore and highlight are only a problem when used to mean emphasise
# the plain noun is fine, so we look at how the word is used
FILLER_IN_CONTEXT = [
    (r"\bunderscor(?:e|es|ed|ing)\s+(?:the|that|how|a|an|our)\b", "underscore used to mean emphasise"),
    (r"\bhighlight(?:s|ed|ing)?\s+(?:the|that|how|a|an|our)\b", "highlight used to mean emphasise"),
    (r"\bplays? a vital role\b", "plays a vital role"),
    (r"\bnot just\b", "not just"),
    (r"\bnot only\b", "not only"),
    (r"\brobust\s+(?:result|evidence|signal|finding|conclusion)", "robust used as praise"),
]


def files_to_check(root):
    for folder, dirs, names in os.walk(root):
        dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        for n in sorted(names):
            if n in SKIP_FILES:
                continue
            if n.endswith(CHECKED) or n == ".gitignore":
                yield os.path.join(folder, n)


def main():
    ap = argparse.ArgumentParser(description="check the writing rules of this repository")
    ap.add_argument("--quiet", action="store_true", help="only print the final verdict")
    args = ap.parse_args()

    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    problems = []

    for fn in files_to_check(root):
        rel = os.path.relpath(fn, root)
        try:
            with open(fn, encoding="utf-8") as fh:
                lines = fh.read().splitlines()
        except (UnicodeDecodeError, OSError):
            problems.append((rel, 0, "this file is not readable as utf-8 text"))
            continue

        for i, line in enumerate(lines, start=1):
            for ch in line:
                if ord(ch) > 127:
                    name = {
                        "\u2014": "em dash", "\u2013": "en dash", "\u2018": "curly quote",
                        "\u2019": "curly quote", "\u201c": "curly quote", "\u201d": "curly quote",
                        "\u00e5": "non-ascii letter", "\u00c5": "angstrom sign",
                    }.get(ch, "character outside ascii")
                    problems.append((rel, i, "%s (%s)" % (name, hex(ord(ch)))))
                    break

            low = line.lower()
            for word in FILLER:
                if re.search(r"\b%s\b" % re.escape(word), low):
                    problems.append((rel, i, "filler word: %s" % word))
            for pattern, label in FILLER_IN_CONTEXT:
                if re.search(pattern, low):
                    problems.append((rel, i, "filler phrase: %s" % label))

    if problems:
        for rel, i, msg in problems:
            print("%s:%d  %s" % (rel, i, msg))
        print("")
        print("%d problems to fix" % len(problems))
        sys.exit(1)

    if not args.quiet:
        print("prose check: clean")


if __name__ == "__main__":
    main()
