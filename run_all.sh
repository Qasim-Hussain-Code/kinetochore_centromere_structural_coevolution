#!/bin/bash
# runs the whole benchmark in order, start to finish
#
# usage:
#   ./run_all.sh                 everything
#   ./run_all.sh --from 04       from step 04 onwards
#   ./run_all.sh --only 03       just step 03
#   ./run_all.sh --jobs 6        how many genomes or genes to work on at once
#   ./run_all.sh --threads 8     how many threads the tree uses, and how many selection tests run at once
#   ./run_all.sh --help

set -euo pipefail

JOBS=4
THREADS=4
FROM="01"
ONLY=""

################## read the options ##################
while [ $# -gt 0 ]; do
    case "$1" in
        --from) FROM="$2"; shift 2 ;;
        --only) ONLY="$2"; shift 2 ;;
        --jobs) JOBS="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --help|-h)
            sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'
            exit 0 ;;
        *) echo "run_all.sh: I do not know the option $1, try --help" >&2; exit 1 ;;
    esac
done

# the steps are compared as text, so a 4 has to become 04 or no step would match
pad_step () {
    case "$1" in
        ''|*[!0-9]*) echo "run_all.sh: $2 needs a step number from 01 to 10, not '$1'" >&2; exit 1 ;;
    esac
    printf "%02d" "$((10#$1))"
}
FROM=$(pad_step "$FROM" --from)
if [ -n "$ONLY" ]; then ONLY=$(pad_step "$ONLY" --only); fi

################## check this computer ##################
PY="${KCSC_PYTHON:-python}"
if ! command -v "$PY" > /dev/null; then
    echo "run_all.sh: python is not on the path"
    echo "make the environment first with conda env create -f environment.yml and activate it"
    exit 1
fi
for prog in mafft tblastn makeblastdb blastp trimal iqtree2; do
    if ! command -v "$prog" > /dev/null; then
        echo "run_all.sh: $prog is not on the path"
        echo "make the environment first with conda env create -f environment.yml and activate it"
        exit 1
    fi
done
if ! command -v hyphy > /dev/null; then
    echo "run_all.sh: hyphy is not here, so the selection tests will be skipped"
    echo "everything else still runs"
fi

# mafft and the blast databases write a lot of small files
# they go to the scratch folder, not into the repository
export KCSC_SCRATCH="${KCSC_SCRATCH:-${TMPDIR:-/tmp}/kcsc_scratch}"
mkdir -p "$KCSC_SCRATCH"
echo "scratch folder: $KCSC_SCRATCH"

# write down the version of every program, so a run can be compared with ours
mkdir -p logs
{
    printf "program\tversion\n"
    printf "python\t%s\n" "$("$PY" --version 2>&1 | head -1)"
    printf "mafft\t%s\n" "$(mafft --version 2>&1 | head -1)"
    printf "tblastn\t%s\n" "$(tblastn -version 2>&1 | head -1)"
    printf "trimal\t%s\n" "$(trimal --version 2>&1 | grep -m1 trimAl)"
    printf "iqtree2\t%s\n" "$(iqtree2 --version 2>&1 | grep -m1 IQ-TREE)"
    if command -v hyphy > /dev/null; then
        printf "hyphy\t%s\n" "$(hyphy --version 2>&1 | head -1)"
    fi
    "$PY" -c '
import importlib.metadata as m
for p in ["numpy", "pandas", "scipy", "scikit-learn", "matplotlib", "statsmodels",
          "biopython", "gemmi", "dendropy"]:
    print("%s\t%s" % (p, m.version(p)))
'
} > logs/tool_versions.tsv
echo "program versions written to logs/tool_versions.tsv"

run_step () {
    local num="$1"; shift
    if [ -n "$ONLY" ] && [ "$ONLY" != "$num" ]; then return 0; fi
    if [ -z "$ONLY" ] && [ "$num" \< "$FROM" ]; then return 0; fi
    echo ""
    echo "=============== step $num ==============="
    "$PY" "$@"
}

# the small checks on the core functions first, a second or two, a failure stops the run here
"$PY" -m unittest discover -s tests -q

################## the steps ##################
# the tables, the assembly records and the structures
run_step 01 scripts/01_fetch_data.py

# the long one, it searches every genome, builds the alignments and the tree
# and runs the selection tests on the discovery genus
# on our laptop the search took 10 min with its scratch folder on a USB drive, collecting the
# orthologues 5 min, the alignments 6 min, the tree 70 min, the selection tests 4 min, their
# check on more threads 13 min and the second search 3 min
# the tree took between 54 and 82 min over our last five runs, depending on what else ran
run_step 02 scripts/02_orthologs_and_selection.py --stage queries
run_step 02 scripts/02_orthologs_and_selection.py --stage search --jobs "$JOBS"
run_step 02 scripts/02_orthologs_and_selection.py --stage collect
run_step 02 scripts/02_orthologs_and_selection.py --stage align --jobs "$JOBS"
run_step 02 scripts/02_orthologs_and_selection.py --stage tree --threads "$THREADS"
run_step 02 scripts/02_orthologs_and_selection.py --stage selection --threads "$THREADS"
# the same selection tests on 2, 4 and 8 threads, to show how far the P values move
run_step 02 scripts/02_orthologs_and_selection.py --stage selection_check
# a second search for the proteins the first one missed, used by analysis E of step 08 only
run_step 02 scripts/02_orthologs_and_selection.py --stage recover --jobs "$JOBS"

# the DNA contacts, the labels, the features, then the model is fitted once and frozen
run_step 03 scripts/03_interface_and_frozen_model.py --stage all

# the controls, this is the part that can refute the whole thing
run_step 04 scripts/04_run_control_suite.py

# the input bundles for the GPU runs, and the reader for whatever comes back
run_step 05 scripts/05_prepare_af3_boltz_inputs.py
run_step 06 scripts/06_score_complexes.py

# our tree, labels and selection tests set against the ones Helsen et al. published
run_step 07 scripts/07_compare_with_paper.py

# the second endpoint, the assembly sensitivity check, the wider discovery clade, the labels
# from the other ancestral states and the proteins the second search recovered
run_step 08 scripts/08_secondary_analyses.py

# the five figures of the benchmark, which draw on all of the above
run_step 09 scripts/09_generate_figures.py

# the CDEI and CDEIII readers and how their sites have drifted, the study of docs/cdei_plan.md
run_step 10 scripts/10_cdei_readers.py

echo ""
echo "=============== done ==============="
echo "the benchmark table is in results/benchmark_summary.tsv"
echo "what each control said is in results/control_verdicts.tsv"
echo "how it all compares with the published tree and selection tests is in results/comparison_with_paper.tsv"
echo "times and peak memory per step are in logs/resources.tsv"
