# data

Nothing in this folder is tracked by git except this file and `manifest.tsv`. Everything else
is downloaded or derived, and `scripts/01_fetch_data.py` puts it back.

| Folder | What lands here |
| --- | --- |
| `raw/` | the two supplementary tables of Helsen et al. 2026, and the S. cerevisiae reference proteins and coding sequences |
| `raw/figshare/` | the species tree, the aBSREL results for all 20 proteins and the five kinetochore protein sets Helsen et al. deposited on figshare, which step 07 compares ours with |
| `interim/` | the tidy centromere and species tables, the query set, one hit table per genome, the orthologue files and the alignments, and in `recovered/` and `alignments_recovered/` what the second search found |
| `structures/` | the eight PDB entries, as gzipped mmCIF |
| `predictions/` | where to put the AlphaFold 3 or Boltz-1 output, one folder per bundle, named as in `results/prediction_bundles.tsv` |

`manifest.tsv` is tracked on purpose. It holds the URL, size, sha256 and the time of download
for every file that came in from outside, so anyone can check they are working from the same
bytes.

The genome assemblies are not kept. Each one is downloaded, searched with tblastn and deleted
before the next download starts, which keeps this folder small enough to live on a laptop.
