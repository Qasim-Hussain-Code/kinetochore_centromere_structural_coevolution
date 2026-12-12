# Kinetochore centromere structural coevolution

A benchmark that asks whether changes at the DNA contacts of four inner kinetochore proteins, fitted on one budding yeast genus and then frozen, predict centromere transitions in genera the model never saw. It builds on the centromere atlas of Helsen et al. (2026), 163 NCBI genomes and eight cryo-EM structures, and also asks how the residues that read centromere DNA have changed.

## Overview

The pipeline:
- downloads the centromere atlas, the genome records, the structures and the files Helsen et al. deposited
- finds Cse4, Mif2, Cbf1, Ndc10 and Cep3 in each genome by tblastn and a reciprocal best hit, and searches again for any it missed
- aligns them, builds a species tree from 28 housekeeping proteins and runs aBSREL on Jamesozyma
- labels each species by its CDEII length against the reconstructed length at its genus root
- fits five features of the residues within 5.0 A of DNA on Jamesozyma and freezes the model
- scores the held out species against four controls and the paper's own data
- writes AlphaFold 3 and Boltz-1 bundles and draws the figures
- compares the residues that read CDEI and CDEIII with how those two sites have changed

## Result

A species counts as positive when its median CDEII length sits 8 bp or more from the reconstructed length at its genus root, or when its genome holds two length classes. On the 117 held out species, 20 of them positive, the frozen signature reaches an AUROC of 0.55 (95 per cent interval 0.40 to 0.70). It does not transfer, and all four refutation rules, the first four rows below, hold.

| check | result | verdict |
| --- | --- | --- |
| transfer interval clears chance | AUROC 0.55, interval 0.40 to 0.70 | fail |
| beats a sister clade permutation null | p = 0.41 | fail |
| beats 1,000 connected surface patches of the same size, while H3 does not | radical fraction 0.65 against a 95th percentile of 0.80, H3 at 0.50 | fail |
| beats a model with no structure | delta AUROC -0.08, interval -0.21 to 0.05 | fail |
| no feature tracks assembly quality more than the label | 3 of 5 features flagged | fail |

A model with no structure, built from divergence, protein length and GC content, does better, at 0.63 (0.51 to 0.74). Lachancea gives 12 of the 20 positives, because its genus root, 137 bp, falls between its groups near 94 and 163 bp, and without it the AUROC is 0.27. Labels from 10 bp length classes, which put that root at 160 bp as the paper does, give 0.65 (0.50 to 0.79). A model fitted on every genus but one scores 0.49 (0.38 to 0.61) on the genus left out, and the proteins a second search recovers give 0.54 (0.39 to 0.68). None of these clears chance.

Where it can be checked, the pipeline agrees with the paper. The orthologues are the same sequences, the tree shares 120 of its 128 splits with theirs, and aBSREL finds every significant branch they report, Cbf1 of J. spencerorum among them. The acidic stretch the paper describes in the Cbf1 tail is there, but predicts nothing in other genera (AUROC 0.51, 0.32 to 0.69).

![AUROC of the frozen signature on its own genus, on the held out species and against other labels](figures/figure1_clade_transfer.png)

The residues that read centromere DNA base by base have not changed. His227, Glu231, Arg234 and Arg235, the Cbf1 residues that touch E-box bases in the structures, are the same in all 132 species with a Cbf1. CDEI has changed under them at its two central bases, more than at the outer four in all 23 genera tested. Its share of CACGTG runs from 0.00 to 0.75 by genus and follows the tree, with sister species 0.09 apart against 0.32 for random pairs. The CCG core of CDEIII, read by Cep3, varies less than its flanks in 23 of 24 genera. Huiozyma is the exception, with CCG in 2 of its 26 centromeres. All four tests hold after Holm correction (P 0.0004 to 0.0029). This is fast centromeric DNA on conserved machinery (Henikoff et al. 2001), down to single contacts.

![Unchanged Cbf1 readers above a drifting E-box centre and CDEIII flanks](figures/figure6_cdei_readers.png)

## Data

| dataset | what is used | source |
| --- | --- | --- |
| centromere atlas | 1,517 centromeres in 133 species, 24 genera | Helsen et al. 2026, Supplementary Data 2 |
| genomes | 163 assemblies, 2.37 Gb | NCBI, accessions in Supplementary Data 5 |
| published tree, protein sets and selection tests | species tree, five protein sets, 20 aBSREL runs | figshare, doi:10.6084/m9.figshare.c.7630151 |
| reference | S. cerevisiae S288C proteins and coding sequences | NCBI GCF_000146045.2 |
| structures | 6QLD, 8OW0, 8OVW, 8OW1, 6GYS, 6UPH, 7K78, 7K7G | RCSB PDB |

The 45 atlas rows without a CDEII length are left out, and so are 3 of the 166 listed assemblies that NCBI does not hold. The URL, size and sha256 of every file are in `data/manifest.tsv`.

## Directory structure

```text
kinetochore_centromere_structural_coevolution/
  scripts/     steps 01 to 10, the shared helpers and the prose check
  tests/       checks on the core functions
  results/     every number behind the tables and figures, and the prediction bundles
  figures/     the six figures, png and pdf at 300 dpi
  models/      the frozen signature and the frozen baseline
  logs/        time and peak memory per step, disk use and program versions
  data/        not tracked, see data/README.md
  run_all.sh   runs every step in order
```

## Requirements

- conda (miniforge or miniconda) on Linux or WSL2
- about 3.8 GB of free disk, 2.3 GB of it for the conda environment, measured in `logs/disk_usage.tsv`
- internet for the install and the download, each genome is deleted once searched

## Usage

```bash
git clone https://github.com/Qasim-Hussain-Code/kinetochore_centromere_structural_coevolution.git
cd kinetochore_centromere_structural_coevolution
conda env create -f environment.yml && conda activate kcsc
./run_all.sh --jobs 6 --threads 8
```

- the run took 1 h 55 min on our laptop (WSL2, 16 cores, about 6 GB of memory), 1 h 10 min of it the tree, and used at most 1.2 GB, each step is timed in `logs/resources.tsv`
- `--from 04` starts at the controls, `--only 03` runs one step and `--help` lists the options, the 13 tests in `tests/` run first
- a genome that fails to download is tried again, and a second run skips the genomes already searched

## Output

| folder | what is in it |
| --- | --- |
| `results/` | every metric with its interval in `benchmark_summary.tsv`, the labels, the tree, the comparison with the paper and the CDEI tests |
| `results/af3_inputs`, `results/boltz_inputs` | 93 input bundles for 31 species, which need a GPU and were not run |
| `figures/` | the six figures, the labels on the tree among them |
| `models/` | each frozen model with its coefficients, scaler, threshold and the checksum of its training matrix |

## Limitations

- the model was fitted on 7 species with 2 positives, and J. spencerorum sits 0.06 bp short of the threshold, so it is labelled ancestral against the paper's call
- the label sees only a shift inside a genus, so the transitions between genera are not tested, and three of the four Cse4 structures carry Widom 601 DNA where CDEII would be
- aBSREL P values move with the number of threads by up to six orders of magnitude, though no call does
- the CDEI study measures no binding, two of its four tests were chosen knowing the pattern they test, and 28 of the 116 resolved Cbf1 positions are invariant, the readers among them
- this says the signature as defined here does not transfer, not that the kinetochore interface plays no part in centromere evolution

## Citation

- Helsen J, Ramachandran K, Sherlock G, Dey G. Progressive coevolution of the yeast centromere and kinetochore. Nature 2026;651(8107):1012-1019. doi:10.1038/s41586-025-09779-1
- Yan K, Yang J, Zhang Z, et al. Structure of the inner kinetochore CCAN complex assembled onto a centromeric nucleosome. Nature 2019;574(7777):278-282. doi:10.1038/s41586-019-1609-1
- Dendooven T, Zhang Z, Yang J, et al. Cryo-EM structure of the complete inner kinetochore of the budding yeast point centromere. Science Advances 2023;9(30):eadg7480. doi:10.1126/sciadv.adg7480
- Yan K, Zhang Z, Yang J, McLaughlin SH, Barford D. Architecture of the CBF3-centromere complex of the budding yeast kinetochore. Nature Structural and Molecular Biology 2018;25(12):1103-1110. doi:10.1038/s41594-018-0154-1
- Migl D, Kschonsak M, Arthur CP, et al. Cryoelectron microscopy structure of a yeast centromeric nucleosome at 2.7 A resolution. Structure 2020;28(3):363-370.e3. doi:10.1016/j.str.2019.12.002
- Guan R, Lian T, Zhou BR, et al. Structural and dynamic mechanisms of CBF3-guided centromeric nucleosome formation. Nature Communications 2021;12:1763. doi:10.1038/s41467-021-21985-9
- Katoh K, Standley DM. MAFFT multiple sequence alignment software version 7. Molecular Biology and Evolution 2013;30:772-780. doi:10.1093/molbev/mst010
- Capella-Gutierrez S, Silla-Martinez JM, Gabaldon T. trimAl. Bioinformatics 2009;25:1972-1973. doi:10.1093/bioinformatics/btp348
- Minh BQ, Schmidt HA, Chernomor O, et al. IQ-TREE 2. Molecular Biology and Evolution 2020;37:1530-1534. doi:10.1093/molbev/msaa015
- Kosakovsky Pond SL, Poon AFY, Velazquez R, et al. HyPhy 2.5. Molecular Biology and Evolution 2020;37:295-299. doi:10.1093/molbev/msz197
- Smith MD, Wertheim JO, Weaver S, et al. Less is more: an adaptive branch-site random effects model for efficient detection of episodic diversifying selection. Molecular Biology and Evolution 2015;32(5):1342-1353. doi:10.1093/molbev/msv022
- Henikoff S, Ahmad K, Malik HS. The centromere paradox: stable inheritance with rapidly evolving DNA. Science 2001;293(5532):1098-1102. doi:10.1126/science.1062939
- Grantham R. Amino acid difference formula to help explain protein evolution. Science 1974;185:862-864. doi:10.1126/science.185.4154.862
- Tien MZ, Meyer AG, Sydykova DK, et al. Maximum allowed solvent accessibilities of residues in proteins. PLoS One 2013;8:e80635. doi:10.1371/journal.pone.0080635

## Licence

The code is under the MIT licence, see `LICENSE`. The atlas tables, tree, protein sets and aBSREL files are the published material of Helsen et al. (2026) under its licence, and the assemblies and structures are public from NCBI and the RCSB PDB. Tool versions are pinned in `environment.yml` and listed for each run in `logs/tool_versions.tsv`.
