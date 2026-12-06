# Pre-registered analysis plan

Locked on 2026-12-06, before any feature selection, model fitting, or evaluation.
Nothing in this file may be changed once the first model is fitted. Any later change is
recorded in the amendment log at the end, with its date and its reason.

## 1. Question

Inner kinetochore proteins contact centromeric DNA directly. Helsen et al. (2026) report
that point centromeres in Saccharomycetaceae transition progressively in CDEII length, that
some species carry two CDEII length classes at once, and that Cbf1 in the Jamesozyma genus
carries a signature of episodic diversifying selection coincident with a completed
centromere transition.

This benchmark asks a narrower and harder question than the paper does. If residue level and
structural interface signatures of inner kinetochore evolution are fitted on a single
discovery clade and then frozen, do they predict independent centromere transitions in clades
the model has never seen?

The question is a transfer question, not a descriptive one. The paper establishes that
coevolution happened. We ask whether it leaves a signature portable enough to be predictive
out of distribution, and we hold that claim to four controls that are each able to refute it.

## 2. Primary and secondary endpoints

Primary endpoint. Species level CDEII transition state, three classes collapsed to a binary
label for classification:

- `ancestral`: one CDEII length class, median within 8 bp of the reconstructed ancestral
  state of its subclade.
- `bimodal`: two or more CDEII length classes coexisting in one genome, minor class at least
  15 per cent of annotated centromeres in that genome.
- `transitioned`: one CDEII length class, median at least 8 bp from the reconstructed
  ancestral state of its subclade.

Binary label for the primary endpoint: `transition_state = 1` for `bimodal` or
`transitioned`, `0` for `ancestral`.

Secondary endpoint. Within genome CDEII length tolerance, defined as the presence of at least
two length classes separated by at least 8 bp regardless of minor class frequency. This
endpoint is pre-registered because it uses all 1,562 annotated centromeres rather than only
the species level summary, and is therefore better powered. It is reported alongside the
primary endpoint and never substituted for it.

The 8 bp threshold is fixed from the paper's own observation that transitions proceed in
jumps of about 10 bp, which the authors attribute to the roughly 10.2 bp helical periodicity
of nucleosomal DNA. It is not tuned.

## 3. Declared statistical power, fixed before fitting

The label counts are known from the published centromere atlas and are stated here so that
the result cannot be reinterpreted after the fact.

Across 133 species with annotated CDEII lengths, a genus median ancestral proxy gives
121 `ancestral`, 8 `bimodal`, and 4 `transitioned` species, that is 12 positives in total.
The discovery clade contains 2 positives. Final counts under the phylogeny-aware ancestral
reconstruction of section 6 will differ and are reported in `results/labels.tsv`.

Consequences, accepted in advance:

- Twelve positives cannot support a model with many free parameters. The frozen model is
  therefore capped at five features and one decision threshold, fixed in section 8.
- A null result is the expected outcome under the conservative prior. This benchmark is
  designed to be able to report that the frozen signature does not beat its controls, and
  that outcome is reported as the headline result if it occurs.
- No metric is reported without an uncertainty interval. With 12 positives, confidence
  intervals on AUROC will be wide, and interpretation is restricted to whether they exclude
  the null distribution.

## 4. Data sources, all public

1. Centromere atlas and species list. Supplementary Data 2, 5, and 6 of Helsen et al.,
   Nature 651:1012-1019 (2026), DOI 10.1038/s41586-025-09779-1. Retrieved from the
   publisher's static content endpoint. SHA256 of each file is recorded in
   `data/manifest.tsv`.
2. Genome assemblies and assembly quality metrics. NCBI Datasets v2 API, by GenBank assembly
   accession as listed in Supplementary Data 5 and 6.
3. Reference proteome. Saccharomyces cerevisiae S288C, assembly GCF_000146045.2 (R64),
   used as the query set and as the reciprocal best hit target.
4. Experimental structures. RCSB PDB, coordinates only, no predicted models used for the
   frozen interface definition.

Fabrication of any sequence, metric, p value, or citation is prohibited. Where a value cannot
be computed from these sources it is reported as absent, not estimated.

## 5. Structural templates, corrected against the record

The four PDB entries named in the original project brief were checked against RCSB before
this plan was locked. Two of them do not support the intended analysis, and the record is
documented here rather than silently substituted.

- 6K89 is the closed state of the Arabidopsis thaliana RGLG1 VWA domain, an X-ray structure
  with no kinetochore component. Not usable. Excluded.
- 6C0W is human CENP-N bound to a CENP-A nucleosome. It is a genuine kinetochore to DNA
  complex but contains no budding yeast protein, so it cannot define S. cerevisiae residue
  numbering. Excluded from the frozen interface definition.
- 6GYP is the budding yeast CBF3 core with the Ndc10 DNA binding domain, at 3.6 A. It
  contains five polymer entities, all protein, and no DNA. It cannot yield DNA contact
  distances. Excluded.
- 6F07 is the CBF3 core complex at 3.6 A, two polymer entities, both protein, no DNA.
  Excluded.

Replacement templates, each confirmed to contain both the target protein and DNA:

| Protein | Template | Resolution (A) | DNA present |
| --- | --- | --- | --- |
| Cse4 | 6QLD, 8OW0, 6UPH, 7K78 | 4.15, 3.4, 2.7, 3.1 | 125 to 147 mer |
| Mif2 | 6QLD | 4.15 | 125 mer |
| Cbf1 | 8OW0, 8OVW, 8OW1 | 3.4, 3.4, 3.7 | 153 mer |
| Ndc10 | 6GYS, 8OW1 | 4.4, 3.7 | 52 mer, 153 mer |
| Cep3 | 6GYS, 8OW1 | 4.4, 3.7 | 52 mer, 153 mer |
| Histone H3, negative control | 7K7G | 4.2 | 147 mer |

6QLD is the inner kinetochore CCAN complex with a Cse4 nucleosome and 125 bp of DNA. 8OW0 and
8OVW are the Cbf1 bound CCAN complexes on centromeric CEN3 DNA, the structural basis for the
Cbf1 orientation argument in the source paper. 6GYS is the CBF3 complex on CEN3 DNA and is
the only template that places both Ndc10 and Cep3 against DNA. 7K7G is a canonical
S. cerevisiae H3 nucleosome and is processed through exactly the same code path as the
kinetochore proteins, so the negative control is structural and not merely sequence based.

Chain to gene assignment is resolved through the UniProt accession reported by RCSB for each
polymer entity, never by matching the free text description. Assignments are cross-checked
against expected sequence lengths, which are Ndc10 956, Cep3 608, Ctf13 478, Skp1 194,
Cbf1 351, Mif2 549, Cse4 229.

## 6. Clade partition, fixed before any feature is computed

Species are partitioned by clade before feature selection and before modelling. The partition
is fixed here and is not revisited.

- Discovery clade, used for all fitting: genus Jamesozyma, 7 species. This is the clade in
  which the source paper reports selection on Cbf1 alongside a completed transition, so it is
  the only defensible choice of discovery set and is chosen for that reason rather than for
  its performance.
- Held out budding yeast transition clades, in-domain transfer: Lachancea, Tetrapisispora,
  Vanderwaltozyma, Yueomyces, Torulaspora, Zygosaccharomyces, Zygotorulaspora, Nakaseomyces,
  Kazachstania, Maudiozyma, Monosporozyma, Arxiozyma, Grigorovia, Huiozyma, Sungouiozyma,
  Kluyveromyces, Saccharomyces, and the remaining Saccharomycetaceae genera.
- Cross clade controls: the four outgroup species of the source paper, Wickerhamomyces
  anomalus, Candida albicans, Pichia kudriavzevii, and Yarrowia lipolytica, plus
  Saccharomycodaceae species for which orthologues of the five target proteins can be
  recovered. Species in which an orthologue cannot be recovered are reported as unrecoverable
  and are not imputed.

Ancestral state reconstruction for the label in section 2 is performed on the species tree
built in step 02, by maximum likelihood on log CDEII length under a Brownian motion model,
with the ancestral value for a species taken at its parent node. The genus median proxy used
for the power statement in section 3 is explicitly not the final definition, because the
Lachancea genus contains two length regimes and a genus median misassigns its members.

## 7. Interface definition, frozen

An interface residue is a residue of a target protein with at least one heavy atom within
5.0 A of at least one heavy atom of DNA, in at least one template of section 5. Hydrogens are
ignored. Waters, ions, and ligands are ignored. Alternate locations use the highest occupancy
conformer.

Per protein the interface set is the union across that protein's templates, mapped to
S. cerevisiae reference numbering through a SEQRES to reference alignment, with unmapped
positions discarded and counted.

The 5.0 A cutoff is taken from the project brief and is not varied. A sensitivity check at
4.0 A and 6.0 A is reported for description only and never used to select the primary result.

## 8. Frozen model

Features, at most five, computed per species over the frozen interface set of each protein
and concatenated:

1. `radical_frac`: fraction of interface positions carrying a radical substitution relative
   to the subclade ancestral consensus, radical defined as Grantham distance of at least 100.
2. `net_charge_shift`: summed change in formal side chain charge over interface positions,
   relative to the subclade ancestral consensus. Motivated by the acidic patch reported for
   J. spencerorum Cbf1.
3. `interface_conservation`: mean normalised Shannon entropy at interface positions within
   the species' subclade alignment.
4. `interface_dnds_ratio`: ratio of dN/dS at interface positions to dN/dS at non-interface
   positions of the same protein.
5. `indel_burden`: count of alignment gap openings within five residues of an interface
   position, per interface position.

Classifier: L2 regularised logistic regression, `C = 1.0`, `class_weight = "balanced"`,
`max_iter = 5000`, `random_state = 20261206`. Features are z-scored using means and standard
deviations computed on the discovery clade only.

Freezing protocol. After fitting on the discovery clade, the following are serialised to
`models/frozen_signature.json`: the interface residue sets, the scaler means and standard
deviations, the model coefficients and intercept, the decision threshold, the exact feature
definitions, the discovery clade membership, and a SHA256 of the training feature matrix.
The file is written once. Every later evaluation loads it and never refits. Any script that
would modify it after creation exits with an error.

Decision threshold: Youden J on the discovery clade only.

## 9. Metrics

AUROC, PR-AUC, and MCC, each with a 95 per cent confidence interval from 2,000 bootstrap
resamples of the evaluation set, stratified by label. Reported separately for the discovery
clade (in-sample, for reference only), in-domain transfer, and cross clade transfer.

The headline comparison is the difference between the frozen structural model and the simple
baseline of section 10, control 4, reported as delta AUROC and delta MCC with 95 per cent
bootstrap confidence intervals on the paired difference.

## 10. Controls, all four mandatory

Control 1, frozen training and out of distribution transfer. As specified in sections 6 and 8.
Fitting touches the discovery clade only. The pass criterion is that the frozen model's
transfer AUROC confidence interval excludes 0.5.

Control 2, label permutation. 1,000 naive tip label shuffles and 1,000 phylogeny-aware sister
clade swaps, the latter permuting labels only between sister clades of the species tree so
that phylogenetic autocorrelation is preserved. Empirical null distributions are generated for
interface enrichment, AUROC, PR-AUC, and MCC. Reported as an empirical p value with the
permutation count. The pass criterion is an empirical p below 0.05 against the phylogeny-aware
null, which is the stricter of the two.

Control 3, random module and negative protein. 1,000 size matched random surface patches per
protein, drawn from solvent accessible residues of the same template, excluding DNA
contacting residues, each patch matched to the real interface in residue count and in mean
relative solvent accessibility. Separately, histone H3 (Hht1, Hht2) and conserved non
centromeric chromatin proteins are processed through the identical pipeline using template
7K7G. The pass criterion is that the real interface exceeds the 95th percentile of the random
patch distribution and that H3 does not.

Control 4, simple baseline model. Features are phylogenetic distance to S. cerevisiae from the
species tree, gene-wide dN/dS, protein length, and genomic GC content. Same classifier family,
same regularisation, same clade partition, same freezing discipline. The pass criterion is
that the paired delta AUROC and delta MCC confidence intervals exclude zero in favour of the
structural model. If they do not, the reported conclusion is that 3D interface features add no
measurable value beyond neutral divergence.

Control 5, leakage audit. Two modes are quantified.

- Phylogenetic leakage: AUROC under a naive random species split compared against AUROC under
  the strict clade grouped split, reported as an inflation estimate.
- Technical leakage: assembly contig N50, number of contigs, assembly level, genome size, and
  GC per cent are each tested for association with the transition label, and a logistic model
  using only assembly metrics is fitted and scored. Any feature whose absolute Spearman
  correlation with an assembly metric exceeds its absolute correlation with the label is
  fail-flagged in `results/benchmark_summary.tsv` and excluded from the headline claim.

## 11. Compute budget

All local steps run on Linux within 16 GB RAM and under 10 GB of disk for data and
intermediates combined. Genome assemblies are downloaded one at a time, searched, and deleted
before the next download, so peak data footprint stays near the size of a single assembly.
Tool environments are not counted in the 10 GB data ceiling and their size is reported
separately. Peak resident memory and wall clock time are logged per step to `logs/`.

GPU dependent steps, meaning AlphaFold 3 and Boltz-1 inference, are not run locally. Step 05
exports versioned input bundles and step 06 parses returned predictions. The absence of local
inference is stated in the README and no predicted interface metric is reported as if it had
been computed here.

## 12. Falsification and stopping rules

The central claim, that frozen inner kinetochore interface signatures transfer to unseen
clades, is treated as refuted if any of the following holds.

1. Transfer AUROC confidence interval includes 0.5.
2. Empirical p against the phylogeny-aware permutation null is 0.05 or above.
3. The real interface does not exceed the 95th percentile of the random patch null, or H3
   does.
4. Paired delta AUROC against the simple baseline has a confidence interval including zero.

A refuted claim is reported as the result. No post hoc feature, threshold, cutoff, or clade
reassignment is permitted in response to a refuting outcome. The only permitted response is a
dated amendment below, stating what was learned and leaving the original result in place.

## 13. Amendment log

Each entry is dated, states what changed and why, and leaves sections 1 to 12 as they were
written. None of these amendments was made in response to a model result. All of them were
forced by what the public data turned out to contain, and all were made before the control
suite was run.

### 2026-12-06, amendment 1: Mif2 carries no usable structural interface

Section 5 lists Mif2 with template 6QLD. In 6QLD, Mif2 is modelled as a single 22 residue
peptide, chain C, which is the CENP-C signature motif bound to the Cse4 nucleosome. Of its
549 residues, 22 are resolved, and none of them has a heavy atom within 5.0 A of DNA.

Mif2 therefore contributes zero positions to the frozen interface. It is kept in the
orthologue recovery and in the alignments, and it is reported with an interface size of zero
rather than dropped silently. No substitute template exists: 7ON1 contains a 549 residue
CENP-C from another budding yeast, which cannot define S. cerevisiae residue numbering, so it
was not used.

The consequence is that the frozen signature rests on four proteins, Cse4, Cbf1, Ndc10 and
Cep3, not five.

### 2026-12-06, amendment 2: 8OW1 contains no Ndc10

Section 5 lists 8OW1 as a template for both Ndc10 and Cep3. 8OW1 contains Cep3 but no chain
matching Ndc10 at the identity required for assignment. Ndc10 is defined from 6GYS alone,
which is the CBF3 complex on CEN3 DNA. Cep3 keeps both templates.

### 2026-12-06, amendment 3: chain assignment made strict

Chain to gene assignment is by sequence identity to the reference protein, as section 5
states. A first pass accepted any chain above 35 per cent identity and assigned up to 35
chains of one structure to a single protein, which is wrong. Assignment now requires at least
90 per cent identity over the aligned region and at least 70 per cent coverage of the chain,
with a minimum chain length of 15 residues so that the short Mif2 peptide is still seen.
Every accepted chain in the final run matches its protein at 100 per cent identity.

### 2026-12-06, amendment 4: how the ancestral residue of a feature is defined

Section 8 refers to the subclade ancestral consensus without defining it. It is defined here,
before any model was fitted, as the commonest residue at that alignment column among the
other species of the same genus, using the family wide consensus where a genus holds fewer
than three species. Labels are deliberately not used in this step, so that no label
information from a test species can reach a feature. The ancestral state used for the label
in section 6 is separate and still comes from the species tree.

### 2026-12-06, amendment 5: identical histone paralogues

HHT1 and HHT2 encode the same protein, and so do HHF1 and HHF2. A strict reciprocal best hit
test rejected every H3 and H4 orthologue, because the hit returns whichever identical copy
blast reports first. A reciprocal hit is now accepted when it lands on any reference protein
whose sequence is identical to the query. Without this the negative control protein of
control 3 would not exist. H3 is recovered in 160 species and H4 in 159.

### 2026-12-06, amendment 6: the ancestral state is taken from the genus, not the whole tree

Section 6 says the ancestral value for a species is taken at its parent node under a
Brownian motion model on log CDEII length. Three things were wrong with that as written, and
all three were settled before any model was fitted.

First, the state at a parent node is estimated partly from the species hanging off it,
including the species being tested, so a species was being compared against a number it had
helped produce. Every estimate now leaves the focal species out.

Second, a parent node is often too local. J. spencerorum, the species the source paper
reports as having completed a transition, sits next to J. jinghongensis, which is itself
halfway through the same transition. An estimate taken from the sister branch alone would
have labelled J. spencerorum as ancestral and hidden the transition the benchmark exists to
study.

Third, an estimate taken from the whole tree is too broad. CDEII length runs from about 30 bp
in Yueomyces to about 193 bp in Henningerozyma blattae, so a species' expected value gets
dragged by relatives tens of millions of years away.

The estimate used for the label is therefore taken from the other species of the same genus,
each weighted by one over its distance along the tree, on log length. A genus holding a single
species falls back to the whole tree estimate, and a species absent from the tree falls back
to its genus median. The whole tree estimate is still computed and written to
`results/labels.tsv` as `ancestral_median_whole_tree`, so the two can be compared.

This choice is about which relatives define an ancestral state, and it was made on that
reasoning rather than on what it did to any metric. The label counts it produces are reported
in the README whatever they are.

### 2026-12-06, amendment 7: the conservation feature as written was a constant

Feature 3 of section 8 is the mean normalised Shannon entropy at interface positions. Entropy
at a column is a property of the column, not of any one species, so as written the feature
took the same value for every species and carried no information at all. In the discovery
clade all seven species scored 0.731.

It is replaced by `conserved_site_shift`, which keeps the same ingredients and makes them
specific to the species: for each interface position where the species carries a residue other
than the ancestral one, the position's conservation, one minus its entropy, is added up, and
the total is divided by the number of interface positions scored. A change at a position the
rest of the clade holds still therefore counts for more than a change at a position that
varies anyway. The feature count stays at five.

This was found and fixed before the model was fitted.

### 2026-12-06, amendment 8: the cross clade arm cannot be evaluated

Section 6 sets out three test sets: held out budding yeast clades, bimodal species, and cross
clade fungal controls. The third cannot be scored, and the reason is in the published data
rather than in this pipeline.

CDEII length is annotated only for the 133 Saccharomycetaceae of Supplementary Data 2. The
four outgroup species, the Hanseniaspora genomes and the Mucoromycota genomes carry no CDEII
label, because a CDEII in the point centromere sense is not defined for them. Their
kinetochore orthologues were recovered and are in the alignments, so the proteins are
available, but there is no centromere label to score a prediction against.

Transfer is therefore measured on one arm only, 123 held out budding yeast species carrying
24 positives, of which 8 are the bimodal species that the source paper treats as caught mid
transition. The cross clade row is reported as not evaluable, with a count of zero, and the
pass criterion of control 1 applies to the held out budding yeast arm alone.

### 2026-12-06, amendment 9: the ancestral state is defined at the genus root

Section 2 compares a species with the reconstructed ancestral state of its subclade without
saying which node that is. Four ways of fixing it were written and tested against two cases
where the source paper is unambiguous, and the counts of all three that survived are in
`results/label_sensitivity.tsv`.

The definition used is the Brownian state at the node where each genus last shared an
ancestor, reconstructed on log CDEII length from that genus's species alone, with one number
per genus. It reproduces the published calls for the discovery clade, marking
J. spencerorum as transitioned and J. jinghongensis as bimodal while leaving the other five
Jamesozyma species ancestral, and it leaves Eremothecium alone, where all four species sit
within 2 bp of each other.

A per species leave one out estimate was rejected because the state at a species' parent node
is partly built from that species, and because J. spencerorum's nearest relative is
J. jinghongensis, which is itself mid transition, so a local comparison hides the very
transition the benchmark studies. A plain genus median was rejected because in Lachancea,
which holds one group near 94 bp and another near 163 bp, the median lands between the two.

The definition has a consequence worth stating. In a genus where a whole subclade shares a
derived length, every species of that subclade counts as positive, because every one of them
descends from the same transition. Eight Lachancea species near 94 bp are labelled this way.
That makes the positives phylogenetically clustered, which is exactly what the clade grouped
split of control 1, the permutation null of control 2 and the leakage audit of control 5 are
there to account for.

The count is 26 positives of 133 species under this definition, against 24 under a whole tree
leave one out estimate and 12 under a plain genus median. The discovery clade carries 2
positives under all three, so the fitted model does not depend on the choice.

### 2026-12-06, amendment 10: three analyses run after the main result was written down

The control suite was run, written to `results/benchmark_summary.tsv` and committed before any
of the following was started. None of them replaces that result, and each is labelled in
`results/secondary_analyses.tsv` for what it is.

Analysis A is confirmatory. It tests the second endpoint of section 2, whether a genome holds
more than one CDEII length class, which was written into this plan before anything was
fitted. The discovery clade carries one positive out of seven on that endpoint, which is
thinner than the primary endpoint rather than better powered, and the result is an AUROC of
0.51 with an interval from 0.39 to 0.63.

Analysis B is a sensitivity check and answers the failure found by control 5. Each of the five
features has a linear fit on log contig N50, log contig count, log genome size and GC content
subtracted from it, and the whole frozen pipeline is run again on the residuals. Features
tracking an assembly metric more closely than the label fall from four of five to two of five,
and transfer stays where it was, at an AUROC of 0.64 with an interval from 0.49 to 0.78. The
failure of the main analysis is therefore an absence of signal and not an artefact of uneven
assembly quality.

Analysis C is exploratory and is labelled so because the discovery clade is chosen after the
first result was known. The clade is not hand picked: the rule, fixed before the analysis ran,
takes whole genera in order of decreasing species count until the discovery set holds at least
five positives and five negatives, which gives Lachancea and Zygosaccharomyces, 25 species with
13 positives. It is the only run whose interval clears chance, at 0.66 with an interval from
0.54 to 0.78, and it beats the plain baseline by 0.27. It fails the phylogeny aware permutation
null at p = 0.14, so it is not reported as a positive finding.

A diagnostic was added at the same time. Lachancea supplies 13 of the 24 positives among the
held out species and every species of that genus is positive, because the reconstructed
ancestral length of that genus falls between its two length regimes. Removing Lachancea from
the held out set drops the transfer AUROC from 0.63 to 0.48. Most of what the primary analysis
appeared to detect was the identity of one genus.

### 2026-12-06, amendment 11: the selection tests, run after the main result

The selection stage of step 02 was written before the main run but never ran in it. It was run
after amendment 10, as a check that the orthologues found here give the answer Helsen et al.
(2026) report for Cbf1 in Jamesozyma, not as a test of the transfer question. Nothing from it
goes into the frozen model, the labels or any control.

The settings follow the paper and were fixed before any result was read. Each of the five
proteins is aligned for the Jamesozyma species alone with MAFFT, converted to a codon alignment
and trimmed with trimAl gappyout. The paper used Gblocks for the trimming. Subsetting the
trimmed alignment of all 163 species instead would have kept 123 codons of CBF1, residues 201
to 323 of the S. cerevisiae protein, and none of the N terminal tail where the paper places its
signal. The genus alone keeps 338. The tree is the species tree pruned to the same species and
unrooted. aBSREL (HyPhy 2.5.104) tests every branch, with the
Holm corrected p value it reports. contrast-FEL, which the paper also ran, is not repeated.

Result. aBSREL finds episodic diversifying selection on the Cbf1 branch of J. spencerorum
(corrected p = 0.0025), the branch the paper names, and on two inner Cbf1 branches, the one
above J. gamospora and J. hellenica (p = 1.0e-11) and the one above J. jinghongensis and
J. spencerorum (p = 0.021). Ndc10 shows it on the J. gamospora and J. hellenica tips (p = 0.0006
for each). Cse4, Mif2 and Cep3 show none. The paper reports eight significant branches across
the inner kinetochore proteins of the genus, but which branches they are is shown only in its
Figure 4d, so beyond the Cbf1 branch of J. spencerorum the overlap is not checked here. HyPhy
deleted one inner branch of the CBF1 tree that it estimated at zero length, so 10 of 11 branches
were tested for that gene. aBSREL does not give exactly the same p values from run to run. Three
runs on CBF1 gave the same three branches, with the branch above J. jinghongensis and
J. spencerorum at p = 0.021 twice and 0.015 once.

### 2026-12-07, amendment 12: a clean reproduction and a fixed seed for the species tree

The repository was cloned afresh and run from start to finish in an environment built from the
pinned `environment.yml`, to check that the committed results come back. Three things were
found, and the results now in `results/` come from the run described at the end.

First, two sets of committed files had not been regenerated after the code changed. H2A and H2B
were added to the search when the prediction bundles were written, after the search had run, so
the committed ortholog and alignment tables lacked them. Step 05 had also run before step 03
wrote the labels, so it built bundles for the seven Jamesozyma species only, where the code
builds them for the discovery genus and every species whose label is not ancestral. A fresh run
finds H2A in 114 genomes and H2B in 117, and builds 90 bundles for 30 species, 54 of which still
borrow at least one S. cerevisiae histone. None of this reaches the labels, the features or any
control.

Second, the species tree was built without a fixed seed, so IQ-TREE took one from the clock and
every run gave a different tree. The first analysis used IQ-TREE 2.0.7, which bioconda does not
carry, and the pinned environment has 2.4.0. The tree step now passes the seed used everywhere
else in the project, 20261206, to IQ-TREE. The seed was set for reproducibility before the
seeded run was made. Two runs with that seed, IQ-TREE 2.4.0 and 8 threads gave the same topology
and the same support values, and no branch length differed by more than 1e-7.

Third, the seeded tree moves one label. Oligophagozyma castellii is the only species of its
genus, so under amendment 6 its ancestral state falls back on the whole tree estimate, and its
place in the tree is poorly supported, at 66 to 76 per cent ultrafast bootstrap across the three
trees. In the first tree and in an unseeded clean run it sits next to Cylindricascospora, its
reconstructed ancestral CDEII length is 100.8 and 97.7 bp against its own 86 bp, and it is
labelled transitioned. In the seeded tree it sits next to Nakaseomyces, the reconstructed value
is 81.5 bp, less than the 8 bp a shift needs, and it is labelled ancestral. The held out arm
therefore carries 23 positives instead of 24, and the genus root definition gives 25 positives
of 133 instead of 26.

The three runs are compared in `results/tree_reconstruction_runs.tsv`.

| | first analysis | clean run, no seed | clean run, seed 20261206 |
| --- | --- | --- | --- |
| IQ-TREE | 2.0.7 | 2.4.0 | 2.4.0 |
| splits differing from the seeded tree | 8 | 30 | 0 |
| positives among the held out species | 24 | 24 | 23 |
| transfer AUROC | 0.631 (0.484 to 0.772) | 0.631 (0.484 to 0.772) | 0.651 (0.510 to 0.791) |
| within genus permutation p | 0.4545 | 0.4545 | 0.4545 |
| delta AUROC against the baseline | -0.043 (-0.165 to 0.091) | +0.002 (-0.133 to 0.152) | -0.007 (-0.130 to 0.123) |
| checks passed | 1 of 6 | 1 of 6 | 2 of 6 |
| Cbf1, J. spencerorum, corrected p | 0.0025 | 0.0057 | 0.0025 |

In the seeded run the transfer interval clears chance and control 1 passes. That pass is
reported as it is, and it is narrow: the lower bound is 0.510, the check fails in both other
reconstructions, and the difference comes from one species whose position in the tree is
weakly supported. The phylogeny aware permutation null of control 2 gives p = 0.4545 in all
three runs, so the signal is no more than genus membership in any of them, and the conclusion
of the benchmark does not change.

The other numbers in amendments 8 to 11 are as they stood when each was written. The current
ones are in `results/`. For the secondary analyses of amendment 10 they are an AUROC of 0.51
(0.39 to 0.63) for A, unchanged, 0.66 (0.52 to 0.79) for B and 0.65 (0.51 to 0.78) for C, whose
gain over the plain baseline is 0.26 with a lower bound of 0.01. Lachancea now supplies 13 of
the 23 held out positives, and removing it takes the AUROC from 0.65 to 0.51. The selection
tests of amendment 11 give the same five significant branches in the seeded run as in the first
analysis. In the unseeded clean run Cbf1 of J. spencerorum came out at p = 0.0057, and two
further branches fell just under 0.05, the Mif2 tip of J. hellenica at 0.042 and the Ndc10
branch above J. gamospora, J. hellenica and J. lodderae at 0.049. In the seeded run that Mif2
tip is at 0.050.

A further clean run of the final code reproduced the committed results. The tree had the
same topology and support values, the reconstructed ancestral lengths moved by less than
1e-6 bp, no label changed, and the benchmark, control, secondary and label tables, the
figures and the bundles were identical. aBSREL tested the same 51 branches with the same
significance calls, the Cbf1 branch of J. spencerorum again at p = 0.0025, and the Mif2 tip
of J. hellenica moved from 0.0501 to 0.0508.
