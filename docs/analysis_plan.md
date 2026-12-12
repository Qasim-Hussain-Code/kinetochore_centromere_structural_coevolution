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

### 2026-12-10, amendment 13: a second review, the fixes it led to, and the paper's own data

After amendment 12 the repository was reviewed again from the start, in three parts: the
sequences, the tree, the structures and the prediction bundles; the labels, the model and the
statistics; and every statement made here about Helsen et al. (2026), checked against the full
text of the paper and against the species tree and the aBSREL results its authors put on
figshare (doi:10.6084/m9.figshare.c.7630151). The review found bugs that change results, places
where the code had drifted from sections 8 and 10, and statements about the paper that were
wrong.

All of what follows was done with the results of amendment 12 known. Each fix makes the code do
what its own comments or this plan say, and nothing was changed for what it did to a metric.
The first fix alone, run on the data of amendment 12, turned the pass of control 1 into a fail.
The frozen model was not refitted. The results of amendment 12 stay in the git history and in
the table at the end of this entry. The new run finished on 2026-12-11.

#### Bugs, and what each one did

First, labelled species whose names hold an underscore were dropped. Step 03 turned the tree
name `Arxiozyma_sp._VP_05` into "Arxiozyma sp. VP 05", which matches no label, and the merge
with the labels lost the species without a word. It is an ancestral species with a frozen score
of 0.29. Put back into the data of amendment 12, it takes the transfer AUROC to 0.650 with an
interval from 0.498 to 0.789, which includes chance. Names are now matched through the label
table, and step 03 lists every labelled species it cannot score. A second species was lost
another way. Vanderwaltozyma sp. UFMG-CM-Y7006 is called V. yanomamii in Supplementary Data 5,
under the same accession, GCA_041380205.1, so it never reached the tree. Genomes are now
matched by accession. Maudiozyma bulderi, GCA_933962305.1, has no NCBI record at all and is
listed as unrecoverable, as section 6 asks.

Second, the search looked at one tblastn locus per query. For Cse4 the best scoring locus is
often an H3 gene, the reciprocal check rightly threw it out, and the real Cse4 further down was
never examined. This lost Cse4 in Pichia kudriavzevii, Wickerhamomyces anomalus and
Kazachstania viticola, which is labelled. In 18 Mucorales genomes the same thing happened, and
there the absence is real, since they carry no CENP-A. Up to four separate loci per query are
now kept, and of those that pass the reciprocal check the one with the highest bitscore is used.

Third, genes that S. cerevisiae kept in two copies after its genome doubled were thrown out in
species that never doubled. Such a species has one gene about as close to either copy, and the
reciprocal check failed it whenever blastp ranked the other copy first. TDH3 was rejected in
108 genomes, H2A in 48, H2B in 45, ENO2 in 16 and SSA1 in 9. Both copies now count as one gene
for HTA1, HTB1, ENO2, TDH3, SSA1, TUB1, CDC19 and PMA1. Amendment 12 said that 54 of 90 bundles
borrow S. cerevisiae H2A or H2B because none was found in the genome. That was wrong: the genes
were found and then rejected. In the run below, 6 of the 93 bundles borrow an S. cerevisiae
chain, H2A in three and Cbf1 in three.

Fourth, the open reading frame taken around a tblastn hit was the longest one on the right
strand that covered the hit, in any frame. It now has to share the frame of the hit. Because of
the reciprocal check this could only ever cause a missed orthologue, never a wrong one.

Fifth, the species tree was one GTR+G4 model over all three codon positions. Third position GC
runs from 0.19 to 0.69 across these genomes, and it pulled J. rosinii out of Jamesozyma and next
to Maudiozyma humilis at 100 per cent support, although 22 of the 24 marker proteins then in use
place it closer to a Jamesozyma species. The discovery genus was therefore not one clade. The tree is now
built from the translated markers with LG+G4, the model Helsen et al. used for their tree of
1,270 markers. Because of the third fix, 28 of the 30 markers now pass the 90 per cent rule,
against 24 before. Against the tree of amendment 12, 35 of its 159 splits are new.

Sixth, IQ-TREE hangs its tree from the first species in the file, which sat inside Arxiozyma,
and the genus root states of amendment 9 were worked out on that arbitrary root. For a genus
that is not one clade, the node taken as its root held 137 other species, the outgroups among
them. The tree is now rooted on the Mucorales. On the tree of amendment 12, rooting it this way
moved the genus root states by at most 0.76 bp and changed no label.

Seventh, the Youden threshold of section 8 was chosen from scores rounded to four places. The
lowest positive score, 0.707593, rounded up past itself, so the cut that separates the discovery
clade perfectly, J = 1.0, was never tried, and 0.4242, J = 0.8, was chosen. The frozen file
keeps 0.4242, because section 8 forbids rewriting it, and every MCC in the main tables uses it.
The threshold the unrounded scores give, 0.7076, and the held out MCC at it, 0.271, are
reported next to them.

Eighth, AlphaFold 3 would have refused every bundle, because each carried a top level key,
`userMetadata`, that AlphaFold 3 does not accept. The notes it held are in
`results/prediction_bundles.tsv` already, so the key is gone. The Boltz files carry no MSA and
need `--use_msa_server`, which step 05 now says. Step 06 read the mean PAE over the whole Boltz
matrix as if it were an interface PAE, and now averages over the protein and DNA pairs only.
The bundles now hold the Cbf1 dimer next to the Cse4 nucleosome.

Ninth, two comments were wrong. Step 03 said the Mucorales genomes carry the kinetochore
orthologues. They have no accepted Cse4, Mif2, Ndc10 or Cep3, only short Cbf1 hits that are
most likely other bHLH proteins. Step 01 said 8OW1 holds Ndc10, which amendment 2 already
corrected.

Tenth, the search stage logged a genome it could not download or unpack and carried on without
it. A first attempt at the run below lost Saccharomyces uvarum and two of the Mucorales this
way, most likely because the disk filled while their downloads were unpacked. A failed genome
is now tried once more, on its own, and the stage stops if it fails again.

#### Code brought back to the plan

Control 2. Section 10 asks for labels swapped between sister clades of the species tree, with
nulls for AUROC, PR-AUC and MCC. The code shuffled labels inside each genus and measured AUROC
alone. Only 3 of the 23 held out genera hold both a positive and a negative species, so that
shuffle hardly moves a label and its null mean sits near the real AUROC whatever the scores
are. The sister clade null is now built as section 10 describes: every inner node of the
rooted tree puts its two sides in a random order, and the labels go back onto the tips in their
old order, so a run of positive sister species stays a run and only lands on another clade. It
is the pass criterion, read on AUROC as the code always did. The shuffle inside genera and the
naive shuffle are still reported.

Control 3. Section 10 says H3 must not exceed the 95th percentile of the random patch null. The
code asked instead whether H3 scored below the real interface. It now uses the rule of the plan.
Neither rule can tell much. The H3 radical fraction is zero in every one of the 123 held out
species that have an H3 orthologue, so its AUROC sits near 0.5 by construction.

Control 4. Section 10 asks that both the delta AUROC and the delta MCC intervals exclude zero.
The code checked delta AUROC alone. The baseline also called species at 0.5, while the
structural model used its Youden threshold. The baseline now takes its own Youden threshold on
the discovery clade, frozen in `models/baseline_signature.json`, and the pass needs both
intervals.

Section 9 resamples species, but species of one genus share their history and are not
independent. An interval that resamples whole genera is now reported next to it. It is not a
pass criterion.

#### Departures from the plan that stay

These were found in the same review and left as they are, because changing a feature or a rule
now, with every result known, is what section 12 forbids.

- `conserved_site_shift` of amendment 7 uses the entropy of the whole family alignment, not of
  the subclade alignment that section 8 names.
- `indel_burden` counts the interface positions that have any gap within five alignment columns,
  not gap openings within five residues.
- The bimodal rule adds up all minor classes. Only L. cidri depends on it, and it is positive
  either way.
- Control 3 tests radical fraction alone, against a null pooled across the four proteins, not the
  five feature signature protein by protein.
- Control 5 flags features but does not take them out of the headline, which uses all five.
- Chains are assigned by sequence identity, as amendment 3 says, not through UniProt as section 5
  says. Every accepted chain matches its protein at 100 per cent identity.
- Analysis B fits its assembly regression on all species, the held out ones among them. No label
  enters that fit.
- One Cep3 residue of 6GYS, chain J, author number 315, maps to 338, because the modelled
  residues are aligned rather than SEQRES. It is not a DNA contact, so the interface does not
  change. The other 6,200 or so mapped residues have an offset of zero.
- HHT1 and HHT2 encode the same protein, so the two H3 files hold the same sequences and the H3
  control is one gene counted twice.

#### Statements in this plan that were wrong

- Section 1 says the paper establishes that coevolution happened. The paper says "Our findings
  suggest that coevolution between the kinetochore and the evolving centromere sequences could
  be an important driver behind centromere transitions".
- Section 2 says the authors attribute the 10 bp jumps to the helical periodicity of DNA. They
  put it as a hypothesis: "As nucleosomal DNA twists at about 10.2 bp per turn, we hypothesize
  that an approximately 10-bp jump in CDEII length ensures that the CDEI motif remains in the
  orientation necessary for Cbf1 to properly bind the motif".
- Section 2 says the second endpoint uses all 1,562 annotated centromeres. Supplementary Data 2
  holds 1,562 rows for 137 species, and 45 of them carry no CDEII length: the three Naumovozyma
  species, N. baii, N. castellii and N. dairenensis, with 30 rows, and Grigorovia jiainica, with
  15. Both endpoints use the other 1,517 centromeres in 133 species. The text of the paper gives
  138 species.
- Section 4 lists Supplementary Data 6. It was never used or downloaded. Supplementary Data 5
  lists 166 assemblies, two of which are not NCBI accessions, and of the other 164 one has no
  NCBI record, which leaves the 163 genomes searched here.
- Amendment 6 was replaced by amendment 9 and should have said so.
- Amendment 8 says the 8 bimodal species are the ones the paper treats as caught mid transition.
  In Fig. 2b of the paper, read from the figure, L. cidri, L. fermentati and L. lanzarotensis are
  each drawn with a single centromere type. The species whose mixed centromeres the text
  describes are J. jinghongensis and the whole of Vanderwaltozyma.
- Amendment 9 says eight Lachancea species near 94 bp are positive. All 13 were, because the
  genus root state falls between the group at 83 to 94 bp and the group at 163 to 164 bp. That
  is the failure amendment 9 gave as its reason to reject the genus median.
- Amendment 11 says the overlap with the paper's significant branches cannot be checked. It can,
  from the paper's aBSREL files, and it is below.

#### Against the paper's own data

Step 07 sets the tree, the labels and the selection tests of this repository against the files
Helsen et al. deposited.

The trees now agree closely. On the 131 labelled species both trees hold, 120 of the 128 splits
of the tree here are also in theirs, a Robinson-Foulds distance of 16. The tree of amendment 12
shared 100 of its 127 splits with theirs, a distance of 54. Eremothecium, Kazachstania and
Vanderwaltozyma fall apart in both trees, and every other genus is one clade in both.
O. castellii now sits next to Cylindricascospora bacillispora and J. rosinii next to J. piceae,
as in their tree.

Worked out on their tree, the labels of section 2 give 26 positives, against 25 here, and one
species changes, J. spencerorum. Its CDEII median is 60 bp. The Jamesozyma root state is 52.06 bp
on the tree here and 51.41 bp on theirs, so the species sits 7.94 bp from it here, 0.06 bp short
of the 8 bp a shift needs, and 8.59 bp from it on theirs. The species the paper names as having
completed a transition, and the reason Jamesozyma is the discovery clade, is therefore labelled
ancestral here. The rule was not changed for it. The held out labels are the same on both trees,
so the transfer AUROC is too.

The labels here also part from the paper's own calls in four places, none of them changed,
because a relabelling made now would be the post hoc change section 12 rules out.

- Lachancea. All 13 species are positive, because the genus root state, 137.2 bp, lies between
  the two groups. Fig. 2b, read from the figure, draws L. kluyveri, L. cidri and L. fermentati as
  one centromere type and places a transition node at the base of the other ten.
- Vanderwaltozyma. The paper says "All species in this genus possess a mixture of centromeres
  with a CDEII of either about 75 bp or about 85 bp". Here only V. yarrowii is bimodal. In
  V. polyspora and V. tropicalis the two classes sit 7 bp apart and in V. verrucispora 6 bp,
  under the 8 bp a split needs, and the minor class of V. sp. UFMG-CM-Y7006 holds 2 of 16
  centromeres, under the 15 per cent of section 2.
- Yueomyces. All three species are positive, at 30, 30 and 70 bp against a root state of
  44.2 bp. Fig. 4a of the paper, read from the figure, marks the genus "NA".
- O. castellii. Positive here, as the only species of its genus, against a whole tree state of
  100.5 bp. Fig. 2a, read from the figure, draws it as a centromere type of its own and marks a
  transition node where it splits from C. bacillispora, so here the two agree.

The selection tests, matched branch by branch on the species each branch separates, agree on
every branch the paper reports for these five proteins. Their runs have three significant
branches among Cbf1, Ndc10, Cep3, Cse4 and Mif2, and all three are significant here: Cbf1 of
J. spencerorum at a corrected p of 0.0040, against 1.4e-6 in theirs, the Cbf1 branch above
J. jinghongensis and J. spencerorum at 0.030, against 0.031, and Ndc10 of J. hellenica at 0.0011,
against 0.0088. Three more are significant here and not in theirs: the Cbf1 branch above
J. gamospora and J. hellenica at 0.0094, against 0.12, Ndc10 of J. gamospora at 0.00057, against
0.12, and the Ndc10 branch above J. gamospora and J. hellenica at 0.016, against 0.18. Cep3,
Cse4 and Mif2 show nothing in either. The two runs differ in trimming, trimAl gappyout here with
338 Cbf1 codons against Gblocks there with 214, and in the tree. The paper tested 21 proteins,
this repository five.

#### What this benchmark does not test

The paper places the Cbf1 signal away from DNA: "Most of the signal comes from a small segment of
the N-terminal tail of the protein, close to the bHLH leucine zipper domain that binds CDEI". It
reports that in J. spencerorum "the mutations resulted in a new acidic patch close to the zipper
domain". The 5.0 A interface of section 7 holds Cbf1 residues 219 to 256 of the S. cerevisiae
protein, the part of the bHLH domain that touches DNA, so `net_charge_shift` cannot see that
patch. The features of section 8 measure change at the DNA contact surface, and a failure to
transfer says nothing about the tail.

#### The results now

The tables in `results/` come from one run of a fresh clone at commit 67be972 with
`--jobs 6 --threads 8`. It took 1 h 35 min on our laptop, 1 h 8 min of it the species tree. The
discovery features it built are identical to the ones the frozen model was fitted on, so every
discovery score is the one the model gave when it was fitted. 132 of the 133 labelled species
are scored. The one left out is M. bulderi, which has no genome.

| | amendment 12 | this run |
| --- | --- | --- |
| species tree | GTR+G4 on codons, hung from the first species | LG+G4 on protein, rooted on the Mucorales |
| labelled species scored | 130 | 132 |
| positives among the held out species | 23 of 123 | 24 of 125 |
| positives in the discovery clade | 2 of 7 | 1 of 7 |
| transfer AUROC | 0.651 (0.510 to 0.791) | 0.634 (0.497 to 0.769) |
| the same, whole genera resampled | not computed | 0.219 to 0.784 |
| sister clade permutation, p on AUROC | not run | 0.134 |
| shuffle inside each genus, p | 0.4545 | 0.381 |
| real interface, AUROC against the 95th percentile of 1,000 patches | 0.576 against 0.727 | 0.590 against 0.738 |
| canonical H3, AUROC | 0.495 | 0.490 |
| delta AUROC against the plain baseline | -0.007 (-0.130 to 0.123) | -0.009 (-0.142 to 0.135) |
| delta MCC against the plain baseline | +0.077 (-0.149 to 0.309) | +0.074 (-0.178 to 0.320) |
| features tracking assembly quality more than the label | 4 of 5 | 4 of 5 |
| checks passed | 2 of 6 | 1 of 6 |
| Cbf1 of J. spencerorum, corrected p | 0.0025 | 0.0040 |

Control 1 now fails. The interval of amendment 12 cleared chance by 0.010 and this one misses it
by 0.003, so the pass then and the fail now describe the same thing: an AUROC near 0.63 whose
interval reaches down to 0.5. With whole genera resampled the interval runs from 0.219 to 0.784.

The sister clade null gives p = 0.134 on AUROC, so control 2 fails. On PR-AUC the same null
gives p = 0.019 and on MCC p = 0.095. Read on PR-AUC, the check would pass. The naive tip
shuffle gives p = 0.022. The only check that passes is the H3 control, which cannot fail.

Lachancea supplies 13 of the 24 held out positives, and without it the AUROC is 0.484, on 112
species with 11 positives. Against labels worked out the two other ways, the same scores give
0.378 (0.250 to 0.521) with whole tree ancestral states and 0.531 (0.319 to 0.744) with genus
medians. The secondary analyses of amendment 10 give 0.491 (0.370 to 0.619) for A, 0.547
(0.417 to 0.677) for B and 0.638 (0.500 to 0.762) for C, whose gain over the plain baseline is
0.155 with a lower bound of -0.047. No interval among them clears chance, and none of them
beats the within genus null.

#### Cautions that stand

- The label of J. spencerorum turns on 0.06 bp, and J. jinghongensis, 6.94 bp from the root, is
  positive only as bimodal. The model was fitted when both were positive, and it is not
  refitted. With one positive left in the discovery clade, its AUROC of 0.83 there means
  nothing.
- Four of the five coefficients are negative, radical fraction at -0.64, which runs against the
  idea that more radical change at the interface goes with a transition. 36 of the 125 held out
  species, 28.8 per cent, have at least one feature more than 3 SD from the discovery clade's
  scaling, up to 10.4 SD, so for more than a quarter of them the model extrapolates.
- The leakage rule of control 5 compares two small correlations with no uncertainty on either,
  and the assembly only model, at 0.659, is scored in sample.
- The Cbf1 proteins of J. spencerorum and J. jinghongensis are 253 and 247 residues long, against
  324 to 374 in the other five species, so part of the selection signal depends on where the
  aligner puts a long gap in a low complexity tail. The agreement with the paper on three
  branches says the orthologues are right. It is not an independent test.
- The bundles put a Cse4 nucleosome and a Cbf1 dimer on 80 to 100 bp of centromere, short of the
  147 bp a nucleosome wraps, with no CBF3 or CCAN, and the elongated DNA is longer than the
  ancestral, which by itself can raise a score.

### 2026-12-12, amendment 14: a third review, species with a missing protein, and corrections

After amendment 13 the repository was read again from the start: once as a referee from the
field would read it, with the paper, its supplementary data and the structure papers at hand,
and twice through the code, once for the sequences, the tree and the bundles and once for the
labels, the model and the statistics. All of it was done with the results of amendment 13
known. The frozen model was not refitted, and the discovery features built in the new run are
identical to the ones it was fitted on. One change below moves the headline result, and it
moves it down.

#### Held out species that lack one of the proteins

Eight labelled held out species have no orthologue of one of the four proteins that carry an
interface: Cep3 in Lachancea cidri, Yueomyces silvicola, Y. sinensis and Y. sp. yHKB289, Cbf1
in Torulaspora delbrueckii, T. maleeae, T. sp. 2017 38-3 and Y. sp. yHKB289, and Cse4 in
Kazachstania viticola. Step 03 averaged each feature over the proteins that were found.
Section 6 says an orthologue that cannot be recovered is reported and not imputed, and an
average over the proteins that are left is an imputation. It was not a harmless one. Without
Cep3, `indel_burden` falls far below anything in the discovery clade, its coefficient is
-0.64, and the four species without Cep3 took the four highest scores among the held out
species: Y. silvicola 0.983, Y. sinensis 0.959, L. cidri 0.929 and Y. sp. yHKB289 0.828, all
four positive. Without Cbf1 the same feature goes the other way, and the three Torulaspora
species, all negative, scored 0.004 to 0.006. These eight species are now marked
`missing_protein` in `results/frozen_scores.tsv` and are not scored. Their scores stay in that
table, and `results/benchmark_summary.tsv` keeps the old pooled result as a row of its own.

The proteins exist. The protein sets Helsen et al. deposited on figshare hold every one of
them except Cse4 of K. viticola, which they lack too, so these are misses of the search here.
There are two kinds. Yueomyces Cep3 is 402 to 439 residues against 608 in S. cerevisiae, and
too far from it for tblastn: their Y. sinensis Cep3 matches contig JAKTVU010000053.1 of the
assembly searched here at 100 per cent identity over 439 residues, and none of the five best
hits of the S. cerevisiae query lies on that contig, even at an e-value of 10. Their L. cidri
Cep3, 605 residues, finds no match at all in the L. cidri assembly listed in Supplementary
Data 5, GCA_030569995.1 (tblastn, e-value 1e-5), so it comes from another assembly. Cbf1 of the three Torulaspora species and of Y. sp. yHKB289
was found by tblastn and then failed the reciprocal check, for a reason that lies in blastp.
These Cbf1 sequences carry long acidic, low complexity stretches, and the composition based
score adjustment blastp makes by default removes the S. cerevisiae Cbf1 hit altogether, so
nothing passes the 1e-5 cut. With the adjustment turned off, S. cerevisiae Cbf1 is their best
hit by far, at bitscores of 208 for T. delbrueckii and 186 for Y. sp. yHKB289. The search was
not changed. Recovering these proteins would mean new alignments, which would change the
features of the discovery clade the model was fitted on. A future version should run the
reciprocal check without that adjustment and search divergent proteins such as Yueomyces Cep3
with a profile built from the orthologues already found.

Where both sides found a protein, the sequences are the same. Step 07 now compares the five
protein sets species by species, in `results/orthologs_vs_paper.tsv`: the median identity is
1.000 for all five proteins, and 127 to 130 of the 128 to 132 species found by both sides sit
at 0.99 or more. Their Yueomyces sp. HY-2023a is the genome NCBI and the atlas call
Y. silvicola, GCA_030179955.1, and its Cbf1 is the same 402 residues on both sides.

#### Ten more bugs, and what each one did

First, the function that roots the tree on the Mucorales hung it first from the first species
in the file and in doing so set that species' branch to zero. That species is Arxiozyma
bovina, whose branch is 0.0073 in the IQ-TREE output. With the branch back, the Arxiozyma root
state moves from 50.75 to 50.19 bp, the whole tree estimates move by at most 0.51 bp, and no
label changes. The topology and the support values are as they were, and the selection tests,
which use only the Jamesozyma part of the tree, are not affected.

Second, the AUROC and PR-AUC functions ranked a missing score above every real one. Only the
H3 control had missing scores, for two Vanderwaltozyma negatives with no H3 orthologue, and its
AUROC of 0.490 came from them. It is now 0.500 exactly, because the H3 radical fraction is zero
in every other species.

Third, the random patches of control 3 were drawn from residues more than 5.0 A from DNA in
some chain of some template, so a residue that touches DNA in one copy and not in another
entered the pool. 60 of the 103 interface residues did. Interface residues are now kept out of
the pool, as section 10 says.

Fourth, control 3 worked out the ancestral residue its own way, dropping gaps and asking for two
relatives with a residue, where amendment 4 and feature 1 count gaps. It now uses the rule of
feature 1, so the real interface in control 3 scores exactly the radical fraction the frozen
model saw.

Fifth, the plain baseline of control 4 was fitted again on every run, on the current labels,
in which J. spencerorum is ancestral, while the structural model was fitted when it was
positive. Section 10 asks for the same freezing discipline. The baseline is now fitted on the
labels the structural model was fitted on, J. jinghongensis and J. spencerorum positive, and
step 04 checks those labels by fitting the structural model on them again: its coefficients
come back to the last digit. The unrounded Youden threshold of amendment 13 uses the same
labels and is unchanged at 0.7076.

Sixth, the comment above the label code in step 03 said each species is left out of its own
ancestral estimate, which has not been true since amendment 9. The genus root is built from
every species of the genus, the one being labelled among them. The comment now says so, and the
same root with each species left out is written to `results/labels.tsv` and counted in
`results/label_sensitivity.tsv`.

Seventh, step 08 judged each secondary analysis against the shuffle inside genera, which
amendment 13 found hardly moves a label. It now reports the sister clade null as well and
judges on it, as control 2 does.

Eighth, the reading frame was read straight through runs of N, so J. rosinii H2A came out as
two halves of H2A with seven X between them, and went into three bundles. A protein with an X
in it is now treated as missing and the S. cerevisiae chain is used, so 9 of the 93 bundles
borrow a chain instead of 6.

Ninth, step 06 looked for each prediction folder under the bundle name as written. AlphaFold 3
names its output folder after the job in lower case, so folders are now matched without regard
to case.

Tenth, `run_all.sh` compared step numbers as text, so `--from 4` matched no step and ran
nothing. Step numbers are now padded to two digits, and anything that is not a number stops
the run with a message.

#### More statements in this plan that were wrong

- The opening of section 13 says no amendment was made in response to a model result and all
  were made before the control suite was run. That holds for amendments 1 to 9. Amendments 10
  to 14 were written with the results known, and each says so.
- Section 5 says 8OW0 and 8OVW are complexes on centromeric CEN3 DNA. Dendooven et al. (2023)
  built them, and 8OW1, on C0N3, "a near-native centromere sequence ... with stabilizing W601
  DNA substituted for CDEII", and 6QLD on "non-native Widom 601 DNA (W601)". The DNA of 6UPH is
  the 601 sequence too. Of the four Cse4 templates only 7K78 wraps a native centromere. The
  contacts that define the interface at CDEI and CDEIII are on native sequence, and most of
  those around the nucleosome are not.
- Amendment 1 says 7ON1 holds a 549 residue CENP-C from another budding yeast. RCSB lists it as
  S. cerevisiae Mif2, UniProt P35201. Only residues 284 to 304 are modelled, in two copies, and
  none comes closer than 16.0 A to DNA, so the conclusion stands: no template gives Mif2 a DNA
  interface.
- Section 5 calls 7K7G a canonical H3 nucleosome. It is one, and it also holds a 48 residue
  fragment of Cep3, UniProt P40969. Its title on RCSB is "nucleosome and Gal4 complex".
- Amendment 13 says the paper describes mixed centromeres only for J. jinghongensis and the
  whole of Vanderwaltozyma. The paper also says "Although some genera, such as Lachancea and
  Vanderwaltozyma, show a consistent mix of CDEII lengths".
- Amendment 13 gives the label of J. spencerorum as a matter of the tree. Its own 60 bp is
  part of the genus root it is measured from. With it left out the root is 51.67 bp, the
  species sits 8.33 bp away and is transitioned. On the paper's tree, with it included, the
  root is 51.41 bp.
- Amendment 13 counts 3 of the 166 listed assemblies as not on NCBI. Two are not NCBI
  accessions, and the third, M. bulderi, is an accession with no NCBI record.
- Amendment 13 reports Eremothecium as not one clade in either tree. Ashbya aceri sits inside
  it, and Ashbya is treated as a synonym of Eremothecium, so the split is in the names only.
- Amendment 11 counted the significant branches of the paper and amendment 13 matched three of
  them. All eight P values printed in Fig. 4d of the paper are in the files the authors
  deposited, and step 07 lists them in `results/paper_absrel_significant.tsv`: Cbf1 twice,
  Ndc10, Nkp1, Scm3, Skp1, Chl4 (CENP-N) and Cnn1 (CENP-T). In the run of amendment 13 the
  Ndc10 branch of J. gamospora came out at 0.00057, the value of their Scm3 branch, by chance.
  In the clean run below it is 0.00050.

#### Departures from the plan that stay, in addition to those of amendment 13

- Each feature is the mean of the per protein values, not one value over the interface
  residues of all proteins put together, as "concatenated" in section 8 could also be read.
- The gene wide dN/dS of the baseline is an uncorrected pN/pS against S. cerevisiae over the
  marker supermatrix, which saturates at these distances.
- The random patches of control 3 are residues matched one by one on exposure, not connected
  patches on the surface.
- Control 2 has no null for interface enrichment, and control 5 does not test each assembly
  metric against the label on its own.
- The reading frame runs from the first ATG after an in frame stop to the next stop, with no
  splicing. Among the targets this leaves Cep3 short in A. bovina, Zygosaccharomyces sapae and
  Kazachstania kunashirensis, where the gene is split across contigs and one piece is kept.
  Among the markers it truncates TUB1 and adds intron or upstream sequence to a few others.
  Candida albicans is read with the standard code, although it reads CTG as serine. In species
  that kept both copies after the genome duplication, a marker can be either copy.
- No template has any alternate conformation, so the occupancy rule of section 7 never applies.
- Each permutation p value comes from 1,000 draws and carries a Monte Carlo error of about
  0.015. The sister clade p is 0.41 in control 2 and 0.36 for the same scores and labels in
  step 08, which differ only in the random numbers drawn.

#### What the labels can and cannot see

- The label asks how far a species sits from the root of its own genus. Every shift between
  genera, Saccharomyces near 85 bp against Kazachstania like genera near 50 bp, for example, is
  invisible to it. The transitions the paper places deep in the tree are not tested here.
- A Brownian root can fall between two regimes. In Lachancea it falls at 137.2 bp, between
  groups at 83 to 94 bp and 163 to 164 bp, so L. kluyveri, whose 164 bp the paper treats as the
  ancestral type, is labelled transitioned.
- The five species alone in their genus are measured against the whole tree. Hagleromyces
  aurorensis, at 133 bp next to genera near 133 bp, is transitioned against an estimate of
  109.1 bp, and C. bacillispora and O. castellii, each the other's closest relative, are both
  transitioned. Without these five species the AUROC is 0.633.
- The features compare a species with the commonest residue of its own genus. A change shared
  by most of a genus becomes the consensus and is not seen.

#### The results after this amendment

The fixes were first run as steps 03 to 09 on the data of the clean run of amendment 13. The
repository was then cloned afresh at commit a1af9a2 and run from start to finish with
`--jobs 6 --threads 8`. It took 1 h 23 min on our laptop, 54 min of it the species tree, and
used at most 1.2 GB of memory. The fresh run gave back every committed file byte for byte, the
tree, the labels, the features, the controls, the secondary analyses, the figures and the
bundles among them, except the step times and the aBSREL results. aBSREL fits its models from
random starting points and gives slightly different P values on every run. The same six
branches are significant in both runs. Cbf1 of J. spencerorum moved from 0.0040 to 0.0032, and
the Cbf1 branch above J. gamospora and J. hellenica from 0.0094 to 2.6e-10, a branch amendment
11 had already seen at 1.0e-11. The tables in `results/` now hold the aBSREL results of the
fresh run, so every number in them comes from that one run.

| | amendment 13 | now |
| --- | --- | --- |
| held out species scored | 125, 24 positive | 117, 20 positive |
| transfer AUROC | 0.634 (0.497 to 0.769) | 0.548 (0.402 to 0.698) |
| the same, whole genera resampled | 0.219 to 0.784 | 0.168 to 0.714 |
| sister clade permutation, p on AUROC | 0.134 | 0.413 |
| the same null, p on PR-AUC | 0.019 | 0.395 |
| naive tip shuffle, p | 0.022 | 0.259 |
| shuffle inside each genus, p | 0.381 | 0.506 |
| real interface against the 95th percentile of 1,000 patches | 0.590 against 0.738 | 0.648 against 0.749 |
| canonical H3, AUROC | 0.490 | 0.500 |
| plain baseline, AUROC | 0.643 (0.526 to 0.749) | 0.628 (0.513 to 0.743) |
| delta AUROC against the plain baseline | -0.009 (-0.142 to 0.135) | -0.080 (-0.211 to 0.047) |
| delta MCC against the plain baseline | +0.074 (-0.178 to 0.320) | -0.057 (-0.289 to 0.194) |
| features tracking assembly quality more than the label | 4 of 5 | 3 of 5 |
| checks passed | 1 of 6 | 1 of 6 |
| AUROC without Lachancea | 0.484 | 0.274 |

Every one of the four refutation rules of section 12 holds: the transfer interval includes
0.5, the sister clade p is above 0.05, the real interface stays under the 95th percentile of
the patch null, and the delta AUROC interval includes zero. The plain baseline, which knows
only how far each species sits from S. cerevisiae, the pN/pS of its markers, the mean length
of its kinetochore proteins and its GC content, clears chance on its own, and the structural
model does not.

Lachancea gives 12 of the 20 held out positives, every one of its 12 scored species, and
without it the AUROC is 0.274, so the frozen model ranks the other positives below the
negatives. The radical fraction of the real interface alone, 0.648, does better than the
model built on it, and still sits inside the patch null, whose mean is 0.626. Against labels
from whole tree ancestral states or genus medians the same scores give 0.330 (0.209 to 0.469)
and 0.407 (0.218 to 0.612). The secondary analyses of amendment 10 give 0.473 (0.348 to 0.598)
for A, 0.408 (0.298 to 0.527) for B and 0.575 (0.420 to 0.736) for C, whose gain over the
plain baseline is 0.105 with a lower bound of -0.086. None clears chance, and none beats the
sister clade null.

### 2026-12-12, amendment 15: a second search, steadier selection tests and connected patches

Three more changes, all made with the results known. The first is a sensitivity analysis and
moves no number of the main result. The second changes the selection P values but not one
significance call. The third changes the null of control 3, which fails with either null.

#### A second search for the proteins the first one missed

Step 02 has a new stage, `recover`, which looks again in every labelled species that lacks one
of the five proteins: nine species, ten proteins. Every orthologue already found is used as a
tblastn query, the loci are grouped as in the first search, and a candidate is accepted when
blastp, run without the composition based adjustment against the S. cerevisiae proteome and the
orthologues already found, puts it closest to the same protein. Nothing it finds enters the
orthologue files, the alignments, the tree or the features of the main result. The genes that
gain sequences are aligned again in a folder of their own, and analysis E of step 08 builds
the features from those alignments and scores them with the frozen model as it is.

Eight of the ten proteins come back: Cbf1 of T. delbrueckii, T. maleeae, T. sp. 2017 38-3 and
Y. sp. yHKB289, Cep3 of all three Yueomyces species, found through the Cep3 of Henningerozyma
blattae, and Mif2 of J. gamospora. All eight are identical to the sequences Helsen et al.
deposited (`results/recovered_vs_paper.tsv`). Two are not found. The only candidates for
L. cidri Cep3 sit closest to other zinc cluster proteins, as expected for a gene that is not
in the assembly searched, and the only candidates for K. viticola Cse4 sit closest to H3, a
protein the paper's sets lack too.

The new alignments move the discovery features by at most 0.019 of their spread in the frozen
model and the discovery scores by at most 0.001. Six species are back in the held out set,
which then holds 123 species with 23 positives. The AUROC is 0.541 (0.391 to 0.680) against
0.548 without them, the sister clade p is 0.408, and the gain over the plain baseline is
-0.066 with a lower bound of -0.208. With a real Cep3 the three Yueomyces species, which took
ranks 1, 2 and 4 when their features were averaged over the other proteins, rank 64, 68 and
116 of 123. Their high scores came from the missing protein, and the main result stands.

#### aBSREL on one thread

Amendments 11 to 14 put the run to run changes in the aBSREL P values down to random starting
points. The cause is the threads. On one thread aBSREL gives the same answer every time. On
eight, the sums come out in a different order from one run to the next and the fit lands on a
slightly different optimum: for Cbf1 the log likelihood of the full model was -5357.7198 on one
thread and -5357.7208 and -5357.7203 in two runs on eight, and the Cbf1 branch of
J. spencerorum came out at 3.2e-9, 0.0032 and 0.0040. Setting HyPhy's RANDOM_SEED changed
nothing.

The selection stage now fits every gene on one thread, the five genes side by side, so the
result is the same on every run. A new stage, `selection_check`, fits each gene again on 2, 4
and 8 threads, `results/selection_thread_check.tsv` holds every fit, and step 07 reports the
range next to the single thread value. The six branches that were significant before are
significant in all four fits of each:

| branch | one thread | range over four fits | paper |
| --- | --- | --- | --- |
| Cbf1, J. spencerorum | 3.2e-9 | 2.9e-9 to 0.0032 | 1.4e-6 |
| Cbf1, above J. gamospora and J. hellenica | 0.0098 | 2.6e-10 to 0.0098 | 0.12 |
| Cbf1, above J. jinghongensis and J. spencerorum | 0.030 | 0.030 to 0.030 | 0.031 |
| Ndc10, J. gamospora | 0.00046 | 0.00046 to 0.00060 | 0.12 |
| Ndc10, J. hellenica | 0.00097 | 0.00063 to 0.0012 | 0.0088 |
| Ndc10, above J. gamospora and J. hellenica | 0.011 | 0.0034 to 0.017 | 0.18 |

No call depends on the number of threads. The size of a P value does, by up to six orders of
magnitude on the J. spencerorum branch, so a single aBSREL P value is best read as a call and
not as a strength.

#### Connected patches in control 3

Section 10 asks for random surface patches matched to the interface in size and exposure. The
code drew residues one at a time, each matched in exposure to one interface residue, from
anywhere on the protein, so a patch was spread over the whole surface. Control 3 now draws
connected patches. For each protein it uses the chain copy that holds the most DNA contacts,
8OVW chain B for Cbf1, 6GYS chain C for Cep3, 6QLD chain e for Cse4 and 6GYS chain E for
Ndc10. A patch starts at a random exposed residue that touches DNA in no template and takes in
its nearest exposed neighbours, by alpha carbon distance, until it is as large as the
protein's interface. A patch is kept when its mean exposure is within 0.05 of the interface's,
and after 200 tries the closest one is taken. No Cse4 patch comes that close: its DNA contacts
average 0.50 and the rest of its exposed surface 0.42, so its patches are all the closest of
200 tries. The scattered draws are kept as a second null.

The radical fraction of the real interface, 0.648, sits below the 95th percentile of the
connected patches, 0.802, at p = 0.499, and below that of the scattered draws, 0.749, at
p = 0.380. Canonical H3, at 0.500, stays inside both. Control 3 fails either way, and the
checks passed stay at 1 of 6.

#### A clean run of all of it

The repository was cloned afresh at commit a9e879d and run from start to finish with
`--jobs 6 --threads 8`. It took 1 h 49 min on our laptop, 1 h 5 min of it the species tree,
and used at most 1.2 GB of memory. It gave back every committed file byte for byte except
three kinds: the step times, the fits on 2, 4 and 8 threads, whose P values move from run to
run as described above, and the aBSREL output files, which record their own run times and the
path of the alignment. The single thread P values came back the same to the last digit. The
ranges in the table above are those of this run, and the committed files come from it.

### 2026-12-12, amendment 16: three more questions asked after the result, and tests

Three more analyses and a set of tests, all added with the results known. None changes the
main result, and each is labelled in `results/secondary_analyses.tsv` for what it is.

#### Labels from length classes on the whole tree

The genus root of amendment 9 is worked out from the species of the genus alone, so in a genus
with two length regimes it lands between them: 137.2 bp in Lachancea, between groups at 83 to
94 bp and 163 to 164 bp. As a sensitivity check, CDEII medians are put into classes 10 bp wide,
the paper's step, and the class at each genus root is reconstructed on the whole tree, so the
sister genera count too, with a Markov model of one rate fitted by maximum likelihood. Two
versions were fitted, one stepping a single class at a time (log likelihood -181.6) and one
able to jump to any class (-119.2), and the one that fits better, with jumps, is used. A genus
of one species takes the node above it. A species is positive when its median lies 8 bp or
more from the class at its genus root, or when it is bimodal. The roots of both versions are in
`results/genus_roots_discrete.tsv`.

The Lachancea root moves to 160 bp, at a probability of 1.00, so L. kluyveri is ancestral and
the ten species near 94 bp are positive, which is how Fig. 2b of the paper draws it. L. cidri
and L. fermentati stay positive, as bimodal species. The
Jamesozyma root is 50 bp, so J. spencerorum and J. jinghongensis are both positive, as they
were when the model was fitted, and Hagleromyces, at 130 bp like its sister genera, is
ancestral. Three roots are uncertain: Yueomyces at 30 bp and Henningerozyma at 190 bp, each
with a probability near 0.3, and Cylindricascospora and Oligophagozyma at 80 bp, at 0.52.
The labels count 20 positives of 133. Against them the frozen scores give an AUROC of 0.649
(0.495 to 0.790) on the 117 held out species, 16 of them positive and 11 of those Lachancea,
with a sister clade p of 0.203. It is the highest of the label variants, and its interval
still reaches below chance.

#### Every genus left out in turn

The frozen model was fitted on seven species, so its failure could come from that thin start
rather than from the features. Here the same logistic model is fitted on every genus but one
and scores the genus left out, for each of the 23 genera in turn, on the 124 species with all
four proteins, 21 of them positive. No model sees the genus it scores. The five features give
an AUROC of 0.495 (0.379 to 0.611), with a sister clade p of 0.455, and the plain baseline
treated the same way gives 0.252 (0.166 to 0.344), below chance, because what divergence
predicts in some genera runs the other way in Lachancea. With every other genus to learn from,
the features still carry no signal from one genus to the next.

#### The Cbf1 tail

The five features measure change at residues that touch DNA, and Helsen et al. place most of
the Cbf1 signal in its N-terminal tail, with a new acidic patch in J. spencerorum. Three
measures of that tail are scored as they are, with nothing fitted, an acidic gain counting as a
transition:

- the whole tail before the DNA contacts, S. cerevisiae residues 1 to 218, column by column
  against the commonest residue of the rest of the genus: AUROC 0.576 (0.444 to 0.703),
  sister clade p 0.178
- the five sites where aBSREL finds an evidence ratio of 10 or more on the J. spencerorum
  branch, the ratio of a site's likelihood with that branch free to its likelihood with the
  branch held neutral, as in Fig. 4e of the paper: 0.513 (0.403 to 0.620), p 0.457
- the net charge of the 40 residues just before the DNA contacts, against the median of the
  rest of the genus: 0.507 (0.317 to 0.687) on the 112 held out species with a full window and
  a relative, 16 of them positive, p 0.513

The first two compare column by column and miss the patch. In J. spencerorum the acidic
stretch, DVDHDPDHDHGDDVDDD, with 13 aspartates and glutamates against 5 lysines and arginines in
the last 40 residues of the tail, sits where the alignment is full of gaps. The third measure
reads the sequence and sees it: J. spencerorum is the most acidic species of its genus, 5.8
charges more negative than the median of the rest, and J. jinghongensis comes second, at 2.2.
The patch marks the two Jamesozyma species the paper names, and it predicts nothing in the
other genera. The window of 40 residues and the evidence ratio of 10 were set after the
discovery genus was looked at and before any held out species was scored.

#### Tests

`tests/test_core.py` holds 13 checks, run with the unittest module of Python: AUROC against the
pairwise definition, with ties and with missing scores, PR-AUC, MCC, the Grantham distance, the
tie rule of the consensus residue, the brownian genus root, the root with a species left out,
the rooting of the tree with every branch length kept, the rotation behind the sister clade
null, the discrete root model and the 8 bp rule that splits length classes. `run_all.sh` runs
them first and stops if one fails. The missing score bug and the rooting bug of amendment 14
would each have failed one of them.

#### A last clean run

The repository was cloned afresh at commit 19b08bf and run from start to finish with
`--jobs 6 --threads 8`. The 13 tests passed first. The run took 2 h 8 min, 1 h 22 min of it the
species tree, longer than before because the laptop was busier, and used at most 1.2 GB of
memory. Every committed file came back byte for byte, the three analyses above among them,
except the step times, the fits on 2, 4 and 8 threads and the run times aBSREL writes into its
output. The single thread P values were the same to the last digit. On more threads the Cbf1
branch of J. spencerorum reached 0.0040 this time, against 0.0032 in the run of amendment 15,
and every branch stayed significant in all four fits. The committed files come from this run.

#### A clean run with the CDEI study

The repository was cloned afresh at commit 1b64674, which adds step 10, the study of
`docs/cdei_plan.md`, and run from start to finish with `--jobs 6 --threads 8`. The 13 tests
passed first. The run took 1 h 55 min, 1 h 10 min of it the species tree, and used at most
1.2 GB of memory. Every committed file came back byte for byte, the four CDEI tables and
figure 6 among them, except the step times, the fits on 2, 4 and 8 threads and the run times
aBSREL writes into its output. The single thread P values were the same to the last digit, and
every branch stayed significant in all four fits. The committed files come from this run.
