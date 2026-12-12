# Plan: fixed readers and drifting centromere DNA

Written on 2026-12-12 and committed before any of the tests below was run. Changes after this
point go into a dated amendment at the end, as in `docs/analysis_plan.md`.

## The question

The benchmark in `docs/analysis_plan.md` found that change at the DNA contacts of the inner
kinetochore does not predict CDEII length transitions. CDEII is not read base by base. The
sequence-specific readers of a point centromere are Cbf1, which binds the CDEI E-box, and the
CBF3 complex, whose subunit Cep3 binds the CCG core of CDEIII. This plan asks how those two
recognition sites and their readers have changed across the Saccharomycetaceae, and tests four
predictions taken from the literature.

## What was seen before this plan was written

While the design was checked, the following were looked at, and the tests below were chosen
knowing them:

- across the 1,477 CDEI sequences of the atlas, the E-box core is CACGTG in 517, CACATG in 337
  and CATGTG in 238, and the share of CACGTG per genus runs from 0.00 to 0.75; the three
  Yueomyces species have no CDEI annotated
- the four Cbf1 residues whose side chains touch E-box bases in 8OW0, 8OVW and 8OW1, His227,
  Glu231, Arg234 and Arg235, are the same in all 159 genomes with a Cbf1 orthologue
- the CDEIII triplet at positions 13 to 15 is CCG in 1,426 of the 1,517 centromeres
- the base contacting residues of Cep3 and Ndc10 vary, mostly arginine to lysine

The variation of CDEI and CDEIII position by position within genera, and their phylogenetic
signal, had not been computed.

## Literature behind the predictions

- Shimizu et al. 1997, EMBO J 16:4689-4697, doi:10.1093/emboj/16.15.4689. In the yeast bHLH
  protein Pho4 the E-box is read by His5, Glu9 and Arg13, as in Max and USF. In Cbf1 the same
  spacing is His227, Glu231 and Arg235.
- Ferre-D'Amare et al. 1993, Nature 363:38-45, doi:10.1038/363038a0: Max reads CACGTG through
  direct contacts between its basic region and the major groove. Ellenberger et al. 1994, Genes
  Dev 8:970-980, doi:10.1101/gad.8.8.970: in E47 the discrimination between E-boxes happens at
  the centre of the E-box. In the Cbf1 structures used here, Glu231 touches the outer bases of the
  E-box and Arg235 the two central ones, which is where H2 expects the drift.
- Niedenthal et al. 1991, Mol Cell Biol 11:3545-3553, doi:10.1128/mcb.11.7.3545-3553.1991: the
  CDEI palindrome CACRTG, with a purine at R, is what matters for faithful segregation.
- Wilmen et al. 1994, Nucleic Acids Res 22:2791-2800, doi:10.1093/nar/22.14.2791: CACGTG binds
  Cbf1 best, and a longer palindrome raises chromosome loss, pointing to a need for asymmetric
  Cbf1 sites at the centromere.
- Jehn et al. 1991, Mol Cell Biol 11:5212-5221, doi:10.1128/mcb.11.10.5212-5221.1991: the CDEIII
  core is essential and its palindromic half-sites act asymmetrically.
- Henikoff et al. 2001, Science 293:1098-1102, doi:10.1126/science.1062939: centromeric DNA
  evolves fast while the machinery that segregates chromosomes is conserved.

## Predictions and tests

Species are the 133 of the atlas. Cbf1 sequences come from the alignment of step 02 with the
proteins of the second search added (`data/interim/alignments_recovered/CBF1.aln.faa`). Every test
is one-sided, its P value comes from 10,000 random draws with the seed 20261206, and the four P
values are corrected together by Holm's method. A prediction holds when its corrected P value is
below 0.05.

H1, the readers do not change. The Cbf1 residues whose side chains come within 4.0 A of an
E-box base in any of the three structures are more conserved than the rest of Cbf1. For each
position resolved in the structures, the number of atlas species whose residue differs from the
commonest one is counted. The statistic is the mean of that count over the readers, and the null
draws sets of the same size from all resolved positions. This quantifies what was already seen.

H2, CDEI changes at the centre of its E-box. Within each genus, the Shannon entropy of each of the
six E-box positions is computed over all its annotated CDEI. The statistic is the number of genera
in which the mean entropy of the two central positions exceeds that of the four outer positions,
and the null swaps the central and outer labels at random within each genus. Genera with fewer
than five annotated CDEI are left out.

H3, CDEI composition follows the tree. The trait is a species' share of CACGTG among its CDEI.
The statistic is the mean absolute difference in that share between sister species, over every
pair of atlas species that are each other's closest relatives on the species tree of step 02, and
the null shuffles the shares over the species.

H4, the CDEIII core is held while its flanks drift. Within each genus, the entropy of the three
CCG positions, 13 to 15, is compared with that of the three positions on either side, 10 to 12
and 16 to 18. The statistic is the number of genera in which the core has the lower mean
entropy, and the null swaps the core and flank labels at random within each genus. Genera with
fewer than five centromeres are left out.

## What will be reported

Every test, its statistic, its P value before and after correction, and whether the prediction
holds, in `results/cdei_tests.tsv`, whatever the outcome. The position by position conservation
of Cbf1 and the entropies behind H2 and H4 go into their own tables, and one figure shows the
readers and the two DNA sites. Nothing here changes the benchmark or its frozen model.

## Results, 2026-12-12

All four predictions hold. The tests are in `results/cdei_tests.tsv`, written by
`scripts/10_cdei_readers.py`, which takes about 7 s and 259 MB of memory on our laptop, and the
figure is `figures/figure6_cdei_readers.png`.

| test | observed | expected by chance | P | P after Holm |
| --- | --- | --- | --- | --- |
| H1, readers unchanged | 0.00 species differ at a reader | 28.95 | 0.0029 | 0.0029 |
| H2, CDEI changes at its centre | 23 of 23 genera | 12.7 | 0.0001 | 0.0004 |
| H3, CDEI composition follows the tree | 0.090 between sister species, 45 pairs | 0.316 | 0.0001 | 0.0004 |
| H4, the CCG core is held | 23 of 24 genera | 11.2 | 0.0001 | 0.0004 |

P values of 0.0001 are the smallest that 10,000 draws can give.

H1. His227, Glu231, Arg234 and Arg235 are the same in all 132 atlas species with a Cbf1, while
the other resolved positions differ in a median of 16.5 species. The test is weaker than its P
value suggests. Of the 116 resolved positions, 28 are invariant, among them the whole stretch
from 226 to 235, so the readers sit in an unchanging part of the basic region, but they are not
singled out within it.

H2. Averaged over the 23 genera, the two central E-box positions carry 1.00 bits of entropy and
the four outer ones 0.11, and the smallest gap in any genus is 0.48 bits. This follows to a
large extent from the three cores seen before the plan, which differ from each other only at the
centre. What the test adds is that it holds in every genus and is not carried by a few.

H3. Over the 130 species with an annotated CDEI, sister species differ in their share of CACGTG
by 0.090, against 0.316 for random pairs. Any trait passed down a tree would show this, so the
test says that a species' mix of E-boxes belongs to its lineage and is not noise among its
centromeres, of which the atlas annotates 6 to 19 per species. It does not say why lineages
differ.

H4. Averaged over the 24 genera, the CCG core carries 0.13 bits of entropy and its six
neighbours 0.74. The exception is Huiozyma, where the core carries 1.58 bits and the flanks
1.18. Only 2 of its 26 centromeres have CCG at positions 13 to 15, and the other 24 have no CCG
anywhere in CDEIII, while the left half of the element is kept: the commonest sequence starts
TGTTTATG, against TGTTTTTG in Saccharomyces.

Taken together, the residues of Cbf1 that read the E-box have not changed in any of these
species, and the E-box has changed under them at the two central bases, the ones Arg235
touches. The share of CACGTG per genus runs from 0.00 in Cylindricascospora and 0.01 in
Monosporozyma and Nakaseomyces to 0.75 in Kluyveromyces. This is the pattern Henikoff et al.
(2001) describe, fast centromeric DNA on conserved machinery, here at the level of single
contacts.

One sentence of the literature section above says more than its source. Wilmen et al. (1994)
do not show that CACGTG binds Cbf1 best. Their abstract says that in CEN6 the CACGTG core
matters most for Cbf1 binding in vitro and for centromere function, and that binding in vitro
does not always match function in vivo. The full text was not available to check how CACATG
compares, so nothing here says how well Cbf1 binds the centromeres of genera with little
CACGTG. The Huiozyma CDEIII without its CCG
recalls Naumovozyma castellii, whose point centromere elements have different sequences from
those of other species and are still bound by the CBF3 orthologue (Kobayashi et al. 2015, Curr
Biol 25:2026-2033, doi:10.1016/j.cub.2015.06.023). Naumovozyma is not in the atlas.

### Seen after the tests, and not tested

Two things were noticed while the results were checked. Both came from looking at the data
after the tests, so they are leads for new data, not results.

- CATGTG is the reverse complement of CACATG. The 1,092 CDEI with one of the three cores carry
  either the palindrome CACGTG or one asymmetric site, CACATG, in one of two orientations; the
  other 385 carry another core. The consensus CACRTG of Niedenthal et al. (1991) fits only one
  of the two orientations. The share of the other orientation, CATGTG, is 0.01 or less in
  Henningerozyma, Oligophagozyma and Saccharomyces, and 0.42 in Huiozyma and 0.44 in
  Nakaseomyces, as a genus mean (`results/cdei_shares.tsv`).
- Cep3 carries lysine at both 20 and 36, two of the residues whose side chains touch CDEIII
  bases, in 12 species, and arginine at both in 104. The mean share of centromeres with CCG at
  13 to 15 is 0.72 in the first group, from 0.00 to 1.00, and 0.97 in the second. The 12 are
  two Huiozyma, three Grigorovia, four Arxiozyma and three Vanderwaltozyma, and the
  Vanderwaltozyma species keep their CCG in every centromere. Four related genera are not
  independent, and an arginine to lysine change keeps the charge, so this is a lead at most.

Neither changes the four tests, and neither is connected here to the CDEII transitions of the
benchmark.

### What this does not show

Everything here is descriptive. No binding was measured, and the entropies pool the species of
a genus, so they mix change within a species with change between species. H1 and H4 put numbers
on patterns seen before the plan was written, and H2 follows largely from them. Nothing links
the drift of CDEI or CDEIII to the CDEII length transitions the benchmark tried to predict.
