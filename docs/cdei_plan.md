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
