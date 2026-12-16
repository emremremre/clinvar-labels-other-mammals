# Preregistration: when a human "disease" amino acid is the normal residue in other mammals, is the disease label wrong? A follow-up of ClinVar labels with an independent laboratory test

Author: Emre Öktem, independent researcher, Bursa, Türkiye.
Document written on 15 December 2026, before the follow-up labels or laboratory scores of any study variant were compared with the animal sequences. The registration date is the date this document was made public.

## 1. Background and purpose

ClinVar collects the opinions of laboratories on whether a genetic variant causes disease. Some missense variants labelled pathogenic in people change the protein to a residue that is the normal residue of another mammal. Two explanations make different predictions.

- **Compensation.** The residue is harmful in the human protein, and the other species carries further changes that offset the harm [1, 2]. The human label is right. It should survive, and a laboratory test of the human protein should show damage.
- **Mislabelling.** The residue is tolerated in people too. The label should be withdrawn or disputed more often as evidence grows, and a laboratory test should more often give a normal result.

The two can be hard to separate. Compensated disease variants are on average milder in their likely structural effects than other disease variants [9]. Somewhat less damage in the laboratory is therefore expected even if every label is right. For this reason the study also counts results in the normal range (section 6).

Earlier work compared labels and animal sequences at one point in time. Variants that are common in primates are mostly benign in people [3, 4], and a share of human disease residues is found as the normal residue in other species [1, 2]. Variants that cause disease in domestic animals are often pathogenic in people [5]. Our searches in Europe PMC and on the web (14–15 December 2026, `literature_search.md`) found no study that followed variants already labelled pathogenic to see whether their later label depends on animal sequences. Absence from our searches is not proof that no such study exists.

One problem makes labels alone insufficient. Computer predictors use conservation between species, and these predictors influence ClinVar labels [6]. A label could be withdrawn because a predictor, or a reader, noticed the animal residue, and not because the variant proved harmless. This study therefore has a second main test that does not use labels as the outcome: scores from published large-scale laboratory experiments on human proteins.

## 2. Hypotheses

- **H1 (labels).** Among missense variants labelled pathogenic or likely pathogenic at baseline, those whose disease residue is the normal residue in at least two other placental species have their label weakened more often by December 2025 (odds ratio above 1).
- **H3 (laboratory).** Among such variants that were measured in the laboratory, those whose disease residue is normal in at least two other placental species damage the human protein less (difference above 0). As an anchor, the share of variants with a score in the normal range is compared in the same way.
- **H2 (distance, secondary).** The association in H1 is stronger when the residue is normal in a primate than when it is normal only in more distant mammals.

Tests are two-sided. The smallest effects of interest are an odds ratio of 1.5 for H1 and 0.5 standard deviations (SD) for H3. Both were chosen as the smallest differences that could matter when a label is reviewed. They are not derived from earlier estimates.

## 3. Data

| Data | Version and source | Use |
|---|---|---|
| ClinVar summary, January 2018 | `variant_summary_2018-01.txt.gz`, NCBI | baseline labels, cohort 1 |
| ClinVar summary, December 2020 | `variant_summary_2020-12.txt.gz`, NCBI | baseline labels, cohort 2 |
| ClinVar VCF, 21 December 2025 | `clinvar_20251221.vcf.gz`, NCBI | follow-up labels, five years after the baseline of cohort 2. **Not downloaded before registration** |
| TOGA multiple codon alignments | human reference, Senckenberg [7] | normal residues of placental mammals |
| MaveDB score sets [8] | API, sets listed in `mavedb_sets.csv` | laboratory scores |
| Ensembl VEP service | December 2026 | AlphaMissense, REVEL, gnomAD frequency, splice region (secondary models only) |
| Gene2Phenotype; ClinGen dosage sensitivity | 28 November 2026; 14 December 2026 | disease mechanism of a gene |

**Cohorts.** The unit is a single-nucleotide missense variant with an unambiguous protein change on an NM transcript. Records of purely somatic (tumour) origin are left out.

- Cohort 1: pathogenic, likely pathogenic or pathogenic/likely pathogenic in January 2018.
- Cohort 2: the same labels in December 2020, but not in January 2018.

Genes are limited to those with at least one such missense variant in January 2018 and a TOGA alignment. This limit was set to keep the download small. It leaves out 968 of 26,207 variants of cohort 1 and 1,886 of 13,356 of cohort 2.

**Animal residues.** For each gene, the alignment holds the human reference and the orthologues of other mammals. An assembly is used only if it has exactly one orthologous sequence. ClinVar positions are matched to the alignment by comparing the reference residues of all ClinVar missense records of the transcript, whatever their label. A shift in numbering between transcripts is accepted only where at least 90% of the 15 nearest records agree. Variants that fit more than one shift, or whose codon does not match, are left out. A species counts at a site if the five residues on each side are present and at least half of them equal the human residues. Variants need at least 100 such species.

- **Exposed:** the disease residue is the only residue found in at least two placental species.
- **Not exposed:** the disease residue is found in no placental species.
- **Left out of the main analysis:** the disease residue is found in one species, or only together with another residue. One species can reflect a sequencing error or a rare variant in the sequenced animal.

**Follow-up label (H1).** The aggregate label in December 2025 is *weakened* if it is conflicting, uncertain, benign or likely benign, and *kept* if it is pathogenic or likely pathogenic. Variants with another class, or no longer in the file, are left out and counted as weakened in a sensitivity analysis.

**Laboratory score (H3).** Score sets were chosen from their descriptions, without seeing scores (`mavedb_select.py`). The rules are:

- one human protein-coding target in our gene list, and at least 200 variants
- a recorded loss-of-function mechanism for the gene: "loss of function" in Gene2Phenotype (moderate evidence or better), or sufficient evidence of haploinsufficiency or a recessive phenotype in ClinGen. In other genes a variant can cause disease without lowering the function of the protein
- no activation, aggregation, toxicity or drug-resistance assay, and no imputed, calibrated (for example, converted to clinical evidence points), regulatory, splicing or base-editing data
- if a study provides combined scores, only the combined set.

243 sets passed these rules. The 596 excluded sets of genes in our list are listed with the reason in `mavedb_excluded.csv`.

The damaging direction of each set is fixed in `mavedb_sets.csv`. It comes from nonsense and synonymous variants, or, where these are missing, from the correlation between score and BLOSUM62 similarity. Sets with no clear direction are excluded. Two scores are used:

- *damage score:* the percentile among the missense variants of the set, from 0 (most damaging) to 1 (least damaging)
- *normal range:* yes if the score is at or above the 10th percentile of the synonymous variants of the set. This needs at least 10 synonymous variants.

Both are averaged over the sets of a study, then over studies.

## 4. What was done with these data before registration

- Labels of January 2018 and December 2020 were read to build the cohorts.
- The follow-up labels of **December 2024** were read as totals only, by cohort, in an earlier version of the cohorts (27,226 and 13,439 variants, somatic records included). Cohort 1: 77.2% kept, 11.0% conflicting, 7.0% uncertain, 0.5% benign, 4.4% other or removed. Cohort 2: 85.3%, 10.1%, 3.5%, 0.2% and 0.9%. They were never split by any variable other than cohort. The file was then deleted.
- The December 2025 file was not downloaded. Newer ClinVar files exist and were not opened.
- The animal side was computed for both cohorts and for 10,743 variants labelled benign or likely benign in January 2018, as a check of the method. The disease residue is normal in at least two species for 51.8% of the benign variants, 2.6% of cohort 1 and 2.0% of cohort 2. This difference is expected from earlier work and is not a test of H1 or H3.
- Baseline review status was compared between exposed and unexposed variants (section 10).
- For the laboratory sets, a program removed all study variants from each file before it computed the direction of the set. It saved which study variants were measured, but not their scores. The score files are stored on disk, because the server allows few requests. Their SHA-256 values are fixed in `mavedb_sets.csv`. No score of a study variant was displayed or summarized. An earlier version of the set list was processed in part in the same way and discarded.
- When candidate questions were compared, the number of variants measured in the ProteinGym collection was counted. Its scores were not read and it is not used here.
- The Ensembl service returns present-day ClinVar labels together with the requested fields. The program discards them; they were not displayed or saved. Predictor scores were not compared with animal residues or labels.
- The analysis program was run in full on made-up outcomes (`dry_run_output.txt`), and simulations used the real variants, exposures and covariates with made-up outcomes.
- A second AI agent reviewed the first draft of the plan and the code. It led to the following changes, all made before registration: adjustment for all variable species instead of third residues only, the normal-range anchor, the mechanism rule for genes, removal of somatic records and ambiguous positions, and a more careful variance for H3. The gene weights of H3 were added later, after simulations with made-up scores showed that the result would otherwise depend on one gene.
- The author and the AI assistant know the published results cited here. The assistant ranked 36 candidate questions with a rule fixed before the candidates were written. The author chose this one from the first three.

## 5. Sample

| | Cohort 1 (January 2018) | Cohort 2 (added by December 2020) |
|---|---|---|
| pathogenic or likely pathogenic missense variants | 26,207 | 13,356 |
| in a gene with a downloaded alignment | 25,239 | 11,470 |
| position confirmed in the alignment | 23,800 | 10,991 |
| at least 100 species at the site | 23,659 | 10,913 |
| disease residue in one species or mixed (left out) | 543 | 198 |
| **main analysis** | **23,116** | **10,715** |
| of these, exposed | 625 | 217 |
| exposed, residue normal in a primate | 198 | 64 |
| genes | 2,655 | 1,560 |
| genes with an exposed variant | 391 | 156 |

Variants that are no longer in ClinVar in December 2025, and genes in which all labels have the same fate, will not contribute to H1.

**Laboratory part.** 217 of the 243 sets passed the quality control. They measured 2,892 variants of the main analysis in 69 genes with at least two measured variants. Of these, 51 are exposed, in 16 genes with both groups. The low-density lipoprotein receptor gene (*LDLR*) holds 23 of the 51. The normal range can be judged for 2,180 variants, 38 of them exposed, in 27 genes.

## 6. Main analyses

**H1.** Both cohorts are analysed together. Strata are gene × cohort, so variants are compared only within the same gene and cohort. The estimate is the extended Mantel–Haenszel odds ratio with covariates (Liang's method): all pairs of a weakened and a kept variant in a stratum, weighted by 1 divided by the stratum size. The variance is clustered on gene.

Covariates, chosen before any association was seen:

- number of species with any residue other than the human one: 0, 1, 2–4, 5–19, 20–99, 100 or more, and its logarithm. This compares exposed variants with variants at sites that vary as much, but to other residues
- BLOSUM62 similarity between the human and the disease residue
- CpG transition (a frequent type of mutation)
- baseline review status (0, 1, or 2 and more stars) combined with the year of the last evaluation at baseline (missing, up to 2012, 2013–2016, 2017 or later), 12 categories
- log2 of the number of submitters at baseline

**H3.** Linear regression of the damage score on exposure with gene fixed effects and the first three covariates. Genes need at least two measured variants. Each protein change counts once. The difference is divided by the residual within-gene SD. Because one gene holds almost half of the exposed variants, genes are weighted by 1/(1 + 0.4² × n₁n₀/(n₁ + n₀)), where n₁ and n₀ are the numbers of exposed and unexposed variants. This is the usual random-effects weight for an assumed SD of 0.4 between genes in the true difference. It lowers the share of *LDLR* in the information from 43% to 19%. The variance comes from leaving out one gene at a time. The degrees of freedom of the t distribution are the effective number of genes minus 1, (Σa)²/Σa² − 1, where a is the share of a gene in the information on exposure.

**Anchor of H3.** The same model with normal range (yes or no) as the outcome.

**H2.** The H1 model with two exposure terms, normal in a primate and normal only outside primates. The ratio of the two odds ratios is reported.

## 7. Decision rule

Each main test gets one result, the first that applies:

1. **HIGHER:** the 95% confidence interval (CI) lies above no difference.
2. **LOWER:** the 95% CI lies below no difference.
3. **EFFECT OF INTEREST EXCLUDED:** the upper limit of the 90% CI is below the smallest effect of interest.
4. **INCONCLUSIVE.**

| H1 (labels) | H3 (laboratory) | Reading |
|---|---|---|
| higher | higher, and normal-range scores more frequent (90% CI above 0) | supports mislabelling of a part of the records |
| higher | higher, without the above | weaker labels and less damage, compatible with mislabelling or with milder true disease variants |
| higher | effect of interest excluded | labelling practice: labels fall more often, but the laboratory does not find clearly less damage |
| higher | inconclusive | labels fall more often, cause not resolved |
| not higher | higher | less damage in the laboratory, not reflected in the labels |
| effect of interest excluded | effect of interest excluded | against mislabelling: an animal that carries the residue is not a sign of a wrong label |
| any other pattern | | no single conclusion |

A "lower" result for H1 is not read as evidence that labels are more stable (section 8). The main claim, mislabelling, requires all three conditions, so no correction for several tests is needed. Holm-corrected p values for H1 and H3 are printed next to the result, and a claim that rests on one test only will cite the corrected value.

## 8. Error rates and power

`simulation_output.txt` gives error rates and power from 600 made-up data sets per scenario. They use the real variants, genes, exposures, covariates and measured variants; only the outcomes are made up. The overall rate of weakened labels is set to 18.4% in cohort 1 and 13.9% in cohort 2, the totals read from the December 2024 file. Risk of weakening rises with the variability of the site. Three worlds are simulated:

- *standard:* risk follows all variable species, with moderate variation between genes and between batches of records
- *harder:* stronger effect of site variability, more variation between genes and batches, and an exposure effect that varies between genes
- *third residues only:* risk follows only species with a third residue. In this world the disease residue itself carries no information on the site.

Laboratory scores are made up on a latent scale with the same structure. Mislabelling is simulated in two ways: a uniform shift of all exposed variants (which can also describe milder true disease variants), or a share of exposed variants that behave like harmless ones.

| Scenario (true values) | Standard | Harder | Third residues only |
|---|---|---|---|
| no effect: H1 falsely higher | 2.3% | 2.3% | 0.0% |
| no effect: H1 falsely lower | 3.0% | 2.0% | 41% |
| no effect: H3 falsely higher | 1.3% | 1.5% | 0.2% |
| no effect: H1 effect of interest excluded | 95% | 93% | 58% |
| no effect: H3 effect of interest excluded | 78% | 63% | 85% |
| no effect: reading "against mislabelling" | 74% | 59% | 51% |
| no effect: reading "supports mislabelling" | 0.0% | 0.0% | 0.0% |
| OR 1.5: H1 higher | 97% | 87–90% | 47–48% |
| shift 0.5 SD: H3 higher | 67% | 52% | 37% |
| OR 1.5 and shift 0.5 SD (milder variants): reading "supports mislabelling" | 20% | 20% | 4% |
| 30% of exposed harmless (OR 1.75): reading "supports mislabelling" | 48% | 35% | 36% |
| 50% of exposed harmless (OR 2.5): reading "supports mislabelling" | 94% | 79% | 91% |
| OR 1.5, no laboratory difference: reading "labelling practice" | 73% | 53% | 39% |

What this means:

- The rates of false "higher" results are at or below the nominal 2.5% in all three worlds.
- H1 has high power for an odds ratio of 1.5 if the risk follows the overall variability of the site. If it follows only third residues, the main model is biased downwards: with no true effect it found "lower" in 41% of runs. A "lower" result for H1 is therefore not read as evidence that such labels are more stable. It falls under "no single conclusion".
- H3 rests on 51 exposed variants and has moderate power for 0.5 SD.
- The reading "supports mislabelling" did not occur without a true effect. It is likely if at least half of the exposed variants are harmless and uncertain if fewer are. It also occurred in 20% of runs in which all exposed variants were only milder. This reading must therefore be stated with this limit.
- The evidence model of section 9 (third residues only) found H1 "higher" in 54% of runs with no true effect in the standard world. It is a secondary analysis for this reason.

## 9. Secondary and sensitivity analyses

None of these changes the decision in section 7.

For H1:

- each cohort alone
- evidence model: adjusted for the number of species with a third residue (neither human nor disease residue) instead of all variable species. It also counts the disease residue itself as evidence that the site is tolerant. If it is higher and the main model is not, variability of the site explains the finding
- no covariates
- adding gnomAD frequency; adding gnomAD frequency with AlphaMissense; adding gnomAD frequency with REVEL. These ask whether the animal residue adds information beyond what laboratories can already look up
- without splice-region variants
- sites with another residue in at least two species
- exposure defined as at least one species, as at least five species, and as at least two mammalian orders
- baseline review status of at least one star
- removed records and other classes counted as weakened
- strict outcome: uncertain or benign, with conflicting labels left out
- without the five genes with most variants

For H3:

- evidence model, as above
- no covariates
- no gene weights
- without the gene with most exposed variants
- cohort 1 only. After 2018 laboratory scores were increasingly used to assign labels, so cohort 1 is less affected by that
- genes whose only known disease mechanism is loss of function
- sites with another residue in at least two species
- share of exposed and unexposed variants in the normal range, in genes with an exposed variant (descriptive)

## 10. Known limitations

- **Labels are opinions.** A weakened label is not proof that a variant is harmless. "Conflicting" can arise from one dissenting laboratory.
- **Baseline evidence differs.** Exposed variants had weaker support at baseline: 56% have no review star, against 39% of the others, and 11% have no evaluation date, against 6%. Within gene and cohort the odds ratio for no star is 1.21 (95% CI 0.98–1.50). Weakly supported labels can be expected to fall more often. If adjustment is incomplete, H1 is biased towards "higher".
- **Circularity.** Predictors use conservation and influence labels. The models with AlphaMissense and REVEL address this in part; H3 does not use labels as the outcome, but its variants were chosen by label, and some labels given after 2018 used laboratory scores.
- **Few genes carry H3.** Exposed and measured variants are concentrated in a few genes (section 5). The result of H3 will not represent all disease genes.
- **Assays measure one function.** A protein can pass a laboratory test and still cause disease by another route, such as splicing.
- **Draft genomes.** Errors in alignments and assemblies can create false exposures. Requiring two species reduces this, but two related species are not independent.
- **Distant relatives share history.** The count of species is not a count of independent evolutionary events. The analysis with two or more orders addresses this in part.
- **Not medical advice.** The results describe groups of variants. They must not be used to reinterpret a single person's test. `exposure.csv` shows which residues occur in other animals; it is not a list of harmless variants, and no such list will be published.

## 11. Deviations, reporting and code

- Any change made after registration will be reported as a deviation, with its reason.
- The result will be reported whatever its direction.
- The program `g01/kod/analyse_g01.py` reads follow-up labels and laboratory scores only in its `real` mode. This mode refuses to run unless this file, the code and the design files match their SHA-256 values (`PREREGISTRATION.sha256`, `CODE_SHA256.txt`) and the public registration link is recorded in `REGISTERED.txt`.
- The main estimator was checked on made-up outcomes against conditional maximum likelihood and a gene block jackknife (`estimator_check.txt`). The reading of laboratory scores was checked on 1,500 variants outside the study cohorts, and the reading of labels on the baseline file of December 2020.

## 12. Use of artificial intelligence

The author commissioned the study and chose this question from three proposals. An AI assistant (Claude, Anthropic) proposed and scored the candidate questions, searched the literature, designed the analysis, wrote the code, ran the simulations and drafted this document. A separate instance of the assistant reviewed the plan. The author registers the plan and takes responsibility for the study.

## References

1. Jordan DM, et al. Nature 2015;524:225–9. doi:10.1038/nature14497.
2. Xu J, Zhang J. Mol Biol Evol 2014;31:1787–92. doi:10.1093/molbev/msu130.
3. Sundaram L, et al. Nat Genet 2018;50:1161–70. doi:10.1038/s41588-018-0167-z.
4. Gao H, et al. Science 2023;380:eabn8153. doi:10.1126/science.abn8197.
5. Haque B, et al. J Med Genet 2024;61:817–21. doi:10.1136/jmg-2023-109760.
6. Tao M, Marsh JA. bioRxiv 2026. doi:10.64898/2026.10.24.761512.
7. Kirilenko BM, et al. Science 2023;380:eabn3107. doi:10.1126/science.abn3107.
8. MaveDB, https://www.mavedb.org.
9. Barešić A, et al. J Mol Biol 2010;396:19–30. doi:10.1016/j.jmb.2009.11.002.
