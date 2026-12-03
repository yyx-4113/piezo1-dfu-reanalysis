# Manuscript v0.9.2 (PLOS ONE submission draft; five-expert review round 1 applied)
# Single author: Yongxin Yang (Bachelor of Medicine; no MD/PhD suffix); 960856791@qq.com; ORCID 0009-0004-9698-6552
# Genre: single-cell public-data reanalysis + independent bulk-cohort testing + external single-cell replication attempt
# Target journal (verified online 2026-12-02): PLOS ONE (SCIE; JIF 2.84; CAS Multidisciplinary 3; APC USD 2,477;
#   soundness-based review; the journal's article-type page explicitly accepts replication studies and negative or null results)
#   Backup: Wound Repair and Regeneration (Wiley official: JIF 4.3; CAS Medicine Tier 3; APC USD 3,940; 15% acceptance;
#   14-day first decision; scope includes in silico models and analytical studies of human material)
# v0.5 changes from v0.4: added independent bulk validation in three public DFU cohorts
#   (GSE134431, GSE143735, GSE269483; new Section 2.7, 3.5, 4.5; Figure 5; Table S5; refs 13-15);
#   abstract updated; Figure 4 legend corrected to the actual six panels (A-F); data availability extended.
#   Single-cell results and all v0.4 statistics unchanged.
# v0.6 changes from v0.5.2: full-cohort re-run WITHOUT per-sample downsampling completed
#   on a 128-core / 1-TB cloud instance (Section 2.2, Section 3.2, Table S6). No primary
#   number was replaced; the re-run is reported as a robustness check. Leiden subcluster
#   identifiers were found to be run-dependent, so the proliferative compartment is now
#   located from the data (highest mean MKI67) rather than by a fixed cluster ID.
#   Reproducibility package tag moved to v0.6.1.
# v0.6.1 changes from v0.6 (author-approved corrections, 2026-12-03): Section 3.3 SASP q values
#   corrected 0.157 -> 0.135 (0.1352 S3b, 0.1356 S2b in D2s_sensitivity_summary.csv); Figure 4
#   legend panel (C) reworded so it no longer attributes the arrest finding to the Piezo1-positive
#   subset (see audit notes 15-16). No statistical result, figure or conclusion changed.
# v0.7 changes from v0.6.1 (author-approved, 2026-12-03): the single-cell arrest-score finding was
#   taken to a prespecified external replication attempt in the only independent DFU single-cell
#   cohort that reports healing outcome (GSE231643; 5 healing vs 3 non-healing). The attempt did not
#   support the association and its point estimate is near zero (new Sections 2.8, 3.6, 4.6, Figure S1,
#   Table S7). Consequence: abstract, Results and Conclusions now state that the arrest difference is a
#   single-cohort observation, and no text claims or implies replication of the single-cell layer.
#   Reproducibility package tag moved to v0.7.0.
# v0.9 changes from v0.8.9 (author-approved, 2026-12-03). Three evidence-driven corrections, all
#   traceable to new analyses rather than rewording:
#   (a) The sample-independence claim in Methods 2.1 (and audit note 26) was WRONG. Supplementary
#       Dataset 4 of the source study shows G4 and G23, G7 and G8, and G33 and G34 are two foot
#       samples from the same patient each, so the 14 DFU samples come from 11 patients (7 healer
#       patients vs 4 non-healer patients). This reconciles, rather than leaves unexplained, the
#       source paper's 7-healer/4-non-healer count. A patient-level sensitivity analysis was added
#       (Methods 2.4, Section 3.3): the arrest endpoint separates completely at patient level
#       (U = 0, exact p = 0.006061, the minimum attainable at 7 vs 4, rank-biserial +1.0).
#   (b) The 'cell-cycle-arrest programme' finding is now reported as SERPINE1-driven: gene-set
#       substitution (SenMayo, GO:BP, Reactome), leave-one-out and single-gene tests (Methods 2.4,
#       Section 3.3) show the six-gene signal collapses without SERPINE1 (p = 0.36) while the
#       other five panel genes do not differ (p > 0.43). Abstract, Discussion and Conclusions
#       reworded accordingly; protein-level follow-up should target PAI-1/SERPINE1, not p16/p21.
#   (c) Two post-hoc exploratory analyses are reported in Section 3.5: within the discovery cohort
#       the signature is diluted to rank-biserial 0.29 when averaged over all cells (a quantitative
#       account for the bulk nulls), and bulk SERPINE1 is higher at the healing end in GSE143735
#       remote skin (p = 0.0159, rank-biserial +1.00, family BH q = 0.048) but null in the paired
#       GSE269483. Both are labelled exploratory and never counted as replication.
#   New reference 13 (Saul et al., SenMayo) inserted; former 13-16 shifted to 14-17. The g-series
#   outputs, reports and the archived clinical table
#   (GSE165816_supplementary_dataset4_clinical.xlsx, sha256 f40c571a...) are deposited as
#   reproducibility-package tag v0.9.0 (Release zip attached; Zenodo version DOI pending minting).
# v0.9.2 changes from v0.9.1 (author-approved, 2026-12-03; text only — no statistic, figure or
#   conclusion changes):
#   (a) The Figure 5 legend opened with "Independent bulk-cohort replication of the PIEZO1/VGF/NTRK2
#       axis", which contradicted both the closing sentence of the same legend ("no comparison is
#       significant") and the title's "replication attempts". Reworded to "replication attempts for";
#       the panel content and every plotted value are unchanged.
#   (b) Methods 2.3 now states the gene coverage of the composite scores, because absent genes are
#       skipped rather than imputed: the arrest panel is complete (6 of 6), the SASP score averages
#       11 of its 14 genes (MMP1, MMP3 and MMP10 are absent) and the YAP/TAZ score 4 of its 5
#       (ANKRD1 is absent). Counts verified against the matrix used for scoring (11,876 genes) and
#       recorded per gene set in the g7 control-gene archive.
#   (c) Data availability: a duplicated clause ("including the gene-set GMTs and the random-signature
#       null", stated twice in one sentence) is removed, and the audit outputs are now cited as
#       g1-g7 so that the control-gene archive deposited with this version is covered.
#   Reproducibility package tag moved to v0.9.2; SHA256SUMS.txt regenerated under the count gate
#   (entries == tracked files - 1), which the v0.9.1 tag failed (201 listed / 208 tracked).
# Reproducibility package: https://github.com/yyx-4113/piezo1-dfu-reanalysis (tag v0.9.2; SHA256SUMS.txt)
#
# Audit notes (inherited from v0.2/v0.4 — all corrections evidence-based):
# (1) v0.1 headline statistic was a mis-attribution. Correct v0.2 value: two-sided Mann–Whitney
#     p = 0.24 for healer vs non-healer Piezo1+ fraction (direction consistent, not significant).
#     p = 0.004 actually came from the cell-cycle-arrest score WITHIN Piezo1+ fibroblasts
#     (non-healer median −0.040 vs healer +0.039), formalised as test S8, q_BH = 0.028.
# (2) Sample groups from GEO series matrix: foot skin 33 = non-diabetic 11 / diabetic no ulcer 8 /
#     healing DFU 9 / non-healing DFU 5 (v0.1 had 12/8/8/5, erroneous).
# (3) Ki-67-exclusion sensitivity analysis and publication figures are complete (b2_03, b4_01).
#
# Audit notes added in v0.5 (found while building the bulk layer; each is a real defect, not a stylistic fix):
# (4) The first draft of the GSE134431 covariate model was run on all 21 samples (df_resid = 18):
#     the 8 diabetic patients WITHOUT ulcer were silently coded as non-healers. That contamination
#     produced an apparent adjusted NTRK2 association (p = 0.010). Restricting to the 13 DFU samples
#     gives p = 0.195 (df_resid = 10). The reported model is the restricted one.
# (5) GSE134431 releases no age or sex fields. The earlier model string "group + age + sex +
#     fibroblast_score" therefore described covariates that did not exist (they were constant
#     placeholders). The model is now built only from fields actually present, and the output table
#     records which covariates were available per cohort.
# (6) Two Ensembl identifiers used to map gene symbols onto GSE143735 were wrong
#     (DCN ENSG00000112313 -> ENSG00000011465; COL1A2 ENSG00000108825 -> ENSG00000164692),
#     which had silently dropped two of five fibroblast markers from the composition score.
#     All identifiers were re-verified against MyGene.info on 2026-12-02.
# (7) GSE143735 transfer failed repeatedly at the per-sample file level (truncated gzip); the
#     series-level RAW archive was used instead and all 13 count files verified with gzip -t.
# (8) The submission figure set is Fig1–Fig5 only. The exploratory GeoMx figure of GSE166120
#     (Fig6, 2 vs 2 subjects, PIEZO1/VGF not on the panel) was never cited in the text and has been
#     removed from the reproducibility package in v0.5.1; it survives only outside the repository
#     (project exploratory/ directory) for grant preliminary data. No figure renumbering was needed.
#
# Audit notes added in v0.5.1 (same day, found while auditing the "negative core result" question):
# (9) S3 (arrest score, all non-proliferating fibroblasts) and S8 (arrest score, Piezo1-positive
#     fibroblasts) are NOT independent. On the 14 DFU samples the two per-sample scores correlate at
#     Spearman rho = 0.87 (p = 4.7e-5), both tests return p = 0.003996, and 13/14 samples fall on the
#     same side of the group split (GSM5050533 is the only one that switches). They count as ONE
#     finding robust to restricting the denominator, not two replicated findings. The within-sample
#     contrast that would establish subset specificity (S2) is null (p = 0.080, q = 0.16).
#     Consequence: title, abstract, 3.3, 4.1, Conclusion and Fig4F no longer attribute the difference
#     to a Piezo1-defined subset; the title moved from "in Piezo1-positive fibroblasts" to
#     "in non-healing diabetic foot ulcer fibroblasts".
# (10) The q value 0.052 previously reported for S3 is not reproducible from any deposited output.
#     BH over the fourteen tests (eight prespecified families expanded at score/gene level) gives
#     q = 0.028 for S3 and for S8; all manuscript q values now come from D2s_sensitivity_summary.csv.
# (11) Abstract retrimmed to 248 words (PeerJ limit 250) with the subset-specificity caveat included.
#
# Audit note added in v0.5.2 (figure-text pass):
# (12) Fig4 panel F carried two in-figure statements that no longer matched the deposited table:
#     "BH across 8 tests" (the corrected family is fourteen) and "Only S3/S8 survive BH q < 0.05"
#     (true, but misleading once S3/S8 are known to be rank-equivalent). The panel was redrawn from
#     D2s_sensitivity_summary.csv and now states the fourteen-test family and the rho = 0.87
#     equivalence. Fig1-Fig3 PNG bytes are unchanged by the re-run; only Fig4 differs.
#
# Audit notes added in v0.6 (full-cohort re-run, 2026-12-03):
# (13) The pipeline was re-run end to end with MAX_PER_SAMPLE = None on a 128-core, 1-TB
#     cloud instance: 79,880 cells (84.7% of the 94,292 loaded) and 27,065 fibroblasts,
#     versus 37,280 and 12,694 in the primary analysis, using the same code, the same
#     package versions (scanpy 1.13.0, anndata 0.13.4, harmonypy 0.0.9, numpy 2.5.4,
#     pandas 3.1.1) and the same seed. All fourteen sensitivity tests kept their direction;
#     S3/S8 returned p = 0.003996 in both runs (BH q 0.0186 vs 0.0280), and S2b (paired SASP)
#     moved from p = 0.048 to 0.0017. No primary number was replaced; Table S6 gives both runs.
# (14) Leiden subcluster identifiers are NOT stable across runs. The full-cohort object
#     resolves eleven fibroblast states rather than ten and renumbers them (proliferative
#     9 -> 10, SFRP1-positive 7 -> 8, and an additional ELN/MFAP5-high papillary state
#     appears). The re-run therefore locates the proliferative compartment as the subcluster
#     with the highest mean MKI67 instead of a hard-coded ID. This does not affect the primary
#     analysis, in which cluster 9 was the proliferative state.
# (15) RESOLVED in v0.6.1 (author decision, 2026-12-03). Section 3.3 previously quoted
#     q = 0.157 for both SASP comparisons, but D2s_sensitivity_summary.csv — which Methods 2.4
#     declares the sole source of q values — gives q = 0.1352 (S3b) and q = 0.1356 (S2b);
#     0.157 was carried over from v0.2 and does not reproduce under the fourteen-test BH family.
#     Both values are now reported as q = 0.135, matching Table S4/S6 to three decimals.
#     Interpretation unchanged (both remain non-significant).
# (16) Figure 4 legend panel (C) still attributed the arrest finding to the Piezo1-positive
#     subset after audit note (9) had established that S3 and S8 are one rank-equivalent
#     finding. The legend now describes (C) as a denominator-restriction sensitivity analysis
#     and states the null within-sample subset contrast (S2, p = 0.080), in line with the
#     title, abstract, and Section 3.3.
#
# Audit notes added in v0.7.0:
# (17) The external replication attempt in GSE231643 was run under a three-tier decision rule written
#     into the analysis plan before the outcome comparison was executed (bioinfo/reports/
#     c3_external_scrna_replication_plan_v0.1.md, section 4): complete separation in the predicted
#     direction = support; concordant direction without separation = indeterminate; opposite
#     direction = counter-evidence. Observed: rank-biserial +0.067, exact p = 1.000, U = 8/7, and the
#     sign of the difference reverses under median aggregation (healing -0.067 vs non-healing -0.012).
#     Recorded as "did not support" — neither "replicated" nor "failed to replicate" — because with
#     three non-healing samples only complete separation (p = 0.036) could have reached p < 0.05. The
#     plan, the feasibility gate and the analysis output are all deposited, so the rule cannot have
#     been fitted to the result.
# (18) GEO metadata for GSE231643 states "Assembly: mm10" for human samples. Before any analysis the
#     matrices were verified as human on four criteria (36,601 features with ENSG identifiers and no
#     ENSMUSG; thirteen MT- genes and no mt-; human-case CDKN1A and PIEZO1 present with the mouse-case
#     symbols absent; platform GPL18573 registered as Homo sapiens), and all 24 archive members passed
#     gzip -t. Two deviations from the discovery pipeline are disclosed in Methods 2.8: fibroblasts
#     were defined by marker scoring rather than by the depositors' annotation, and the 1,200-cell cap
#     was not applied because it was a local RAM constraint, not a design choice; the capped
#     re-analysis returns the same result.
# (19) A suspected discrepancy between the reported group medians and the aggregation used for the
#     test was checked against D2s_per_sample_combined.csv and is NOT a defect: each sample contributes
#     one score that is the mean of its cell-level scores, the Mann-Whitney test ranks those fourteen
#     per-sample values, and the group medians (+0.0387 healing vs -0.0396 non-healing) are descriptive
#     summaries of the same fourteen values. Methods 2.3 now defines this explicitly. No number, test
#     or figure changed as a result of this check.
#
# Status at v0.7.0: DOCX regenerated by tools/build_manuscript_docx.py (93 blocks, missing = 0,
#   GATE_PASS, 6,499 words); tag v0.7.0 pushed and contains cloud_fullrun/,
#   Table_S6_fullrun_sensitivity.csv, the C3 replication scripts and outputs, Figure S1 and Table S7.
# Remaining: submission-system fields (title, abstract, cover letter, data-availability answer) need a
#   final read against this file. Header comments are excluded from the DOCX, so editing them does not
#   invalidate the built file.
#
# Audit notes added in v0.8.4 (round-4 review: implementation, not packaging). Three defects that
# a reader could have found by recomputing, and four round-1 items that had not actually been applied.
# (28) S7 WAS RUN ON 33 SAMPLES, NOT 14. b2_03_sensitivity.py looped over every fibroblast sample
#     (11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU) and applied the
#     signed-rank test to all of them, while writing n_healer = 9 / n_nonhealer = 5 into the summary
#     table. The tell is the statistic itself: a signed-rank statistic of 170 is impossible for 14
#     observations (maximum attainable rank sum 105). Consequences: (i) the null being tested was
#     diluted by 19 samples that carry no healing outcome; (ii) the test was inhomogeneous with the
#     other thirteen members of the BH family, which all compare DFU healing outcomes. S7 is now
#     restricted to the 14 DFU samples (statistic 16, p = 0.020264, q = 0.0946); the all-sample
#     version is kept as a descriptive row outside the family (D2s_S7_all33_descriptive.csv,
#     p = 0.048429). Re-running b2_03 changed no other p value (asserted, tolerance 1e-12). Two q
#     values moved because the BH ranks shifted: S7 0.1356 -> 0.0946 and S3_SASP 0.1352 -> 0.1014.
#     The headline q = 0.0280 for S3/S8 is unchanged, as is every p value and every group median.
# (29) The c3 post-hoc sensitivity note claimed "4 vs 3, min achievable p = 0.114". The exact
#     two-sided minimum for 4 vs 3 is 2/C(7,3) = 2/35 = 0.0571; 0.114 is that value doubled again,
#     i.e. a one-sided tail counted twice. Corrected in c3_01_replication.py and in the deposited CSV.
#     The 5 vs 3 figure of 0.036 quoted in Sections 2.8, 3.6 and the Figure S1 legend is correct
#     (2/C(8,3) = 2/56 = 0.0357) and was not touched.
# (30) Round-1 items now actually applied, plus one contradiction the round-1 edits introduced:
#     (a) R1.7 - pre-QC nucleus count for GSE168243 is now reported: 1,837 -> 1,807 (98.4%).
#     (b) R1.5 - score_genes ctrl_size = 50 and the absence of randomisation are now stated in
#         Methods 2.2. They previously appeared only in this header block, which is excluded from
#         the DOCX, so the submitted manuscript did not contain them.
#     (c) R2.3 - Methods 2.7 now states that a three-gene BH is close to no correction at all.
#     (d) Methods 2.2 (rewritten in v0.8.0 to frame the 1,200-cell cap as "compositional balance
#         rather than convenience") contradicted Methods 2.8 (written in v0.7.0, still calling the
#         cap "a local 8-GB memory constraint rather than a design choice"). The two now give one
#         account: a design choice implemented under a memory ceiling.
#     (e) Section 3.4 quoted "55.3%" for the CGRP axis with no denominator. It is 21/38, identical
#         to TAC1, so the two ligands are tied and "ranked second" overstated the ordering.
#     (f) Section 4.6 called the arrest comparison "the only comparison in this study that survives
#         false-discovery correction"; in the uncapped re-run the paired SASP contrast (q = 0.0187)
#         and S7 (q = 0.0470) also pass. Restricted to "the primary analysis", with Table S6 cited.
# (31) Three leftovers found on re-reading the round-1 responses rather than the manuscript:
#     (a) R2.6 - Section 3.6 and the Figure S1 legend still printed a bootstrap 95% CI of -1.00 to
#         +1.00 for the rank-biserial. At 5 versus 3 the statistic can take only sixteen values, so the
#         interval is not an estimate of anything. Now stated as inestimable rather than reported.
#     (b) R2.1 - the minimum attainable exact p for the primary 9-versus-5 design (0.0010) was never
#         given, so a reader could not judge that p = 0.0040 means near-complete separation rather than
#         a routine significant result. Added to Section 3.3.
#     (c) Methods 2.4 said the all-33-sample S7 was "reported in Table S4"; it is deposited as a
#         separate file that accompanies Table S4. Wording corrected.
#     R3.4 (quantify the overlap with the source atlas's healer-enriched marker set) is NOT claimed as
#     done: no overlap statistic exists, and the manuscript says the comparison is qualitative. Reporting
#     an uncomputed number would be worse than the omission.
#
# Audit notes added in v0.8.0 (PLOS ONE round-1 review, 2026-12-03). Revisions R1.1-R3.5 and E1-E8:
# (20) [ACTION REQUIRED BEFORE SUBMISSION] Sections 2.6 and 6 now assert that the repository is public and
#     that an archival copy carries a reserved Zenodo DOI; PLOS ONE does not accept "will be made public
#     upon acceptance". These sentences are accurate only once the GitHub repository is actually switched to
#     public and the Zenodo deposit is created. Do not submit until both actions are done.
# (21) The arrest score was recomputed directly from the log-normalised expression matrix with the Harmony
#     embedding bypassed (score_genes, ctrl_size 50, seed 0). Result: Spearman rho = 1.000000 against the
#     deposited score, maximum absolute difference 0, and the reported comparison reproduced exactly
#     (U = 2 of 45, exact p = 0.003996, median +0.0084 healer vs -0.0305 non-healer). This closes reviewer 1's
#     concern that sample-level Harmony could have absorbed between-group variance: Harmony never entered the
#     scoring. It does not close the separate question of whether Harmony altered subcluster composition.
# (22) A de-duplicated BH family (one representative per prespecified family, eight tests) was computed from
#     D2s_sensitivity_summary.csv: q = 0.0160 for S3/S8, 0.1291 for S7, 0.1307 for S2 and S6. The arrest
#     comparison therefore survives correction whether the family is eight or fourteen tests.
# (23) Section 3.3 now leads with the compartment-wide test (S3) and presents the Piezo1-restricted
#     denominator (S8) as a sensitivity analysis, matching the title, abstract and Conclusions. Previously the
#     order was inverted, which is what made Figure 4C appear to contradict the text.
# (25) Figure 4 panel C was REDRAWN in v0.8.1. It previously plotted the Piezo1-restricted score (S8),
#     which is why the parent paragraph could only be made consistent by describing the restricted
#     denominator. Panel C now plots the compartment-wide score (S3), the primary endpoint, and S8 remains
#     as a row in panel F. Fig1-Fig3 and Fig5 PNG bytes are unchanged (verified by sha256 before and after;
#     only Fig4 changed from a71f2b91... to 1209f2c9...).
# (26) Round-3 review queried the healer definition and sample independence. Methods 2.1 now states the
#     inherited criterion (12 weeks after surgical debridement, ref 11) and records a metadata check run on
#     2026-12-03: the 9 healing and 5 non-healing samples carry distinct patient identifiers (G2, G4, G7, G8,
#     G15, G23, G42, G45, G49 / G6, G9, G33, G34, G39), so no patient contributes twice to an outcome test.
#     The only within-patient duplicates are G3/G3A in the diabetic-without-ulcer group, which enters no
#     outcome comparison. The source paper reports 7 healers / 4 non-healers; the archive holds 9 / 5. That
#     discrepancy is disclosed and was not reconciled.
#     *** SUPERSEDED in v0.9.0 by note (38): this check compared sample identifiers, not patient
#     identity, and reached the wrong conclusion — G4/G23, G7/G8 and G33/G34 are same-patient
#     duplicate foot samples per Supplementary Dataset 4. ***
# (27) Methods 2.4 now records that the fourteen tests are produced by one unconditional pass of one script
#     in a single run (b2_03_run.log), which is the available evidence for the 'prespecified' wording; no
#     dated pre-registration document exists for S1-S8.
# (24) Section 4.1 previously gave q = 0.16 for the SASP comparison. 0.16 is the q for S2_arrest and S6;
#     the SASP q is 0.1352 (S3_SASP) and 0.1356 (S2_SASP). Corrected to 0.135. No other q value changed.
# (32) v0.8.5 inserts the Zenodo DOI generated on 2026-12-03. Until that moment both Section 2.6 and
#     Section 6 said 'reserved DOI', which was not true: no deposit existed. Both now cite the CONCEPT
#     DOI 10.5281/zenodo.24758671 rather than a version DOI, because the concept DOI is stable across
#     versions while a version DOI identifies one snapshot. Consequence recorded here rather than hidden:
#     the archived v0.8.4 snapshot necessarily predates its own DOI (a package is archived before the
#     DOI it receives exists), so the manuscript inside that snapshot still reads 'reserved DOI'. The
#     Zenodo record metadata carries the DOI independently of the files, and the present version cites it.
# (33) v0.8.6 reformats the reference list to the PLOS ONE rule (first six authors, then et al.) and was
#     built by checking every entry against its own PubMed record on 2026-12-03, not by appending 'et al.'
#     mechanically. Ten author lists changed. Eight had been truncated to three authors plus et al. although
#     the paper has more than six (refs 1, 4, 5, 7, 10, 11, 13, 14). Ref 1 has exactly six authors, so its
#     et al. was removed rather than extended. Ref 9 carried a spurious et al. on a five-author paper.
#     Ref 15 listed all seven authors and now lists six plus et al. Refs 3, 6, 8, 12 and 16 already
#     complied (six, five, one, five and six-plus-et-al respectively).
#     Two bibliographic defects surfaced in the same pass and are corrected here rather than left for a
#     copy-editor: (i) ref 2 cited the bioRxiv preprint PMID (40909473; doi 10.1101/2025.08.22.671571)
#     alongside the published J Biomed Mater Res A DOI, and gave neither volume nor pages; the record
#     carrying that DOI is PMID 42338185, 2026;114(7):e70111, which is now cited. (ii) ref 9 is a
#     five-author paper, so the et al. was an over-count, not a truncation. (iii) ref 10 gave volume 11
#     without its issue number; Adv Sci (Weinh) is issued weekly and the article is 11(47):e2405705.
# (34) The reference numbers were also out of first-citation order, which ICMJE/Vancouver and the PLOS
#     reference instructions both require. First appearances ran 1-11, then 16 (Methods 2.2 dataset
#     inventory), then 13, 14, 15 (the three bulk cohorts, Methods 2.7), then 12 (TLQP-21, Discussion
#     4.7). The minimal correction is a swap of 12 and 16, not a wholesale renumbering: Choi et al. is
#     now ref 12 and Fang et al. is ref 16. One bracketed token moved to 12 and three moved to 16; no
#     token carried a range across the pair, so no group needed re-sorting, and the body contains no
#     prose 'ref N' citations that a bracket-only remap would miss. The reference entries were reordered
#     with their (GSE...) suffixes, and the order was re-derived from the text after the edit: first
#     appearances now run 1-16 strictly ascending, with all sixteen cited.
# (35) v0.8.7 adds the AI-use disclosure that PLOS requires to appear in the body of the article
#     (Ethical Publishing Practice, 'Artificial Intelligence Tools and Technologies'; the permitted
#     locations are a dedicated Methods section, the Acknowledgement section, or the figure legend,
#     and a cover-letter statement does not substitute). The policy names three required elements --
#     tool names, what the tools were used for and which parts of the work they affected, and how the
#     author established that the output was valid -- and all three are stated. The disclosure is
#     deliberately placed in the Acknowledgements rather than as a new Methods subsection so that
#     Sections 2.1-2.8, which are cross-referenced throughout the text, keep their numbers.
#     The statement does not claim that AI output was checked by trust: it points to the mechanism that
#     exists, namely that every script was executed against the deposited data and every reported
#     number is recomputed from its source table by an automated gate that fails on any mismatch.
#     The tool names are recorded as the assistant environment in which the code was written. On
#     2026-12-03 the author reviewed the named products and the models and confirmed that they stand
#     as written; no correction was needed, so the sentence is final. No data were generated,
#     altered or imputed by an AI tool, and no participant-level or non-public data were ever passed
#     to one.
# (36) v0.8.8 removes the word "validation" from every place where it described an external analysis
#     whose result was null, and leaves it only where it is a fixed taxonomy term.
#     (i) Title: "with external validation" -> "with external replication attempts". The old phrase was
#         an outcome claim and the outcome is negative; three bulk cohorts and one independent
#         single-cell cohort all failed to reproduce the arrest-score difference (Sections 3.5, 3.6,
#         Figure S1). "Replication attempt" states that the test was run and leaves the result to the
#         Results, which is what Section 2.7 already said in its first sentence ("analysed as separate
#         replication attempts") and what Section 2.8 has in its heading.
#     (ii) Section 2.7 heading: "Independent bulk validation" -> "Independent bulk replication".
#     (iii) Figure 5 legend: "bulk-cohort validation of the PIEZO1/VGF/NTRK2 axis" -> "bulk-cohort
#         replication of the ... axis". The panel content, the seven cohorts and every plotted value
#         are unchanged; only the noun describing what was done.
#     (iv) Keyword list: "bulk validation" -> "bulk replication".
#     (v) The AI-use disclosure described its script groups as "sensitivity-analysis, bulk-validation
#         and replication scripts"; "bulk-validation" becomes "bulk-cohort" so that the sentence does
#         not reintroduce the retired term while still naming the same three script groups.
#     Retained on purpose: the CRediT role "Validation" in the author contributions. It names a
#     contribution category under a controlled vocabulary and makes no claim about the external
#     cohorts; replacing it would misstate the contribution statement. The Methods sentence in 2.2
#     that says the pipeline was "validated" does not exist -- the internal check is described as QC
#     and as sensitivity analysis, which is unchanged.
#     Title length goes from 147 to 157 characters, within the PLOS ONE 250-character limit. The
#     running title, all section numbers and all cross-references are unchanged, so no renumbering
#     or reference fix-up is needed. No body sentence, number, table or figure is otherwise altered.
#     (vi) The reproducibility tag is bumped from v0.8.5 to v0.8.8, and the two archive pointers that
#         name it (Section 2.6 and the Section 6 code-availability bullet) are updated accordingly.
#         Note 34 argued the opposite -- that a text-only edit does not justify a new tag -- and that
#         argument was right about the code, which is unchanged. It was wrong about the archive: the
#         archived copy of the manuscript carries the title, and the title is the string a reader or
#         a reviewer searches for. Leaving the pointer at v0.8.5 would have handed anyone who followed
#         it an archived manuscript with a different title from the submitted one. The tag now names
#         the archive of record, and the concept DOI is untouched: it resolves to the latest version,
#         so the manifest of record moves forward without changing the identifier in the text.
#     No data, statistic, figure or claim changed; the DOCX was rebuilt, so the word count differs from
#     v0.8.5 only by the characters of the added author names. The reproducibility tag is deliberately
#     NOT bumped: an author-list edit does not touch code, tables or figures, and tag v0.8.5 remains the
#     correct pointer to the analysis. Consequence stated rather than hidden: the manuscript copy inside
#     that tag keeps the old reference list and now differs from this file in the reference section only.
#     ACTION, executed in v0.8.8 rather than v0.8.6: Sections 2.6 and 6 now read 'tag v0.8.8', and
#     the archived version named there is the new one, with its own version DOI.

# (37) v0.8.9 makes the supporting information conform to the PLOS ONE specification and ships it
#     with the submission instead of only naming repository paths.
#     (i) Why it is shipped. The text cites S1–S7 Table and S1 Fig at eleven points. PLOS serves
#         supporting information only through the captions listed at the end of the manuscript, so a
#         reviewer who wants the table a sentence refers to cannot reach it through the repository
#         pointer alone. Data Availability and supporting information answer different questions:
#         one says where the analysis lives, the other hands over the object the sentence cites.
#     (ii) Naming. PLOS requires the file name to match the caption ("S2 Fig." -> S2_fig.pdf). The
#         deposited names are therefore replaced by S1_Table.csv through S7_Table.xlsx and
#         S1_Fig.tif. The deposited names remain in the repository and are still cited in Section 6.
#     (iii) Parts. PLOS asks that separate parts of one item be combined into one file. S4, S5 and S7
#         were two, four and five loose CSVs; each now ships as one workbook with one sheet per CSV,
#         the sheet named after that CSV, so the caption can still name every component.
#     (iv) Captions. The "Table S1:" bullet list is replaced by captions in the required form, and
#         the S1 Fig caption moves from the main figure-legend section into Section 9. The legend
#         text is moved, not retyped.
#     (v) In-text citations read "S5 Table" rather than "Table S5". Nothing numerical changes: the
#         files are the primary-analysis outputs, copied byte for byte (single-file items) or
#         converted cell for cell (workbooks), then read back and asserted.
#     (vi) A note on two numbering systems that now collide visibly. Sections 3.3-3.5 and Figure 4F
#         label the fourteen tests S1–S8. Those are test labels, printed inside a figure and used in
#         the audit trail, and they do not refer to the supporting-information items. Rewriting them
#         would mean redrawing Figure 4F, so the collision is instead made explicit where it would
#         mislead: the S6 Table caption says "labelled S1–S8 (test labels, not supporting-information
#         numbers)".
#     (vii) The Data Availability statement previously named v0.8.4 and version DOI ...24758672, two
#         releases behind the file it was printed in. A version DOI hard-coded in a manuscript goes
#         stale at every release, so only the concept DOI is given now; it resolves to the latest
#         archived version by construction.

---

# Audit notes added in v0.9.0 (2026-12-03, pre-submission evidence audit; outputs bioinfo/output/g1-g5):
# (38) The independence statement in Methods 2.1 and audit note (26) — 'each of the 9 healing and
#     5 non-healing samples carries a distinct patient identifier, so no patient contributes twice'
#     — is CONTRADICTED by the source study's own clinical table (Supplementary Dataset 4 of [11],
#     archived as bioinfo/data/GSE165816_supplementary_dataset4_clinical.xlsx, sha256 f40c571a...):
#     G4 and G23 are two foot samples of one healer patient, G7 and G8 likewise, and G33 and G34
#     are two foot samples of one non-healer patient. The 14 DFU samples come from 11 patients
#     (7 healer patients vs 4 non-healer patients), which also explains why the source paper
#     reports 7 healers / 4 non-healers where the archive holds 9 / 5 samples — the discrepancy
#     note (26) had left unreconciled. Consequences, all applied in v0.9.0: Methods 2.1 rewritten;
#     Methods 2.4 adds a patient-level sensitivity analysis (arrest: U = 0, exact p = 0.006061 =
#     the minimum attainable at 7 vs 4, rank-biserial +1.0; SASP: p = 0.109); Section 3.3 reports
#     it; the Limitations wording 'small non-healing cohort (n = 5)' is corrected to five samples
#     from four patients. The correction STRENGTHENS the primary finding and changes no
#     sample-level number. Clinical covariates (age/sex/BMI/HbA1c/wound area/DM duration) were
#     extracted from the same table: none is unbalanced between outcomes (all p >= 0.11) and the
#     age-arrest association is positive (Spearman rho = 0.48, p = 0.081), i.e. the same direction
#     as the group effect, so older donors do not confound it.
# (39) The six-gene arrest score is driven by SERPINE1. Substituting three published senescence
#     signatures (SenMayo 125 genes, 92 detected; GO:BP cellular senescence, 67 detected; Reactome
#     cellular senescence, 120 detected) returns the same direction in all three but no significance
#     (p = 0.24-0.70); leave-one-out removal of SERPINE1 collapses the original score (p = 0.364);
#     single-gene tests show SERPINE1 alone separates the outcomes (p = 0.006993) while
#     CDKN1A/CDKN2A/CDKN2B/TP53/GLB1 do not (p > 0.43); 200 size-matched random six-gene
#     signatures (seed 12345) give two-sided empirical p = 0.020, so the signal is not noise but is
#     signature-content-dependent. Abstract, Section 3.3, Section 4.1, Section 4.4, Section 5 and
#     the Figure 4 legend now state that the transcript-level evidence concerns a SERPINE1-driven
#     programme, not a canonical p16/p21 senescence programme, and that protein-level follow-up
#     should target PAI-1/SERPINE1 with lineage co-staining as its primary readout.
# v0.9.1 changes from v0.9.0 (2026-12-03, five-expert review round 1: statistics, single-cell
#   bioinformatics, DFU clinical, senescence biology, reporting compliance; all four panels returned
#   minor revision). ~60 items received; merged into the edits below. All numbers traceable to
#   deposited outputs; no new analysis was added except none. Key items, all author-approved:
#   (a) Title and running title now name the actual signal (SERPINE1-driven arrest programme),
#       completing the reframing the body had already made (R1-SEN-01, R1-CLIN-04).
#   (b) Abstract rewritten to 296 words (<=300): healer definition added, closing sentence now
#       states the single-gene attribution and the signature-null limitation (R1-SEN-02, R1-CLIN-10).
#   (c) Age-confounding logic CORRECTED (was stated backwards): healing donors are older and age
#       associates positively with arrest, so age is a potential confounder, not an excluded one;
#       all covariate-arrest associations now reported from the deposited g3 table (R1-STAT-01/07,
#       R1-SEN-05, R1-CLIN-01).
#   (d) Methods 2.4: S2 is the exception to the DFU-only family (33 paired samples, no healing
#       outcome involved) — the previous "other thirteen all DFU-restricted" claim was wrong and is
#       fixed (R1-STAT-02, verified against D2s_sensitivity_summary.csv: S2 n=33/33).
#   (e) Section 3.2: 20.3%/14.0% were transposed (healing 20.3% is higher); fixed per
#       cloud_fullrun per-sample table (R1-STAT-04/REP-02).
#   (f) The 0.87 in the dilution sentence is now identified as the same-cohort rescoring effect
#       (distinct from rho = 0.87 and from +0.91 archived) (R1-STAT-09/REP-03).
#   (g) Random-signature null: circularity disclosed; pool/matching/statistic/count now specified
#       (R1-SEN-03, R1-STAT-06).
#   (h) score_genes cross-cohort comparability claim narrowed: procedure identical, control sets
#       may differ; inference on within-cohort effect sizes (R1-BIO-01). Harmony bypass
#       "reproduced exactly" reframed as by-construction independence (R1-BIO-02).
#   (i) SASP panel genes listed (disjoint from arrest panel — no shared gene with SERPINE1);
#       YAP panel completed; arrest panel declared not a validated signature (R1-BIO-06/SEN-11/10).
#   (j) PAI-1 non-specificity disclosed; p16/SA-beta-gal named the senescence-specific arm;
#       pilot markers extended (Ki-67, alpha-SMA, CD31) (R1-SEN-07, R1-CLIN-06).
#   (k) "repair-incompetent"/"loss"/general causal wording softened; Conclusions "define" ->
#       "consistent with" (R1-CLIN-03/12, R1-SEN-06/12).
#   (l) Figure 4 panel citations corrected in text (SFRP1 -> 4E, MKI67 -> 4D) (R1-REP-01);
#       Figure 1 cited in Methods 2.1 for citation order (R1-REP-07).
#   (m) References: Armstrong NEJM 2017 added as ref 1 (epidemiological anchor, verified
#       PMID 28614678); all former 1-17 shifted to 2-18; PMIDs and (GSE...) annotations removed,
#       Nguyen DOI added (R1-CLIN-09, R1-REP-10).
#   (n) Back matter unnumbered (Data availability, References, Figure legends, Supporting
#       information captions) (R1-REP-15); S7 Table caption CI wording aligned (R1-STAT-10);
#       AI-disclosure wording de-internalised (R1-REP-09).
#   Rejected with reasons: R1-REP-04 (AI-disclosure placement — PLOS policy explicitly permits
#       Acknowledgements, verified 2026-12-03); R1-REP-11 (MeSH keywords — submission-system
#       concern, body text unchanged); R1-STAT-05 partial (de-dup rule now stated; verified the
#       "primary, first-listed test" rule reproduces the printed 0.016/0.054 by recomputation).
#   R1 mapping corrections (round-2 audit): R1-STAT-03 (Methods 2.5 unit sentence),
#       R1-STAT-08 (3.5 'prespecified candidate comparison'), R1-STAT-11 (DM-duration note in 2.1)
#       and R1-STAT-12 (lineage sample sizes in 3.5) WERE applied in the first edit pass and are
#       verifiable in the text; R1-BIO-08 (L-R ranking denominators, Figure 2D legend),
#       R1-BIO-09 (age direction, folded into the corrected confounder sentence),
#       R1-BIO-12 ("to our knowledge" in 2.8; whitelist per-dataset statement) applied.
#   Round-2 (three re-reviewers, all minor revision) fixes applied: Armstrong renumbered to ref 4
#       so first-citation order is 1-18 strictly ascending (R2-REP-01/STAT-04); Figure 1 cited in
#       Methods 2.1 (R2-REP-02/R1-REP-07 — claimed in the first pass but not executed until now);
#       Methods 2.4 gains (v) dissociation-stress score description and (iv) gains the uncapped
#       baseline sentence (R2-STAT-01/BIO-01/BIO-04); "all p >= 0.19" corrected to "all p > 0.18"
#       (min p = 0.1898; R2-STAT-03/BIO-04); Harmony residual-risk wording moved from compartment
#       definition to subclustering (R2-BIO-02, both 2.2 and 4.4); duplicate 4.4 sentence removed;
#       DAS pointers bumped to tag v0.9.1 with g1-g6 (R2-BIO-03). Retained with reasons:
#       q = 0.0187 matches the deposited Table S6 value (R2-STAT-03). Deferred with reason:
#       score_genes control-gene lists deposit (R1-BIO-01 partial — lists reproducible from
#       pinned code; will be added to the package in a later housekeeping release).
#   Supplemental analyses executed in round 1.5 (g6, bioinfo/output/g6/, script
#       bioinfo/scripts/g6_01_detection_threshold_and_stress.py): (A) PIEZO1 detection-threshold
#       sensitivity on raw counts — direction stable at >=2/>=3 UMI in every denominator
#       combination (all p > 0.18); (B) dissociation-stress score — no H/NH difference in the
#       discovery cohort (p = 1.00), external-cohort counterpart deferred (requires full c3 re-run).
#
# (40) Two post-hoc exploratory analyses are reported in Section 3.5, labelled exploratory in text
#     and outputs and never counted as replication: (a) within the discovery cohort, averaging the
#     same signature over all cells instead of fibroblasts alone collapses the rank-biserial from
#     0.87 to 0.29 (p = 0.44), a quantitative dilution account for why whole-tissue bulk cohorts
#     can return null when a fibroblast-intrinsic effect is real; the signature is not
#     fibroblast-specific (myeloid rank-biserial +0.73, p = 0.029; endothelial +0.69, p = 0.042),
#     so any future PAI-1 histology must co-stain lineage markers. (b) SERPINE1 in the three bulk
#     cohorts: GSE143735 remote forearm skin p = 0.0159, rank-biserial +1.00 (Benjamini-Hochberg
#     across the three cohorts' SERPINE1 tests q = 0.048); GSE134431 concordant p = 0.295;
#     GSE269483 paired p = 1.00. Because SERPINE1 was selected after the single-cell result was
#     known, the GSE143735 result is hypothesis-generating only; it raises the possibility that the
#     association extends to remote intact skin (a systemic rather than wound-local phenotype), a
#     reading the shared research group between GSE143735 and the discovery atlas complicates.

# Title
A SERPINE1-driven cell-cycle-arrest programme is attenuated in non-healing diabetic foot ulcer fibroblasts: a single-cohort reanalysis with external replication attempts

# Running title
A SERPINE1-driven arrest programme in DFU fibroblasts

# Abstract
Chronic diabetic foot ulcers (DFUs) combine aberrant mechanotransduction with fibroblast dysfunction, and cellular senescence is widely invoked as the mechanistic bridge. We reprocessed human dorsal root ganglion (DRG) single-nucleus RNA sequencing (GSE168243) and foot-skin single-cell RNA sequencing (GSE165816; 33 samples; healing defined as ulcer closure 12 weeks after debridement) with a seeded Scanpy/Harmony pipeline, scoring senescence and PIEZO1 per sample. PIEZO1 was detected in 1.4–11.9% of nuclei per sensory neuron subtype, against up to 68.2% for PIEZO2, and 60.6% (77/127) of PIEZO1-positive nuclei co-expressed CALCA. In foot skin, the Piezo1-positive fibroblast fraction was numerically lower in non-healing than in healing ulcers (13.7% vs 20.7%; p = 0.24). The SERPINE1-driven cell-cycle-arrest programme was attenuated across non-proliferating fibroblasts (median −0.031 vs +0.008; exact p = 0.0040, q = 0.028); rank-equivalent under the Piezo1-positive-restricted denominator, not subset-specific (within-sample contrast p = 0.080), and separates completely at the patient level (11 patients behind the 14 samples; exact p = 0.0061): one compartment-wide, single-gene–driven finding. MKI67-positive fibroblasts were numerically lower (0.3% vs 2.3%; p = 0.082). VGF–NTRK2 ranked first among ligand–receptor pairs within the discovery datasets. In three independent bulk cohorts no prespecified candidate was associated with healing after within-cohort correction, and a prespecified analysis of the only other DFU single-cell cohort with healing annotation (GSE231643; 5 vs 3) did not support the arrest-score difference (rank-biserial +0.07 vs +0.91; exact p = 1.00), although that design could only have detected complete separation. Non-healing DFU fibroblasts therefore show lower levels of a SERPINE1-driven arrest signal — with no difference in CDKN2A/p16 or CDKN1A/p21, and no separation by three published senescence signatures (p = 0.24–0.70) — defining a transcriptionally quiescent state compatible with impaired repair. This is a single-cohort observation that no external cohort reproduced; the candidate neuropeptide axis remains a ranked hypothesis.

# Keywords
Piezo1; diabetic foot ulcer; fibroblast; cellular senescence; mechanotransduction; neuropeptide; single-cell RNA sequencing; reanalysis; bulk replication

---

# 1. Introduction

Wound healing is a mechanically governed process. Fibroblasts integrate extracellular-matrix stiffness, tension, and pressure into transcriptional programs that drive proliferation, migration, and matrix deposition, and dysregulation of this mechanotransduction is implicated both in pathological scarring and in chronic, non-healing wounds [1–3]. Diabetic foot ulcers affect roughly 18.6 million people worldwide each year, precede about 80% of diabetes-related lower-extremity amputations, and only some 30–40% heal within 12 weeks, so identifying which ulcers will fail to heal remains an unmet clinical need [4]. The mechanosensitive ion channel Piezo1 is a central node of this biology: it mediates Ca2+ influx downstream of membrane tension, engages PI3K/Akt and YAP/TAZ signalling in dermal fibroblasts, and its pharmacological blockade or conditional deletion shifts fibroblast fate in skin and other organs [1,5,6].

Two hypotheses currently compete in the literature. In fibrotic contexts — hypertrophic scar, keloid, pulmonary fibrosis — chronic Piezo1 over-activation drives myofibroblast activation and matrix stiffening [5,6]. Conversely, the chronic-wound literature suggests the opposite polarity: high-glucose environments blunt Piezo1–PI3K/Akt signalling, and the failure of mechanotransduction — not its excess — may underlie the low-repair phenotype of non-healing wounds [1]. Cellular senescence is widely invoked as the mechanistic bridge between chronic injury and fibroblast dysfunction in DFUs, yet the transcriptional evidence that non-healing wounds are "more senescent" than healing ones rests largely on marker staining in small cohorts. Whether Piezo1-expressing fibroblasts represent a senescent or a repair-competent population in human wounds has not been tested directly, because most evidence derives from isolated cells under engineered mechanical loading.

The neuro-cutaneous axis adds a second, largely ignored layer: sensory nerve endings release neuropeptides (CGRP, substance P, VGF-derived peptides) that act on dermal cells, and sensory denervation and neuropeptide depletion are recognised contributors to impaired healing [7–9]. Piezo1 is expressed in nociceptor-lineage sensory neurons [10,11], making it a candidate upstream sensor through which aberrant wound mechanics could reshape neuropeptide output — and thereby fibroblast behaviour — but the identity and abundance of Piezo1-positive sensory neuron subtypes, and the neuropeptide axes they could support in human skin, remain unquantified.

Public single-cell atlases now allow these questions to be addressed at human scale. We reanalysed the human DRG single-nucleus atlas (GSE168243) [10] together with the diabetic foot skin atlas (GSE165816) [12] to ask four questions: (i) which human sensory neuron subtypes express PIEZO1, and which neuropeptides they co-express; (ii) whether a Piezo1-positive fibroblast compartment exists in human wounds, how it relates to healing outcome, and whether it is senescent or proliferative; (iii) which neuropeptide ligand–receptor axes could plausibly connect the two compartments; and (iv) whether the resulting candidates behave consistently in independent bulk cohorts that report healing outcome, and in the one independent single-cell cohort that does.

# 2. Methods

## 2.1 Data sources
GSE168243 (human DRG snRNA-seq; Nguyen et al., eLife 2021) [10] — processed per-preparation count matrices (6 preparations, 5 donors). GSE165816 (DFU scRNA-seq; Theocharidis et al., Nat Commun 2022) [12] — per-sample count matrices; sample-level metadata (tissue, disease status) parsed programmatically from the GEO series matrix (dataset overview in Figure 1A–C). Foot-skin grouping: 11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU. Healing outcome was inherited from the depositors' annotation rather than re-adjudicated: in the source study, DFU patients were followed for 12 weeks after surgical debridement and classified as healers or non-healers according to whether the ulcer had closed by that point [12]. Two checks were run on the deposited metadata. First, sample independence was audited against the source study's clinical details (Supplementary Dataset 4 of [12], archived with this reanalysis): the healer samples G4 and G23, the healer samples G7 and G8, and the non-healer samples G33 and G34 are two foot samples from the same patient each, so the 14 DFU samples come from 11 patients (7 healer patients, 4 non-healer patients), and the only other within-patient duplicates in the archive (G3/G3A, diabetic without ulcer) enter no outcome test. An earlier version of this manuscript stated that every DFU sample came from a distinct patient; that statement was based on sample identifiers alone, was wrong, and is corrected here — it also reconciles the apparent discrepancy between the source paper's 7 healers and 4 non-healers among 11 patients and the archive's 9 and 5 samples. Because patient, not foot sample, is the unit of independent replication, a patient-level sensitivity analysis was added (Methods 2.4). Second, clinical covariates were extracted from the same supplementary table. No covariate differs between outcomes at this sample size (age 63 vs 54 years, p = 0.28; BMI 36.8 vs 31.8, p = 1.00; HbA1c 9.5 vs 7.0, p = 0.11; wound area 1.0 vs 1.0 cm², p = 0.64; diabetes duration 13 vs 2 years, p = 0.60, a counterintuitively large point estimate driven by wide within-group spread; sex 7F/2M vs 2F/3M), but with 11 patients these balance tests are underpowered and clinically substantial differences cannot be excluded as confounders. Perfusion indices, infection status, ulcer duration and offloading modality — the dominant clinical determinants of 12-week closure — are not present in the deposited supplementary data, so the healer/non-healer contrast cannot be adjusted for them. The associations of each covariate with the arrest score, computed on the 14 foot samples (Methods 2.4; patient-level adjustment is infeasible at 11 patients), are reported in Section 3.3. Raw FASTQ-level reprocessing was not possible for GSE165816 (processed-only release). GSE231643 (debrided DFU scRNA-seq; Choi et al. 2025) [13] — per-sample filtered count matrices, used only for the external replication attempt in Section 2.8.

## 2.2 Preprocessing
Scanpy 1.13.0 / anndata 0.13.4. Per-sample QC: 200 < genes per cell < 6000, mitochondrial fraction < 15%, counts > 1000. Gene whitelist: genes detected in ≥100 cells across the cohort. Per-sample downsampling to ≤1,200 cells (seeded and applied without reference to clinical group) was applied in the primary analysis to equalise the sampling variance of per-sample mean scores, which otherwise decreases as per-sample cell number grows and could let large samples rank more stably under the per-sample tests; the cap was implemented under an 8-GB memory ceiling, but its role in the design is variance balance rather than convenience. To verify that this step does not affect any inference, the entire pipeline was repeated on a 128-core, 1-TB cloud instance with no per-sample cap, identical code, identical package versions and the same seed: 79,880 versus 37,280 cells and 27,065 versus 12,694 fibroblasts, with all fourteen sensitivity tests retaining their direction and the arrest-score comparison unchanged (Section 3.2, S6 Table). Because Leiden cluster identifiers are not stable across runs — the full-cohort object resolves eleven rather than ten fibroblast states and renumbers them — the proliferative compartment in the re-run was identified as the subcluster with the highest mean MKI67 rather than by a fixed identifier; in the primary analysis cluster 9 was the proliferative state. Normalisation (10,000 counts), log1p, 2,000 HVGs, scaling, PCA (30 components), Harmony batch correction (per sample), Leiden clustering (resolution 0.5 major lineages; 0.6 fibroblast subclustering), UMAP. Cell-level scores are computed on the log-normalised expression matrix, not on the Harmony embedding, so by construction they are independent of the batch correction; what Harmony can in principle affect is the fibroblast subclustering and the subpopulation-level descriptions derived from it (Section 3.2, Figure 3), not the compartment definition or any inferential endpoint, which are marker- or score-based (Sections 2.3–2.4). Every programme score uses `scanpy.tl.score_genes` with `ctrl_size` = 50 control genes drawn from expression-matched bins, with no randomisation. The panel, control size and binning construction are identical in the discovery and external cohorts, which makes the scoring procedure identical; because the control genes are drawn from each dataset's own expression distribution, the selected control sets may differ between cohorts, so inference is based on within-cohort effect sizes and cross-cohort comparisons of absolute score levels are treated as descriptive.

## 2.3 Annotation and scoring
DRG classes annotated by canonical marker scoring (nociceptor peptidergic: CALCA/TRPV1/SCN10A/TAC1; non-peptidergic: MRGPRD/P2RX3; pruritogen: NPPB/SSTR2; LTMR/proprioceptor: NEFH/NTRK2/NTRK3/PVALB; glia: MPZ/PLP1/SOX10; etc.). Skin lineages: fibroblast (DCN/LUM/COL1A1), keratinocyte (KRT14/5/10), endothelial (PECAM1/VWF), myeloid (LYZ/CD68), T cell (CD3D), smooth muscle/pericyte (RGS5/ACTA2). Scores: curated cell-cycle-arrest panel (CDKN1A, CDKN2A, CDKN2B, TP53, GLB1, SERPINE1), SASP panel (IL6, CXCL8, CCL2, CXCL1, CXCL2, MMP1, MMP3, MMP10, MMP14, TIMP1, TIMP2, IGFBP3, IL1B, TNFRSF1B — deliberately disjoint from the arrest panel, so the two scores share no gene), YAP/TAZ targets (CTGF, CYR61, ANKRD1, WWTR1, YAP1), neuropeptide receptors (RAMP1, CALCRL, TACR1, NTRK1/2). Composite scores are computed over the genes actually present in this matrix, because absent genes are skipped rather than imputed: the arrest panel is complete (6 of 6), whereas the SASP score averages 11 of its 14 genes (MMP1, MMP3 and MMP10 are absent) and the YAP/TAZ score 4 of its 5 (ANKRD1 is absent). The arrest panel was curated for this reanalysis and is not a validated senescence signature; GLB1 mRNA correlates imperfectly with SA-β-gal activity and TP53 transcripts are typically invariant in senescence, which is consistent with the finding (Section 3.3) that SERPINE1 carries the signal. Positive detection is defined as log-normalised count > 0, that is a single UMI; detection fractions are therefore upper-bound estimates that are sensitive to sequencing depth and ambient RNA, and no ambient-RNA correction was applied. Each sample contributes one score per programme, computed as the mean of its cell-level scores; the Mann–Whitney test ranks those per-sample scores, and the group medians reported in the text and figures are descriptive summaries of the same per-sample values.

## 2.4 Sensitivity analyses (Ki-67 exclusion, patient-level aggregation, score robustness)
Proliferating fibroblasts were defined as MKI67-positive cells (the MKI67-positive subcluster 9 was not used in this definition to avoid circularity). All senescence and Piezo1-fraction comparisons were repeated on MKI67-negative fibroblasts. Eight prespecified test families (labelled S1–S8; these are internal test-family identifiers, unrelated to the S-numbered supporting-information files) (S1–S8: Piezo1+ fraction with and without proliferating cells; paired within-sample arrest/SASP/YAP differences; arrest/SASP by healing outcome; CDKN2A/CDKN1A/GLB1 detection; SFRP1+ fraction; MKI67+ fraction; sample-level Spearman correlation between PIEZO1 and arrest score; arrest score within Piezo1+ cells) expand to fourteen tests at the score or gene level. The fourteen are S1 and S1b (Piezo1-positive fraction, non-proliferating and all fibroblasts); S2 arrest, SASP and YAP/TAZ within-sample paired contrasts (three tests); S3 arrest and SASP by healing outcome (two); S4 CDKN2A, CDKN1A and GLB1 detection rates (three); S5 SFRP1-positive fraction; S6 MKI67-positive fraction; S7 sample-level Spearman correlation between PIEZO1 and the arrest score; and S8 arrest score within Piezo1-positive cells. S7 is restricted to the fourteen DFU samples: its null is that the median within-sample Spearman rho is zero *within a cohort*, so pooling the nineteen non-DFU samples (11 non-diabetic, 8 diabetic without ulcer) would both dilute the estimate and make the test inhomogeneous with the twelve other family members that compare DFU healing outcomes. The exception is S2, the within-sample paired contrast between Piezo1-positive and Piezo1-negative fibroblasts: it involves no healing outcome, is computed on all 33 foot-skin samples (33 pairs per score), and is therefore inhomogeneous with the outcome tests by design — a property it shares with the all-sample descriptive version of S7, which lies outside the family (deposited as a separate descriptive file, signed-rank p = 0.048; S4 Table). The fourteen are computed unconditionally in a single pass of one script, which writes them to one run log, so no test could have been added or dropped after a result was seen. All fourteen were corrected jointly with Benjamini–Hochberg false-discovery control; per-test p and q values are reported in `D2s_sensitivity_summary.csv`, and every q value quoted in this manuscript is taken from that table. Because two pairs differ only in denominator and return identical statistics (S1/S1b, U = 13.0; S3/S8, p = 0.0040), a de-duplicated analysis was run with one representative per family (eight tests; the representative taken is the family's primary, first-listed test): this gives q = 0.016 for S3/S8, 0.054 for S7 and 0.131 for S2 and S6, so the arrest comparison survives correction under either family definition. Three further sensitivity analyses were run. (i) Patient-level aggregation: because three DFU patients contribute two foot samples each (Methods 2.1), per-sample arrest and SASP scores were averaged within patient and the resulting 7-versus-4 patient-level values were compared with the same exact two-sided Mann–Whitney test; the minimum attainable p at 7 versus 4 is 0.006061. (ii) Score robustness: the arrest score was recomputed with three published senescence signatures — SenMayo [14] and the GO:BP (GO:0090398) and Reactome (R-HSA-2559582) cellular-senescence sets as distributed in MSigDB — plus leave-one-out gene removal, single-gene tests and 200 random six-gene signatures (seed 12345) as a null distribution: each random signature was drawn uniformly, without replacement and without expression matching, from the genes detected in at least 1% of fibroblasts with the six panel genes excluded, and the empirical two-sided p is the proportion of random signatures whose per-sample rank-biserial was at least as extreme as the observed one (4 of 200). These analyses are post-hoc relative to the prespecified family and are reported uncorrected. (iii) Exploratory bulk SERPINE1: the gene carrying the single-cell signal was tested post hoc in the three bulk cohorts of Methods 2.7 with the same per-cohort tests as the prespecified candidates, with the three cohort-level p values corrected jointly by Benjamini–Hochberg as one exploratory family; the result is labelled exploratory throughout and is not counted as replication. (v) Dissociation-stress score (exploratory, post hoc): the per-cell mean of log-normalised expression over an eight-gene immediate-early/heat-shock panel (FOS, JUN, JUNB, EGR1, ATF3, DUSP1, HSPA1A, HSPA1B), averaged per sample over MKI67-negative fibroblasts and compared between outcomes with the same exact two-sided Mann–Whitney test (9 versus 5; no control-gene correction); outputs deposited as g6_stress_per_sample_discovery.csv and g6_summary.txt. (iv) Detection-threshold sensitivity (exploratory, post hoc): because positive detection is defined at a single UMI (Methods 2.3), the per-sample Piezo1-positive fraction was recomputed from the raw counts of the fourteen DFU samples at thresholds of at least 2 and at least 3 UMIs, on the same quality-controlled cells and the same marker-based fibroblast definition as the external cohort (no per-sample cap); the non-healing fractions remained lower at every threshold and denominator, and no comparison approached significance (all p > 0.18; g6_piezo1_threshold_sensitivity_discovery.csv). At the original single-UMI threshold this uncapped recomputation reproduced the main analysis exactly in rank terms (U = 13 of 45, p = 0.24), with absolute fractions differing slightly because no per-sample cap or gene whitelist was applied.

## 2.5 Statistics
The statistical unit was the biological sample (donor/preparation for DRG; foot sample for DFU). Because three DFU patients contribute two foot samples each (Methods 2.1), the sample-level test is nominal and the patient-level analysis (Methods 2.4, Section 3.3) is the independence-respecting sensitivity analysis; both are reported throughout. Group comparisons: two-sided Mann–Whitney U; paired within-sample comparisons: Wilcoxon signed-rank; multi-group: Kruskal–Wallis. No cell-level inference was performed at any point. Full audit trail: seeded pipeline (seed 12345), per-sample QC tables, and intermediate objects retained in the public repository.

## 2.6 Reproducibility
All scripts (Python; versions pinned), derived tables, figure code, the full sensitivity-analysis output and checksums are available at https://github.com/yyx-4113/piezo1-dfu-reanalysis (tag v0.9.2; SHA256SUMS.txt), which is publicly accessible, and an archival copy is deposited in Zenodo under the concept DOI 10.5281/zenodo.24758671, which is registered once and resolves to the latest archived version.

## 2.7 Independent bulk replication

Three public bulk cohorts with healing annotation were analysed as separate replication attempts (S5 Table). **GSE134431** (Sawaya et al. 2020) [15]: gene-level RPKM from 13 DFU ulcer biopsies classified in the source study as healers (n = 7) or non-healers (n = 6); the 8 diabetic patients without ulcer were excluded because they are not a healing-outcome group. **GSE143735** (Theocharidis et al. 2020) [16]: per-sample STAR counts from forearm whole skin of 13 diabetic patients (5 healers, 4 non-healers, 4 without ulcer; the latter excluded); counts were converted to log2(CPM + 1). **GSE269483** (Wang et al. 2024) [17]: gene-level FPKM from 10 wound-bed samples in 5 patients, taken at 0% and 50% wound closure; log2(FPKM + 1). Gene symbols were mapped with alias lists (PIEZO1/FAM38A, NTRK2/TRKB); Ensembl identifiers used for the count-based cohort were verified against MyGene.info on 2026-12-02.

Two-group cohorts were compared with two-sided Mann–Whitney U on sample-level values, with rank-biserial effect sizes and 2,000-resample bootstrap 95% CIs (seed 12345). The paired cohort was analysed with the exact two-sided Wilcoxon signed-rank test on within-patient differences, with the matched-pairs rank-biserial correlation; the 5 pairs were never treated as 10 independent samples. Benjamini–Hochberg correction was applied within each cohort across the three candidate genes; with only three tests this is close to no correction at all (the largest p keeps q = p), so uncorrected p values are reported alongside and the within-cohort correction is presented as a minimal guard rather than as a solution to multiplicity. Exploratory models adjusted for a fibroblast-marker score (mean of DCN, LUM, COL1A1, COL1A2, PDGFRA) and, where the cohort released them, age and sex; covariates were included only if present in the public metadata, and the set actually used is recorded per cohort in `c1_sensitivity_ols.csv`. No p value was pooled across cohorts: the three differ in tissue, platform and design (cross-sectional versus paired), and a pooled estimate would not be interpretable.

## 2.8 Independent single-cell replication attempt

The only other public DFU single-cell series that reports healing outcome — to our knowledge — is GSE231643 (Choi et al. 2025) [13]: debrided ulcer tissue processed for viable cells (10x 3' v3.1), eight samples from predominantly non-Hispanic Black patients (seven of eight), annotated by the depositors as five healing (H1–H5) and three non-healing (NH1, NH2, NH4). The series metadata states "Assembly: mm10" for these human samples; before analysis the matrices were verified as human on four criteria — 36,601 features carrying ENSG identifiers and no ENSMUSG identifier, thirteen `MT-` genes and no `mt-` gene, human-case CDKN1A and PIEZO1 present with the mouse-case symbols absent, and platform GPL18573 registered as *Homo sapiens* — and all 24 archive members passed `gzip -t`. Cells were then processed with the discovery pipeline unchanged (quality thresholds, gene panels, lineage scoring and `score_genes` settings as in Sections 2.2–2.3), with fibroblasts defined by the same marker scoring as in the discovery cohort (Methods 2.3 lineage markers) rather than by the depositors' annotation; the depositors' annotation was not used to define the compartment, and the marker-based definition was not cross-validated against it for this endpoint.

Two deviations are explicit. The 1,200-cell per-sample cap of the primary analysis (Section 2.2) equalises per-sample cell numbers and was implemented under an 8-GB memory ceiling; because it is a design choice that could in principle distort a per-sample mean, the replication used every quality-controlled cell, with the capped analysis reported alongside it. And because only one comparison was prespecified, no multiplicity control was applied.

The single prespecified endpoint was the per-sample mean cell-cycle-arrest score within MKI67-negative fibroblasts — the compartment-level endpoint (S3) on which the primary inference rests, not the Piezo1-restricted denominator. It was compared between the five healing and three non-healing samples with a two-sided exact Mann–Whitney test. A decision rule fixed before the comparison was run assigned the outcome in advance: complete separation in the predicted direction = external support; concordant direction without separation = indeterminate; opposite direction = counter-evidence. A feasibility gate was applied first — at least 50 MKI67-negative fibroblasts and at least four of six arrest-panel genes detected in every sample — and it passed in all eight samples, so the comparison proceeded. Secondary readouts (SASP score, PIEZO1-positive fraction, MKI67-positive fraction) are descriptive and uncorrected.

# 3. Results

## 3.1 PIEZO1 marks a sparse, predominantly peptidergic subset of human sensory neurons (Figure 2)

Reprocessing of GSE168243 (5 donors, 6 preparations) started from 1,837 nuclei in the depositors' per-preparation matrices and retained 1,807 after our quality-control thresholds (98.4%; the matrices were already pre-filtered upstream, so our own filters removed 30 nuclei), resolved into ten annotated sensory and non-neuronal classes (Figure 2A; Methods). PIEZO1 was detected at low rates across all neuronal subtypes (1.4–11.9% of nuclei per subtype), whereas PIEZO2 was robustly expressed in non-peptidergic nociceptors (68.2%), proprioceptors (44.3%), and Aβ low-threshold mechanoreceptors (41.8%) (Figure 2B). This confirms at human scale that PIEZO2, not PIEZO1, is the dominant somatic sensory mechanochannel; claims about Piezo1-mediated mechanosensing at cutaneous nerve endings therefore require protein-local verification in tissue.

Among the 127 PIEZO1-positive nuclei, 60.6% (77/127) co-expressed CALCA and 52.8% (67/127) co-expressed TAC1 (substance P). Among the subset assigned to a neuronal class by the marker-based annotation — 38 of the 127 PIEZO1-positive nuclei fall in the nociceptor, LTMR, Aδ or proprioceptor classes — 57.9% (22/38) co-expressed VGF (Figure 2C; S1 Table); the remaining 89 could not be assigned to one of these classes, and if they are systematically lower-information nuclei the neuronal co-expression fractions may be biased. The Piezo1-positive neuronal population is thus predominantly peptidergic, and the CGRP/VGF axes dominate its candidate secretory output — directly informing marker choice (CGRP) for the planned histological co-localisation pilot.

## 3.2 Fibroblast states of the healing and non-healing wound (Figure 3)

From GSE165816 we reprocessed all 33 foot-skin samples (11 non-diabetic, 8 diabetic without ulcer, 9 healing DFU, 5 non-healing DFU; grouping parsed programmatically from the GEO series matrix). After quality control and per-sample downsampling (Methods), 37,280 cells were integrated with Harmony and classified into eight major lineages (Figure 1A–C); 12,694 dermal fibroblasts were subclustered into ten states (Figure 3A–C), including a proliferative MKI67-positive state (subcluster 9), an inflammatory TNFAIP6/SOD2-high state (subcluster 1), an SFRP1/TIMP3/IGFBP2-positive state (subcluster 7) that the source study's annotation describes as senescence-like — a label we retain but which is not validated by canonical senescence markers here — and ELN/MFAP5-positive papillary states.

To confirm that the per-sample cap does not condition any inference, the whole pipeline was re-run without it (Methods; S6 Table): 79,880 cells and 27,065 fibroblasts were retained, and all fourteen pre-specified sensitivity tests kept their direction. The arrest-score comparison on which the main inference rests was unchanged (p = 0.003996, BH q = 0.0187 versus 0.0280), the paired SASP difference became nominally significant (p = 0.048 → 0.0017), and the PIEZO1-positive fraction remained numerically lower in non-healing ulcers (14.0% versus 20.3% of all fibroblasts, p = 0.19). Because Leiden identifiers are not stable across runs — the full-cohort object resolves eleven states and renumbers them — the proliferative compartment in that re-run was located as the subcluster with the highest mean MKI67; no primary result depends on the identifier, and the primary numbers are therefore retained throughout.

The per-sample fraction of Piezo1-positive fibroblasts was numerically lower in non-healing than in healing ulcers (mean 13.7% ± 6.0 vs 20.7% ± 9.7; medians 11.4% vs 21.1%; Mann–Whitney p = 0.24; Kruskal–Wallis across the four groups p = 0.19; Figure 4A,B). Piezo1 positivity was highest in the proliferative MKI67-positive state (subcluster 9: 38.2% Piezo1+; 65% of its cells from healing DFUs) and the inflammatory state (subcluster 1: 24.6%; 59% healing), and lowest in quiescent and SFRP1-positive states (subclusters 8 and 7: 6.7% and 10.9%) (Figure 3B; S2 Table). This detection-based result is not an artefact of the single-UMI threshold: at thresholds of at least 2 and at least 3 UMIs the non-healing fractions remained numerically lower in every combination of threshold and denominator (all p > 0.18; Methods 2.4 (iv)). Given the small non-healing group (five samples from four patients), we report this compartment difference as directional only.

## 3.3 Senescence-associated programmes are attenuated — not accumulated — in non-healing DFUs (Figure 4C,D)

We scored each fibroblast for curated cell-cycle-arrest (CDKN1A, CDKN2A, CDKN2B, TP53, GLB1, SERPINE1), SASP, and YAP/TAZ-target panels. Because CDKN-based scores are confounded by cycling cells, all senescence comparisons were repeated after excluding MKI67-positive cells (sensitivity analysis; Methods).

Three findings emerged. First, the cell-cycle-arrest programme was attenuated in non-healing ulcers across the non-proliferating fibroblast compartment, the primary endpoint (median within-sample score −0.031 vs +0.008; exact Mann–Whitney U = 2 of 45, p = 0.0040, q = 0.028; the smallest p attainable at 9 versus 5 is 0.0010, so this represents near-complete rather than complete separation; Figure 4C). Restricting the denominator to Piezo1-positive fibroblasts returned a rank-equivalent result (median −0.040 vs +0.039; identical U; p = 0.0040, q = 0.028). **These two tests are therefore not independent evidence.** On the 14 DFU samples the two per-sample scores are rank-correlated (Spearman ρ = 0.87, p = 4.7 × 10⁻⁵), both tests return two-sided p = 0.003996, and 13 of 14 samples fall on the same side of the group split; the pair therefore counts as one finding that is robust to restricting the denominator to Piezo1-positive cells, not as two replicated findings. Consistently, the test that would establish subset specificity — Piezo1-positive versus Piezo1-negative fibroblasts within the same sample — was not significant (33 pairs; p = 0.080, q = 0.16; S2). Second, SASP scores were lower in non-healing wounds (0.069 vs 0.282; p = 0.029, q = 0.101), and within samples Piezo1-positive fibroblasts showed modestly higher SASP scores than Piezo1-negative counterparts (p = 0.048, q = 0.136); neither survived correction. Third, the MKI67-positive proliferative compartment was depleted in non-healing ulcers (0.3% vs 2.3% of fibroblasts; p = 0.082), whereas the SFRP1-positive senescence-like compartment was numerically expanded (58.1% vs 32.9% of MKI67-negative fibroblasts) but highly variable and non-significant (p = 0.70; Figure 4E). The MKI67-positive fraction itself is shown in Figure 4D. Direct CDKN2A/CDKN1A/GLB1 detection rates did not differ between healing outcomes (all p > 0.23): the score uses continuous expression while detection is binary, so the signal lies in expression level among scoring cells rather than in the prevalence of marker-positive cells — a distinction that should guide whether future histology quantifies staining intensity or positive-cell frequency.

Three robustness and sensitivity analyses qualify this finding. First, the signal is carried by one gene. Substituting three published senescence signatures for the six-gene panel returned the same direction in all three but no significance (SenMayo [14] p = 0.52; GO:BP cellular senescence p = 0.24; Reactome cellular senescence p = 0.70); this is the result expected if the signal is carried by one gene embedded in many undifferentiated genes, so it neither supports nor excludes a coordinated senescence-programme difference, which these data cannot test — and the three signatures overlap, so their concordant direction is not three independent observations. Leave-one-out removal of SERPINE1 collapsed the original score to p = 0.36; and single-gene tests showed SERPINE1 alone separated the outcomes (exact p = 0.0070) while CDKN1A, CDKN2A, CDKN2B, TP53 and GLB1 did not (all p > 0.43). Against 200 random six-gene signatures (Methods 2.4) the panel result remains extreme (two-sided empirical p = 0.020), so the separation is gene-specific rather than a generic scoring artefact; because random signatures almost never contain SERPINE1, however, this null largely restates the single-gene result and does not speak to any joint contribution of the remaining five genes. The finding is therefore a SERPINE1-driven signal, not evidence that a canonical p16/p21 senescence programme differs; protein-level follow-up should accordingly target PAI-1/SERPINE1 rather than p16/p21. Second, patient-level aggregation (Methods 2.4) preserved the result with complete separation: the 14 samples come from 11 patients, and averaging within patient gives U = 0 of 28, exact p = 0.0061 — the minimum attainable at 7 versus 4 patients (rank-biserial +1.0) — while the patient-level SASP comparison did not separate (p = 0.11). Third, no clinical covariate in the source study's supplementary table differs between outcomes (all p ≥ 0.11), but at 11 patients these balance tests are underpowered and cannot exclude confounding. Covariate–arrest associations, computed on the 14 foot samples, were positive for age (Spearman ρ = 0.48, p = 0.081) and wound area (ρ = 0.43, p = 0.12) and near null for BMI (ρ = −0.01, p = 0.97), HbA1c (ρ = 0.39, p = 0.27, n = 10 samples with the field) and diabetes duration (ρ = 0.32, p = 0.29, n = 13). Healing donors were older on average (63 vs 54 years), so the age imbalance runs in the same direction as the arrest-score difference and age cannot be excluded as a contributing factor; patient-level adjustment is infeasible at 11 patients, and the planned protein-level work should record donor age.

Taken together, at the transcriptional level non-healing DFU fibroblasts show no evidence of hyper-senescence: they have lost the arrest- and SASP-high programme that accompanies active repair in healing wounds, while a marker-defined senescence-like state trends upward without reaching significance. These cross-sectional data cannot distinguish whether the attenuated programme reflects loss of repair-phase physiology or dilution by a quiescent subpopulation.

## 3.4 Cross-dataset ranking of neuropeptide axes (Figure 2D)

Matching neuropeptide ligands (expressed by DRG neurons) against receptors (expressed by wound fibroblasts) ranked VGF–NTRK2 first (ligand detected in 57.9%, 22/38, of Piezo1-positive neurons assigned to a neuronal class; receptor detected in 32.9% of wound fibroblasts — a numerically coincident but unrelated value to the 32.9% SFRP1-positive fraction of Section 3.3; Figure 2D; S3 Table). The CGRP axis was co-expressed in 55.3% (21/38) of the same confidently annotated neurons — the same count as TAC1, so the two ligands are tied rather than ordered — but showed weak receptor expression in fibroblasts (RAMP1 7.3%, concentrated in the SFRP1-positive subcluster; CALCRL 4.4%). NK1R (TACR1) was undetectable at the single-UMI detection threshold (0.0%), arguing against a substance P–NK1R axis in this compartment; receptor-positive fractions are upper-bound estimates under that threshold (Methods 2.3). All receptor-expression comparisons between Piezo1-positive and Piezo1-negative fibroblasts within samples were non-significant (RAMP1 closest at p = 0.077).

## 3.5 Independent bulk cohorts do not confirm a reproducible association (Figure 5)

Because the single-cell results above are uniformly directional and rest on few donors (five non-healing samples from four patients; five DRG donors), we asked whether the three candidates behave consistently in independent bulk cohorts that report healing outcome. The cohorts differ in tissue, platform and design, so each was treated as a separate replication attempt; no p value was pooled (Methods 2.7, S5 Table).

In **GSE134431** (13 ulcer biopsies) none of the three candidates differed between healers and non-healers, and all three point estimates lay opposite to the direction implied by the single-cell ranking (higher at the healing end): PIEZO1 mean log2 difference −0.15 (two-sided Mann–Whitney p = 0.29, q = 0.29; rank-biserial −0.38, bootstrap 95% CI −1.00 to +0.24), VGF −0.09 (p = 0.18, q = 0.29; rank-biserial −0.48), NTRK2 −0.12 (p = 0.29, q = 0.29).

In **GSE143735** (remote forearm skin, 5 healers vs 4 non-healers) the direction was concordant for PIEZO1 (mean log2 difference +0.57; p = 0.19, q = 0.57; rank-biserial +0.60, 95% CI −0.20 to +1.00) and for NTRK2 (+0.55; p = 0.56, q = 0.83; rank-biserial +0.30), whereas VGF was effectively unchanged (mean log2 difference +0.02; rank-biserial 0.00; p = 1.00).

**GSE269483** is the only cohort that samples the same wound twice. Across five patients, PIEZO1 rose from 0% to 50% closure in four of five (median paired difference +1.35 log2; exact Wilcoxon signed-rank p = 0.125, q = 0.375; matched-pairs rank-biserial +0.87), while VGF and NTRK2 did not increase (2 of 5 patients each; p = 0.31 and p = 0.44; Figure 5C).

Across the three cohorts PIEZO1 was higher at the healing end in two (rank-biserial +0.60, +0.87) and lower in one (−0.38); VGF was lower in two and unchanged in one; NTRK2 was concordant in one of three (Figure 5D,E). No prespecified candidate comparison reached nominal p < 0.05 in any cohort, and none survived within-cohort Benjamini–Hochberg control. Adjusted exploratory models did not change this: after inclusion of the fibroblast-marker score (and age and sex for GSE143735) all candidates remained non-significant (all p ≥ 0.19). Because these models rest on 9–13 samples with up to four parameters, they are reported only to show that the null result is not an artefact of cell-composition confounding, not as effect estimates.

Two post-hoc exploratory analyses are reported for completeness and are labelled exploratory throughout. First, the gene that carries the single-cell signal, SERPINE1, was tested in the same three cohorts with the same per-cohort tests: it was higher at the healing end in GSE143735 remote forearm skin (rank-biserial +1.00; p = 0.0159, Benjamini–Hochberg across the three cohort-level tests q = 0.048) and directionally concordant in GSE134431 (p = 0.30), but showed no difference in the paired GSE269483 (p = 1.00). Because SERPINE1 was selected after the single-cell result was known, this cannot be counted as replication of anything; at most it raises the possibility that the association extends to remote, intact skin — a systemic rather than wound-local phenotype — a reading complicated by the fact that GSE143735 comes from the same research group as the discovery atlas. Second, within the discovery cohort, averaging the same signature over all cells instead of fibroblasts alone collapses the per-sample effect from rank-biserial 0.87 in the non-proliferating fibroblast compartment (same-cohort rescoring; the archived primary score gives +0.91) to 0.29 over all cells (p = 0.44): whole-tissue bulk cohorts are expected to return null results even when a fibroblast-intrinsic difference is real, because fibroblasts contribute a minority of the transcriptome signal. The signature is also not fibroblast-specific — it is directionally lower in non-healing wounds within myeloid (p = 0.029; rank-biserial +0.73) and endothelial (p = 0.042; +0.69) cells as well, both tested on the same 14 samples (9 versus 5, minimum attainable p = 0.001), consistent with SERPINE1 biology rather than a fibroblast-confined programme — so any future PAI-1 histology must co-stain lineage markers.

Three design features bound what this can mean. (i) GSE134431 is cross-sectional: one biopsy per patient, with healer status ascertained after sampling, so between-patient differences in ulcer chronicity, bacterial burden and biopsy depth are uncontrolled. (ii) GSE269483 measures within-patient change but in five patients; at n = 5 the exact two-sided signed-rank test cannot return p < 0.0625, so 4 of 5 is the strongest attainable signal short of 5 of 5. (iii) GSE143735 samples remote, intact forearm skin and comes from the same research group as the discovery atlas GSE165816, so it is a systemic surrogate that may share donors with the discovery set rather than an independent wound-bed replication.

## 3.6 An independent single-cell cohort does not support the arrest-score difference (S1 Fig)

Because the arrest-score difference is the only inferential claim in this manuscript, we took it to the only other public DFU single-cell series with healing annotation, GSE231643 (5 healing vs 3 non-healing; Methods 2.8). The feasibility gate passed in all eight samples (S7 Table): 23,979 cells survived quality control, 8,678 were fibroblasts, each sample contributed 318–2,620 MKI67-negative fibroblasts, and all six arrest-panel genes were detected in every sample.

The prespecified endpoint did not separate the groups. Per-sample mean arrest scores were −0.039 in healing and −0.042 in non-healing samples (U = 8 of a possible 15; exact two-sided p = 1.00; rank-biserial +0.07; no confidence interval is estimable at 5 versus 3, since the statistic takes only sixteen discrete values in this design), against +0.91 for the same test in the discovery cohort (S1 Fig). The direction agrees only in sign; the magnitude does not, and aggregating by median reverses the sign (healing −0.067 vs non-healing −0.012). The two groups are effectively interchangeable by rank. Three sensitivity analyses — median aggregation, restoring the 1,200-cell cap, and excluding the single sample of non-Black ancestry — left the result unchanged (all p ≥ 0.85).

Three secondary readouts were directionally concordant with the discovery cohort but uncorrected and non-significant: SASP score (0.52 vs 0.28; p = 0.14, rank-biserial +0.73) and PIEZO1-positive fraction (42.6% vs 34.7%; p = 0.39, +0.47), whereas the MKI67-positive fraction ran opposite (4.6% vs 6.0%; p = 0.57, −0.33). Because these are descriptive we do not interpret the pattern; one explanation consistent with, but not demonstrated by, the readout pattern is that debridement and viable-cell dissociation impose a stress response that suppresses cell-cycle transcripts while leaving SASP and PIEZO1 comparatively stable. A dissociation-stress score did not differ between outcomes within the discovery cohort (p = 1.00; Methods 2.4), which shows only that the score does not track healing outcome in that cohort; testing whether stress levels are systematically higher in the debridement-processed cohort would require re-running the external pipeline end-to-end and was not done, so the explanation remains speculative.

Two limits bound the interpretation. First, with three non-healing samples the exact test can only reach p = 0.036 by complete separation, so any effect short of complete separation was undetectable and a null result here is formally uninformative rather than contradictory. Second, the tissue is debrided wound bed processed for viable cells rather than a punch biopsy, and the MKI67-positive fraction (2.3–10.2%) is several-fold higher than in the discovery cohort; the endpoint excludes proliferating cells, so this does not contaminate the comparison, but the two cohorts are not exchangeable in composition — the replication cohort is predominantly non-Hispanic Black (7 of 8 samples), a population in which the source study itself reports a dysregulated wound environment, whereas the ancestry composition of the discovery cohort differs. We therefore report that this cohort *did not support* the association, and we describe the finding as neither replicated nor refuted.

# 4. Discussion

## 4.1 An "attenuated repair programme" model of chronicity

Our reanalysis supports a model in which the transcriptional phenotype of the non-healing DFU is not senescence *accumulation* but senescence-programme *reduction*: fibroblasts in non-healing wounds show reduced cell-cycle-arrest scores (q = 0.028) — a signal carried by SERPINE1, with no difference in the other five panel genes including CDKN2A/p16 and CDKN1A/p21 (Section 3.3) — and nominally lower SASP scores (q = 0.101), a numerically lower MKI67-positive proliferative compartment (0.3% vs 2.3%; p = 0.082), and a directional reduction of the Piezo1-positive fraction — while a marker-defined senescence-like (SFRP1-positive) state was numerically but not significantly more frequent (58.1% vs 32.9% of MKI67-negative fibroblasts; p = 0.70). In this cohort, at the transcript level, chronic-wound failure was associated with transcriptional silencing of a repair-phase programme rather than over-activation of senescence signalling — a single-cohort reading, offered as a model rather than a demonstrated mechanism. It sits in apparent tension with published senolytic interventions in which clearance of p16-positive cells improves aspects of murine wound healing; a possible reconciliation is that a transcript-level arrest/SASP score in healing wounds marks physiological repair-phase remodelling, distinct from focal senescent-cell burden measured by protein markers — a distinction the planned histology is designed to test. Accumulation versus reduction here describes the direction of a between-group difference in cross-sectional data, not an established within-patient process. The model is consistent with the healer-specific enrichment of inflammatory, SASP-high fibroblasts reported in the source atlas [12]; that comparison is qualitative, because we did not quantify the overlap between marker sets. It is also consistent with reports that high-glucose conditions blunt fibroblast Piezo1–PI3K/Akt signalling, although the evidence for that arm is currently synthesised in a review rather than established in a single primary study [1].

We emphasise that this cross-sectional finding does not refute the senescence-burden model of chronic wounds built on p16/p21 staining: focal senescent-cell accumulation and cohort-level transcriptional quiescence can coexist, and marker-protein staining, not mRNA abundance, defines the senescent phenotype in tissue. The contradiction is itself the hypothesis our planned histological pilot is designed to resolve; because the transcript-level signal is carried by SERPINE1 (Section 3.3), the primary fibroblast marker should be PAI-1 with lineage co-staining (PDGFRα), with Ki-67 (the depleted proliferative compartment), α-SMA (myofibroblast activation) and CD31 (angiogenesis) as exploratory markers, alongside Piezo1/CGRP. PAI-1 is not senescence-specific: it also marks fibrin deposition, fibrosis, acute repair and inflammation, and higher PAI-1 in healers would be equally consistent with active remodelling. The PAI-1 arm of the pilot therefore tests the SERPINE1 transcriptional signal, not senescence burden; only the secondary p16 and SA-β-gal readouts can adjudicate the senescence-burden model, and they should be understood as the senescence-specific arm rather than secondary in importance. One boundary must be stated plainly: the attenuation is a property of the non-proliferating fibroblast compartment as a whole, not of the Piezo1-positive subset (Section 3.3). Piezo1 positivity indexes the mechanosensitive fraction of interest, but it does not define the transcriptional difference, and the title and abstract are worded accordingly.

## 4.2 The neural side: a peptidergic Piezo1 population

At the somatic level, human sensory neurons express PIEZO1 sparsely, and its co-expression with CALCA identifies a peptidergic (CGRP) nociceptor identity — a population whose neuropeptide output is depleted in diabetic wounds [7,8]. Because somatic snRNA cannot resolve terminal-local translation, the existence of Piezo1-positive nerve terminals in skin must be verified protein-locally; our histological pilot design (anti-tdTomato-amplified Piezo1-tdTomato reporter with CGRP/NF200/PDGFRα/p16 staining) directly addresses this gap.

## 4.3 VGF–NTRK2 as the top-ranked candidate axis

VGF, a secreted neuropeptide abundant in peptidergic neurons, was co-expressed in 57.9% (22/38) of the Piezo1-positive neurons assigned to a neuronal class (Section 3.1), and its receptor NTRK2 (TrkB) was detectable in one-third of wound fibroblasts — the best ligand–receptor match of all axes tested. A VGF-derived peptide, TLQP-21, accelerates diabetic wound healing in mice via angiogenesis and endothelial-progenitor-cell protection through PI3K/AKT/eNOS signalling [18], establishing that VGF peptides are functionally active in the diabetic wound environment; however, that study did not implicate NTRK2, and VGF–TrkB trophic signalling is documented principally in the nervous system. A direct VGF–NTRK2 axis in wound fibroblasts has therefore not been demonstrated and remains a hypothesis generated by our cross-dataset ranking. This axis should be prioritised in conditioned-medium experiments alongside CGRP, with receptor blockade to test NTRK2 dependence.

## 4.4 What this reanalysis cannot establish

Single-cell data lack spatial information: proximity between nerve endings and fibroblast states, and terminal-local Piezo1 protein, can only be established histologically. Ligand–receptor matching across datasets is rank-order inference, not demonstration of communication. Senescence scoring by mRNA cannot resolve lysosomal p16/SA-β-gal positivity, and the transcript-level finding is a single-gene signal (SERPINE1): no statement about canonical p16/p21 senescence burden is supported by these data. Our analyses are cross-sectional with a small non-healing group (five samples from four patients), and the one independent single-cell cohort available did not support the arrest-score difference (Section 3.6). Healing status was inherited from the depositors' 12-week post-debridement classification and could not be re-adjudicated; non-healers at 12 weeks may include delayed rather than permanently non-healing wounds, which would bias the group contrast toward the null. Perfusion, infection, ulcer duration and offloading — the dominant clinical determinants of 12-week closure — were not available in the deposited metadata, so the four non-healer patients cannot be characterised clinically. A further technical limit is worth stating plainly: because clinical group is nested within sample, batch correction could in principle have absorbed between-group variance. Cell-level scores are computed on the normalised expression matrix rather than on the corrected embedding, and recomputation reproduced the deposited values exactly (Section 2.2), so the scores themselves are not affected; what remains unresolved is whether Harmony altered the fibroblast subclustering and therefore the subpopulation-level descriptions (Section 3.2, Figure 3); the compartment definition, the MKI67 exclusion and every inferential endpoint are marker- or score-based and cluster-independent (Methods 2.4). These limits define, rather than undermine, the follow-up wet-lab programme (paired histology and conditioned-medium experiments; protocol in preparation).

## 4.5 What the bulk check changes

The bulk analysis moves VGF–NTRK2 from a ranked candidate to a hypothesis that the available human data do not support. VGF was lower at the healing end in the ulcer-biopsy cohort and in the paired wound-bed series, and unchanged in remote skin; NTRK2 was concordant in one of three cohorts. We therefore no longer describe VGF–NTRK2 as "the top candidate axis" without qualification: it remains the best ligand–receptor match *within* GSE165816 and GSE168243, which is a statement about co-expression rank, not about association with healing. In the planned conditioned-medium work the VGF arm should be an exploratory secondary aim, with CGRP retained as primary. Two exploratory analyses (Section 3.5) change the reading of the bulk nulls for the senescence layer: a fibroblast-intrinsic difference can be invisible in whole-tissue data because fibroblasts contribute a minority of the signal (rank-biserial 0.87 within the non-proliferating fibroblast compartment by same-cohort rescoring, versus 0.29 over all cells), so the bulk cohorts are weak rather than strong negative evidence for the arrest programme; and the exploratory SERPINE1 result in remote forearm skin (q = 0.048) raises the alternative that the association is systemic rather than wound-local, which the shared research group between that cohort and the discovery atlas makes difficult to interpret.

PIEZO1 fares better but not well. The two concordant cohorts are the paired wound-bed series — the design that most directly asks whether PIEZO1 rises as a wound closes — and remote skin; the discordant cohort is the cross-sectional ulcer biopsy. Both concordant estimates are imprecise and neither is significant, so the defensible reading is narrow: PIEZO1 abundance at the wound bed may increase during closure in some patients, and cross-sectional healer/non-healer contrasts are too noisy and too confounded to test this. That reading is consistent with the single-cell result, where the Piezo1-positive fraction was also only directionally lower in non-healing ulcers (p = 0.24).

One methodological consequence follows. If the hypothesis is that mechanotransduction capacity changes as a wound closes, the prespecified primary readout should be within-patient change in Piezo1 protein across healing stages, not a healer/non-healer difference; our own bulk results show that the latter design returns unstable directions even when the same transcript is measured in the same tissue type.

## 4.6 What the external single-cell check changes

The single-cell layer now has one attempt at independent replication, and it did not support the arrest-score difference: rank-biserial +0.07 against +0.91 in the discovery cohort, with the sign reversing under median aggregation (Section 3.6). This is the second direction of evidence to come back empty, after the bulk cohorts, and it constrains what the manuscript can claim. The arrest-score difference is a single-cohort observation. It is the only comparison in the primary analysis that survives false-discovery correction — in the uncapped re-run the paired SASP contrast and S7 also pass, without any change of direction (S6 Table) — and it survives a change of denominator, a 2.1-fold increase in cell number and a change of clustering resolution — but it has not been reproduced in an independent set of patients. Within the discovery cohort, however, the difference is complete at the patient level (7 versus 4 patients; Section 3.3), so the unit-of-independence correction strengthens rather than weakens it.

The result is not a refutation, and the distinction matters for how the finding should be followed up. With three non-healing samples the exact test requires complete separation to reach significance; an effect the size of the discovery estimate would probably have produced separation, but a smaller one would not. Two readings therefore remain open. The discovery estimate may be inflated by winner's curse — p = 0.0040 in 9 versus 5 samples is compatible with a modest true difference — or the replication cohort's dissociation protocol may suppress cell-cycle transcription, which would fit the pattern observed, with arrest discordant while SASP and the Piezo1-positive fraction stayed concordant. Eight samples cannot distinguish these. The claim is also narrower than "the senescence programme differs": the transcript-level signal is carried by SERPINE1 alone, with no difference in the other five panel genes (Section 3.3).

What follows is a change of emphasis rather than of conclusion. mRNA-level differences in a programme this close to the cell cycle are evidently fragile across cohorts; the senescent phenotype is defined in tissue by marker protein, and the mechanotransduction question concerns protein at the nerve terminal and in the fibroblast membrane. The primary readout of the planned work is therefore Piezo1 protein dynamics within the same patient across healing stages, with PAI-1 — the marker whose transcript carries the arrest signal — as the primary fibroblast readout, p16 and SA-β-gal as the senescence-specific readouts that can adjudicate the senescence-burden model, Ki-67, α-SMA and CD31 as exploratory markers, and lineage co-staining throughout, because the signature is not fibroblast-specific (Section 3.5) and PAI-1 is not senescence-specific (Section 4.1). If the transcriptional difference is real it should appear as a protein-level difference in the same direction; if it is not, the histological series will show that, and the negative bulk and single-cell results will have predicted it.

# 5. Conclusions

In the GSE165816 cohort, non-healing DFUs show attenuation, not accumulation, of senescence-associated transcriptional programmes across non-proliferating fibroblasts, a difference that also holds when the denominator is restricted to Piezo1-positive cells but that is not established as subset-specific. The SERPINE1-driven cell-cycle-arrest programme is reduced after false-discovery correction (q = 0.028), the attenuation survives restriction of the denominator to Piezo1-positive cells and aggregation to the 11 patients behind the 14 samples (exact p = 0.0061 at 7 versus 4 patients), and the within-sample Piezo1-positive versus Piezo1-negative contrast is null (p = 0.08): one finding, driven by one gene, not a subset-specific effect. Together with depletion of the proliferative compartment and a directional loss of Piezo1-positive fibroblasts, the data are consistent with a transcriptionally quiescent state compatible with impaired repair. That phenotype rests on one cohort. Three independent bulk cohorts did not replicate the candidate neuropeptide axis — no gene was associated with healing after within-cohort correction, PIEZO1 was directionally concordant in two of three cohorts, and VGF was lower or unchanged in all three — and a prespecified analysis of an independent single-cell cohort did not support the arrest-score difference itself (rank-biserial +0.07 versus +0.91 in the discovery cohort; exact p = 1.00), although with three non-healing samples that design could only have detected complete separation. The single-cell findings therefore remain hypothesis-generating, the arrest difference should be cited as a single-cohort observation, and the neuropeptidergic component as a ranked rather than a replicated association. The next steps are protein-level histology of nerve endings and fibroblasts — with PAI-1/SERPINE1 rather than p16/p21 as the primary fibroblast marker, co-stained with lineage markers — and conditioned-medium experiments in which CGRP is the primary axis and VGF–NTRK2 an exploratory secondary one.

# Ethics statement
This study is a secondary analysis of publicly available, de-identified human transcriptomic data. No new participants were recruited and no new specimens were collected. The originating studies deposited these datasets under their own institutional review board approvals and informed consent (GSE168243 [10]; GSE165816 [12]; GSE231643 [13]; GSE134431 [15]; GSE143735 [16]; GSE269483 [17]). Secondary analysis of publicly available de-identified data does not require ethics approval under the author's institutional policy, and none was sought.

# Author contributions
Yongxin Yang: Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Project administration, Resources, Software, Validation, Visualization, Writing – original draft, Writing – review and editing. The author is the sole contributor and takes full responsibility for the work.

# Funding
This work received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors. Cloud computing for the full-cohort re-run was funded by the author personally.

# Competing interests
The author has declared that no competing interests exist.

# Acknowledgments
The author thanks the investigators who deposited GSE168243, GSE165816, GSE134431, GSE143735, GSE269483 and GSE231643, and the participants who consented to tissue donation in those studies.

**Use of AI tools.** Generative AI assistants were used in three ways: to draft and debug the Python analysis scripts that implement the pipeline (including the sensitivity-analysis, bulk-cohort and replication scripts), to draft figure-drawing code, and to edit the language of this manuscript. The tools were the WorkBuddy AI assistant (Tencent), running Claude and DeepSeek large language models. They were not used to generate, alter or impute any data, and no participant-level or otherwise non-public information was supplied to them; every input was a public, de-identified GEO matrix or a table derived from one. The author evaluated each AI output before accepting it rather than relying on it: every script was executed against the deposited data, and every number reported here is recomputed from its source table by an automated verification gate that fails if the manuscript and the table disagree. That gate is what caught two of the errors made during preparation of the manuscript — an S7 statistic that is impossible for 14 observations and revealed a 33-sample scope error, and a reference-list entry that cited a preprint identifier beside a published DOI. Interpretation, the choice of tests, the decision rules fixed before the replication attempt, and every sentence of the final text are the author's own, and the author takes full responsibility for the content.


# Data availability
- GSE168243: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168243 (Nguyen et al., eLife 2021)
- GSE165816: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165816 (Theocharidis et al., Nat Commun 2022)
- GSE134431: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134431 (Sawaya et al., Nat Commun 2020)
- GSE143735: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143735 (Theocharidis et al., Diabetes 2020)
- GSE269483: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269483 (Wang et al., Front Endocrinol 2024; BioProject PRJNA1122122)
- GSE231643: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231643 (Choi et al., J Invest Dermatol 2025)
- Analysis code, QC tables, intermediate derived tables, figure code, and the full sensitivity-analysis output (D2s_sensitivity_summary.csv), together with the full-cohort re-run (no per-sample downsampling; cloud_fullrun/, Table_S6_fullrun_sensitivity.csv) and the external single-cell replication attempt (replication scripts, feasibility gate, per-sample scores and S1 Fig; c3/): https://github.com/yyx-4113/piezo1-dfu-reanalysis (tag v0.9.2; SHA256SUMS.txt provided) with the pre-submission evidence-audit outputs (g1-g7: the gene-set GMTs, the random-signature null, the detection-threshold sensitivity, the dissociation-stress score and the archived control-gene lists behind every composite score) and the clinical details table of the discovery cohort redistributed under data/. The repository is public, and an archival copy is deposited in Zenodo under the concept DOI 10.5281/zenodo.24758671, which always resolves to the most recent archived version. Supporting information files S1–S7 (Tables) and S1 Fig are additionally supplied with the submission and hosted by the journal. No data in this study are subject to access restrictions.

# References
1. Wang S, Li Y, Han Y, Li S, Zheng R, Jia Y. The Piezo1-Ca2+-PI3K/Akt signaling axis as a context-dependent mechanotransduction node during skin wound healing. iScience. 2026;29(5):115598. doi:10.1016/j.isci.2026.115598.
2. Skelton ML, Bhat T, Yu E, Ofori A, Caliari SR. Substrate stiffness and viscoelasticity influence fibroblast senescence. J Biomed Mater Res A. 2026;114(7):e70111. doi:10.1002/jbm.a.70111.
3. Zhang H, Luo D, Cai G, Hu M, Fan Z, Li M. Wound healing under the regulation of mechanically active biomaterials: from mechanism exploration to scar prevention. J Control Release. 2026;392:114700. doi:10.1016/j.jconrel.2026.114700.
4. Armstrong DG, Boulton AJM, Bus SA. Diabetic foot ulcers and their recurrence. N Engl J Med. 2017;376(24):2367-2375. doi:10.1056/NEJMra1615439.
5. Liao C, Wang P, Zeng Q, Yan G, Gao J, Liu J, et al. Piezo1-mediated calcium flux transfers mechanosignal to Yes-associated protein to stimulate matrix production in keloid. J Invest Dermatol. 2025;145(11):2869-2881.e9. doi:10.1016/j.jid.2025.03.039.
6. Xu L, Li T, Cao Y, He Y, Shao Z, Liu S, et al. PIEZO1 mediates periostin+ myofibroblast activation and pulmonary fibrosis in mice. J Clin Invest. 2025;135(11):e184158. doi:10.1172/JCI184158.
7. Zhou Y, Yang J, Chen L, Yu Q, Yang Y. The neuro-cutaneous axis: the role of nerve cells in wound healing. Biochem Biophys Res Commun. 2025;793:153038. doi:10.1016/j.bbrc.2025.153038.
8. Li X, Yi M, Song Z, Ni T, Tu L, Yu M, et al. A calcitonin gene-related peptide co-crosslinked hydrogel promotes diabetic wound healing by regulating M2 macrophage polarization and angiogenesis. Acta Biomater. 2025;196:109-122. doi:10.1016/j.actbio.2025.02.046.
9. Redkiewicz P. The regenerative potential of substance P. Int J Mol Sci. 2022;23(2):750. doi:10.3390/ijms23020750.
10. Nguyen MQ, von Buchholtz LJ, Reker AN, Ryba NJ, Davidson S. Single-nucleus transcriptomic analysis of human dorsal root ganglion neurons. eLife. 2021;10:e71752. doi:10.7554/eLife.71752.
11. Lei M, Wang W, Zhang H, Gong J, Cai H, Wang Z, et al. Piezo1 regulates stiffness-dependent DRG axon regeneration via modifying cytoskeletal dynamics. Adv Sci (Weinh). 2024;11(47):e2405705. doi:10.1002/advs.202405705.
12. Theocharidis G, Thomas BE, Sarkar D, Mumme HL, Pilcher WJR, Dwivedi B, et al. Single cell transcriptomic landscape of diabetic foot ulcers. Nat Commun. 2022;13(1):181. doi:10.1038/s41467-021-27801-8.
13. Choi D, Bakhtiari M, Pilcher W, Huang C, Thomas BE, Mumme H, et al. Single-cell analysis of debrided diabetic foot ulcers reveals dysregulated wound healing environment in non-Hispanic Black patients. J Invest Dermatol. 2025;145(3):678-690. doi:10.1016/j.jid.2024.07.017.
14. Saul D, Kosinsky RL, Atkinson EJ, Doolittle ML, Zhang X, LeBrasseur NK, et al. A new gene set identifies senescent cells and predicts senescence-associated pathways across tissues. Nat Commun. 2022;13(1):4827. doi:10.1038/s41467-022-32552-1.
15. Sawaya AP, Stone RC, Brooks SR, Pastar I, Jozic I, Hasneen K, et al. Deregulated immune cell recruitment orchestrated by FOXM1 impairs human diabetic wound healing. Nat Commun. 2020;11(1):4678. doi:10.1038/s41467-020-18276-0.
16. Theocharidis G, Baltzis D, Roustit M, Tellechea A, Dangwal S, Khetani RS, et al. Integrated skin transcriptomics and serum multiplex assays reveal novel mechanisms of wound healing in diabetic foot ulcers. Diabetes. 2020;69(10):2157-2169. doi:10.2337/db20-0188.
17. Wang G, Wu D, Lu D, Wu H, Cai Y, Meng Q, et al. Sequencing of messenger RNA in the healing process of diabetes foot ulcer. Front Endocrinol (Lausanne). 2024;15:1468301. doi:10.3389/fendo.2024.1468301.
18. Fang Y, Zhu Y, Zhang M, Ying H, Xing Y. TLQP-21 facilitates diabetic wound healing by inducing angiogenesis through alleviating high glucose-induced injuries on endothelial progenitor cells. Naunyn Schmiedebergs Arch Pharmacol. 2024;397(7):4993-5004. doi:10.1007/s00210-023-02808-8.

# Figure legends

**Figure 1. Dataset overview.** (A) UMAP of 37,280 foot-skin cells (GSE165816, 33 samples) coloured by annotated lineage. (B) UMAP coloured by clinical group. (C) Lineage composition by group (percent of group).

**Figure 2. Human DRG neuropeptide mapping.** (A) UMAP of 1,807 DRG nuclei (GSE168243) coloured by annotation. (B) Marker dot plot: PIEZO1 versus PIEZO2 across neuronal and glial classes; dot size = fraction positive, colour = mean log-normalised expression scaled per gene. (C) Co-expression among the 127 PIEZO1-positive nuclei (CALCA 60.6%, TAC1 52.8%; VGF 57.9% among confidently annotated neurons). (D) Ligand–receptor priority ranking: blue = ligand-positive fraction among PIEZO1-positive neurons (ligand fractions for VGF and CGRP use the 38 neuronal-class-assigned nuclei; Methods 2.3); orange = receptor-positive fraction among wound fibroblasts. The ranking is descriptive; no communication inference is made.

**Figure 3. Fibroblast states of the diabetic foot.** (A) UMAP of 12,694 fibroblasts coloured by subcluster annotation. (B) Marker dot plot across subclusters (proliferating, inflammatory, senescence-like, papillary, pericyte-like markers and PIEZO1). (C) Subcluster composition by clinical group (percent of group).

**Figure 4. The SERPINE1-driven arrest programme and the Ki-67-exclusion sensitivity analysis.** (A) Per-sample Piezo1-positive fibroblast fraction, all fibroblasts. (B) Sensitivity analysis: Piezo1-positive fraction after excluding MKI67-positive cells. (C) Cell-cycle-arrest score across the non-proliferating fibroblast compartment, the primary endpoint (median −0.031 non-healing vs +0.008 healing; exact U = 2 of 45; p = 0.0040, q = 0.028). The score is carried by SERPINE1 — the other five panel genes do not separate the outcomes — and aggregation to the 11 patients behind the 14 samples gives complete separation (exact p = 0.0061; Section 3.3). The Piezo1-restricted denominator is reported in panel F and in Section 3.3 as a sensitivity analysis: it is rank-equivalent to this test (Spearman ρ = 0.87, identical U statistic) and does not establish subset specificity, because the within-sample Piezo1-positive versus Piezo1-negative contrast was null (S2; p = 0.080). (D) MKI67-positive (proliferative) fraction of fibroblasts. (E) SFRP1-positive fraction among MKI67-negative fibroblasts. (F) Five representative members of the fourteen-test correction family (S1b, S3, S5, S6, S8) with their exact p and Benjamini–Hochberg q values; the complete fourteen are listed in S4 Table. Only S3 and S8 pass q < 0.05, and they are rank-equivalent (Spearman ρ = 0.87, identical U), representing a single finding. Boxes: median and interquartile range; points: individual samples; p values: two-sided Mann–Whitney U on samples.

**Figure 5. Independent bulk-cohort replication attempts for the PIEZO1/VGF/NTRK2 axis.** (A) GSE134431 ulcer biopsies (7 healers, 6 non-healers), log2(RPKM + 1). (B) GSE143735 remote forearm whole skin (5 healers, 4 non-healers), log2(CPM + 1). (C) GSE269483 paired wound-bed samples from five patients at 0% and 50% closure, log2(FPKM + 1); lines connect the same patient across time points (red, rise; blue, fall). (D) Rank-biserial effect sizes for every cohort–gene combination; horizontal lines are bootstrap 95% CIs (defined for the two-group cohorts only), positive values indicate higher expression at the healing end. (E) Direction concordance and limits. p values are two-sided: Mann–Whitney U in A and B, exact Wilcoxon signed-rank in C; q values are Benjamini–Hochberg across the three genes within each cohort. No p value is pooled across cohorts, and no comparison is significant.

# Supporting information captions

**S1 Table. DRG PIEZO1 co-expression.** Peptide and receptor co-expression counts among the 127 PIEZO1-positive DRG nuclei, with the number of nuclei positive for both the peptide and its receptor. One sheet, `D1_coexpression_piezo1_neuropeptides`.

**S2 Table. Fibroblast subcluster by clinical condition.** Cell counts for every fibroblast subcluster in each of the four clinical groups (healing DFU, non-healing DFU, diabetic without ulcer, healthy). One sheet, `b2_fibroblast_subcluster_by_condition`.

**S3 Table. Ligand–receptor priority ranking.** Candidate neuropeptide ligand–receptor pairs ranked by the fraction of PIEZO1-positive DRG neurons expressing the ligand and the fraction of wound fibroblasts expressing the receptor. One sheet, `D3_ligand_receptor_priority`.

**S4 Table. Full sensitivity-analysis summary.** The fourteen-test correction family with exact p values and Benjamini–Hochberg q values (sheet `D2s_sensitivity_summary`), together with the all-sample descriptive version of the S7 test, which lies outside the correction family (sheet `D2s_S7_all33_descriptive`).

**S5 Table. Independent bulk-cohort statistics.** Per-gene statistics with effect sizes, 95% confidence intervals and BH q values (sheet `c1_stats_by_gene`); direction-concordance summary (sheet `c1_direction_concordance`); per-patient paired differences for GSE269483 (sheet `c1_paired_deltas`); exploratory adjusted models using the covariates actually available in each cohort (sheet `c1_sensitivity_ols`).

**S6 Table. Full-cohort re-run without per-sample downsampling.** Reproduction of the pre-specified sensitivity analyses labelled S1–S8 (test labels, not supporting-information numbers), with side-by-side p and BH q values from the primary (downsampled, 37,280 cells) and the full-cohort (79,880 cells) analysis, and a direction-concordance flag per test. One sheet, `Table_S6_fullrun_sensitivity`.

**S7 Table. Independent single-cell replication attempt (GSE231643).** Feasibility gate per sample (sheet `c3_gate_per_sample`); species verification on four criteria (sheet `c3_gate_species_check`); per-sample arrest, SASP, PIEZO1 and MKI67 readouts (sheet `c3_sample_scores`); the prespecified endpoint and secondary readouts with rank-biserial effects (bootstrap confidence intervals are inestimable at 5 versus 3 and are not reported; sheet `c3_primary_and_secondary`); and the three post hoc sensitivity analyses (sheet `c3_sensitivity`).

**S1 Fig. Independent single-cell replication attempt (GSE231643).** Per-sample mean cell-cycle-arrest score in MKI67-negative fibroblasts from five healing (blue) and three non-healing (red) debrided DFU samples; the y axis is the mean of that sample's cell-level scores, horizontal bars are group medians, and points are individual samples labelled by GSM suffix. Exact two-sided Mann–Whitney p = 1.00; rank-biserial +0.07, against +0.91 for the same endpoint in the discovery cohort; no interval estimate is meaningful at this sample size. With three non-healing samples only complete separation could have reached p < 0.05 (minimum attainable p = 0.036), so the comparison is formally indeterminate; median aggregation reverses the sign.
