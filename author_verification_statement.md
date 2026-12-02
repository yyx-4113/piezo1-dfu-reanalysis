# Author Verification Statement

**Manuscript**: Attenuated senescence-associated programmes in non-healing diabetic foot ulcer fibroblasts: a single-cell reanalysis with independent bulk validation (v0.5.1, 2026-12-02)

**Author**: Yongxin Yang (ORCID 0009-0004-9698-6552), The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China. 960856791@qq.com

I performed all analyses in this reanalysis personally, using only publicly deposited data (GSE168243, GSE165816, GSE134431, GSE143735, GSE269483), and I verified the following:

1. Every numerical claim in manuscript v0.5.1 was recomputed from the repository outputs and can be traced to a specific CSV file listed in `MANIFEST.md` (audit trail: per-sample QC tables, per-sample combined sensitivity table `D2s_per_sample_combined.csv`, sensitivity summary `D2s_sensitivity_summary.csv`, and the bulk-cohort tables `c1_stats_by_gene.csv`, `c1_paired_deltas.csv`, `c1_direction_concordance.csv`).

2. A previous draft (v0.1) contained one misattributed statistic (a p value from a senescence-score comparison incorrectly attached to a Piezo1-fraction comparison) and an incorrect sample-group count (12/8/8/5 instead of the GEO series-matrix values 11/8/9/5). Both were identified during an internal consistency audit on 2026-12-02 and corrected in v0.2. The corrected values were re-derived independently from the deposited per-sample tables.

3. The statistical unit throughout is the biological sample; no cell-level inference is performed. The Ki-67-exclusion sensitivity analysis (eight prespecified families expanding to fourteen tests, Benjamini–Hochberg corrected jointly) is reported in full, including non-significant results.

4. A second audit on 2026-12-02, performed while preparing v0.5.1, found that the two sensitivity tests surviving FDR control (S3, all non-proliferating fibroblasts; S8, Piezo1-positive fibroblasts) are rank-equivalent: on the 14 DFU samples the two per-sample scores correlate at Spearman ρ = 0.87 and both tests return p = 0.003996, meaning they represent one finding rather than two independent ones. The manuscript now states this explicitly and no longer attributes the difference to the Piezo1-positive subset; the within-sample subset contrast (S2) is reported as null (p = 0.080). The same audit removed one q value (0.052, previously assigned to S3) that could not be reproduced from any deposited output; the deposited value is q = 0.028 for both S3 and S8. The manuscript title was changed accordingly, from a Piezo1-subset claim to a compartment-level claim.

5. All known limitations (processed-only DFU data, per-sample downsampling under an 8-GB RAM constraint, soma-level DRG proxy, mRNA-based senescence scoring, rank-order ligand–receptor matching, cross-sectional design, five non-healing DFUs, and three bulk cohorts that did not replicate the candidate axis) are stated in the manuscript.

6. No new human subjects data were generated; all data are de-identified public depositions from studies with their own ethical approvals.

Yongxin Yang, 2026-12-02
