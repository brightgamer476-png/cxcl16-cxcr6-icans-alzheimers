# CXCL16–CXCR6 in ICANS and Alzheimer's CSF

Cross-disease analysis of CXCL16–CXCR6-mediated immune cell communication and T-cell activation in CAR-T neurotoxicity and Alzheimer's disease.

Report date: 23 December 2026. Every number below comes from the pipeline in this repository and is traceable to a file in `results/tables/`.

---

## 1. Headline

**The CXCL16–CXCR6 axis is shared between the two diseases. The T cells that use it are not.**

Three findings carry that sentence:

1. **Shared ligand–receptor axis.** CXCL16–CXCR6 was detected in 24 of 24 independent communication runs and is stronger in disease than in its own control in *both* cohorts (ICANS mean magnitude rank 0.041 vs IIH 0.092; MCI/AD 0.068 vs healthy 0.117).
2. **Distinct receiver.** The strongest CXCL16–CXCR6 edge ends on **Treg** in ICANS and on **CD8 TEM** in AD, consistently in 6 of 6 runs per condition.
3. **Distinct T-cell behaviour.** CXCR6+ T cells in ICANS CSF are *less* clonally expanded than their CXCR6− counterparts in 4 of 4 patients (6.9% vs 19.8% of cells in expanded clones) — a polyclonal population, against the clonally expanded CD8 cells that Piehl and Su report in AD.

This is a pilot. The ICANS cohort is 5 patients, the signature's statistical significance is fragile under resampling even though its direction is not, and no causal claim is made anywhere.

---

## 2. What was analysed

Processed public deposits only. No FASTQ reprocessing.

| Cohort | Accession | Comparison | Patients | Cells |
| --- | --- | --- | --- | --- |
| ICANS | GSE269379, Lu et al. 2025 | ICANS onset vs IIH | 5 vs 4 | 8,661 |
| AD / cognitive impairment | GSE200164, Piehl et al. 2022 | MCI/AD vs healthy | 14 vs 45 | 70,391 |
| ICANS spatial | GSE269379, GSM8968967 | Visium HD, one section | 1 | 291,208 bins (8 µm) |
| ICANS TCR | GSE269379 | 10x V(D)J, 7 libraries | 5 ICANS + 3 IIH | 6,493 T cells with a TCR |

Shared labels: CD4 T, CD8 T, CD4 TEM, CD8 TEM, Treg, NK, classical monocyte, non-classical monocyte, dendritic cell, B/plasma. Annotation used CellTypist Immune_All_Low collapsed to that set.

| Shared label | ICANS cells | AD cells |
| --- | --- | --- |
| CD4 T | 444 | 13,340 |
| CD8 T | 0 | 406 |
| CD4 TEM | 2,595 | 15,951 |
| CD8 TEM | 2,552 | 23,183 |
| Treg | 1,799 | 1,731 |
| NK | 74 | 2,278 |
| classical monocyte | 890 | 2,827 |
| non-classical monocyte | 0 (59 after rescue) | 0 |
| dendritic cell | 295 | 9,509 |
| B/plasma | 12 | 218 |
| other | 0 | 948 |

Frozen thresholds: FDR 0.05, |log2FC| 0.25, minimum 10 cells, seed 42. AD DE used `~ condition + sex + age` with age centred and scaled; ICANS DE used `~ condition`, because the public ICANS deposit carries no per-patient age or sex.

---

## 3. Correction to the previous report

The earlier version of this report stated that **"the public ICANS matrix has no CAR transcript."** That was wrong, and it was a feature-name lookup miss rather than a property of the deposit.

GSE269379 carries two CAR construct features under vendor names:

- `msgv_fmc63_28z` — MSGV vector, FMC63 scFv, CD28–ζ CAR
- `pELPs_19_BBz` — CD19, 4-1BB–ζ CAR

They mark **1,948 cells (22.5%)**, rising to 63% of ICANS Tregs and ~31% of ICANS CD8 TEM, against ~1% in IIH controls, which is the expected background. The config's candidate list has been corrected and substring patterns added (`config/config.yaml`, `py/functions/genes.py`).

This matters because it makes the guide's **Decision 3** testable instead of assumed — see section 6.

---

## 4. Sanity gate and reproduction

Passed in both datasets.

- CXCL16 is highest in dendritic cells, then classical monocytes.
- CXCR6 is on T-lineage cells. In ICANS the highest shared labels are Treg and CD8 TEM; in AD, CD8 TEM and NK. The AD unmapped "other" group is mostly MAIT / ILC / γδ T cells and also carries high CXCR6. Myeloid CXCR6 is low.

| Paper | Planned check | Result |
| --- | --- | --- |
| Lu et al. | CXCR6 up in ICANS effector T cells | Recovered. CD4 TEM log2FC 2.17, FDR 0.005. CD8 TEM log2FC 0.95, FDR 0.014. |
| Lu et al. | CXCL16 is a myeloid ligand | Recovered by localisation, and independently confirmed in tissue (section 7). |
| Lu et al. | CXCR6+ cells are not strongly clonally expanded | Recovered. See section 5. |
| Piehl et al. | CXCR6 up in impaired CD8 TEM | Direction recovered. log2FC 0.33, 95% CI −0.05 to 0.71, p 0.088, FDR 0.81. FDR recovery failed. |
| Piehl et al. | Tregs and monocytes among the most dysregulated types | Partial. Patient-level nominal ranking is CD4 TEM, CD8 TEM, classical monocyte, Treg. Piehl's cell-level MAST ranked Tregs and monocytes first. |
| Piehl et al. | CSF CXCL16 protein tracks neurodegeneration | Recovered from their S6 tables. See section 8. |

**Tier A concordance** against Piehl's published tables, which does not depend on our sparse AD FDR table:

| Comparison | Spearman rho | Same-direction fraction |
| --- | --- | --- |
| S4 CD8+ T cells vs AD CD8 TEM | 0.75 | 0.78 |
| S4 Tregs vs AD Treg | 0.64 | 0.74 |
| S4 classical monocytes vs AD classical monocyte | 0.65 | 0.75 |
| S5 CD8 TEM vs AD CD8 TEM | 0.74 | 0.79 |
| S5 Treg vs AD Treg | 0.67 | 0.74 |
| S5 CD14 Mono vs AD classical monocyte | 0.61 | 0.72 |

Median Spearman versus S4: 0.70. The ICANS core set is enriched in Piehl's T-cell rankings (S5 CD8 TEM NES 1.49, FDR 0.040).

### 4.1 End-to-end rebuild from the raw deposits

The pipeline was rerun from scratch on 23–24 December 2026 (3 h 23 min). All six processed objects were **deleted first**, so nothing was reused: the 1.1 GB Piehl counts matrix was re-parsed, both datasets re-QC'd, and every annotation, model and permutation regenerated from the GEO deposits alone. All 22 analysis steps completed.

Of 24 numbers checked automatically by `py/21_verify.py`, **21 reproduced exactly** and 3 moved:

| Number | First run | Rebuild | Why |
| --- | --- | --- | --- |
| IL18 ligand-activity rank | 3 of 110 | 7 of 110 | Ranks 2–10 differ in the 4th–5th decimal of Pearson; the cluster reorders, membership does not |
| Bootstrap selection window | 35–58% | 38–78% | Different resampling draws; the rebuild was marginally *more* stable |
| Harmony mixing after correction | 0.326 | 0.324 | Iterative embedding, third decimal |

**Nothing that carries a conclusion changed.** Identical across both runs: every cell type identity (ICANS sender dendritic → receiver Treg; AD dendritic → CD8 TEM), every effect direction, the signature gene list, the 24/24 communication robustness detections, the CAR verdicts, the spatial correlation and its negative choroid result, the TCR expansion result in 4/4 patients, the propeller FDRs, and the 59-vs-0 non-classical monocyte count.

The three checks above were written as exact-equality assertions against one run, which is the wrong test for a ranking of near-ties and for resampling noise; they now assert the finding with a tolerance. **The rebuild was then rolled back** and the tables, figures and numbers shipped here are all from the single original run, so the report and every figure stay internally consistent with one set of outputs.

---

## 5. Objective 1 — the ICANS CXCR6+ T-cell signature

### 5.1 Differential abundance (propeller)

Replaces the earlier Mann-Whitney substitution with the method the guide specifies: variance-stabilising transform of per-patient proportions, linear model per cell type, limma empirical-Bayes moderation across cell types. AD now carries age and sex, as required.

| Dataset | Cell type | Coefficient | p | FDR | Case mean | Control mean |
| --- | --- | --- | --- | --- | --- | --- |
| ICANS | Treg | +0.513 | 0.0052 | 0.014 | 0.375 | 0.017 |
| ICANS | CD8 TEM | +0.330 | 0.0195 | 0.036 | 0.404 | 0.139 |
| ICANS | NK | −0.116 | 0.0007 | 0.006 | 0.001 | 0.018 |
| ICANS | dendritic cell | −0.152 | 0.0026 | 0.011 | 0.012 | 0.060 |
| ICANS | B/plasma | −0.047 | 0.0226 | 0.036 | 0.000 | 0.003 |
| ICANS | CD4 T | −0.429 | 0.0446 | 0.059 | 0.004 | 0.257 |
| AD | NK | +0.040 | 0.0429 | 0.214 | 0.048 | 0.032 |

Nothing survives FDR in AD. The direction agreement with the old Mann-Whitney is Spearman 0.86 (ICANS) and 0.80 (AD), so this is a better-calibrated version of the same result, not a different one.

### 5.2 Signatures

Exclusions: CXCR6, CAR features, mitochondrial, ribosomal and cell-cycle genes.

- **Count threshold (CXCR6 > 0)** — core: ADAM19, CCR2, CD40LG, CKLF, GPRIN3, SNX9, GZMA; activation: ICOS.
- **Continuous CXCR6 module, patient median split** — core: ITGAE, RGS1, ITGA1, CCR5, CXCR3, ZNF683; activation: CD69.

The two core lists have Jaccard overlap 0. Both are reported. The Su TRM set is enriched in both rankings (count NES 1.75 FDR 0; module NES 1.70 FDR 0).

### 5.3 TCR repertoire (Step 1.6) — new

87.9% of ICANS T cells carry a productive TCR (6,493 of 7,390). Clonotypes were called on the paired CDR3 amino acid sequence.

**CXCR6+ T cells are less clonally expanded than CXCR6− T cells in every patient tested:**

| Metric | CXCR6+ | CXCR6− | Patients lower in CXCR6+ | Wilcoxon p |
| --- | --- | --- | --- | --- |
| % cells in expanded clones (≥2) | 6.9% | 19.8% | 4 / 4 | 0.125 |
| Clonality (1 − evenness) | 0.007 | 0.034 | 4 / 4 | 0.125 |

With 4 paired patients, 0.125 is the smallest attainable two-sided Wilcoxon p, so the direction being unanimous is the result; the p-value cannot go lower at this n.

Repertoire richness is higher at ICANS onset than in IIH controls (mean Chao1 27,756 vs 8,083, p 0.39), the direction Lu et al. report.

This is the clearest **distinct** mechanism in the project: a polyclonal CXCR6+ population in ICANS, against clonally expanded CD8 cells in AD.

### 5.4 Stability (Section 11.5) — new

Leave-one-patient-out and 48 converged bootstrap resamples.

| Cell type | Top-100 DE genes retained | Spearman log2FC vs full | Jaccard of FDR set |
| --- | --- | --- | --- |
| CD4 TEM | 84.0% | 0.988 | 0.74 |
| CD8 TEM | 85.4% | 0.989 | 0.72 |
| Treg | 86.8% | 0.967 | 0.70 |
| classical monocyte | 79.4% | 0.960 | 0.52 |

The disease DE is stable. The **signature** is a different story:

| Gene | LOPO retention | Bootstrap selection | Bootstrap log2FC (95% PI) | Same sign |
| --- | --- | --- | --- | --- |
| GZMA | 0.40 | 0.58 | 0.37 (0.27 to 0.48) | 100% |
| ADAM19 | 0.40 | 0.48 | 0.72 (0.54 to 0.93) | 100% |
| SNX9 | 0.20 | 0.48 | 1.07 (0.75 to 1.39) | 100% |
| CKLF | 0.40 | 0.44 | 0.42 (0.25 to 0.65) | 100% |
| CCR2 | 0.40 | 0.40 | 0.59 (0.13 to 1.00) | 98% |
| GPRIN3 | 0.20 | 0.40 | 0.38 (0.33 to 0.47) | 100% |
| ICOS | 0.40 | 0.40 | 0.51 (0.28 to 0.69) | 100% |
| CD40LG | 0.60 | 0.35 | 0.52 (0.28 to 0.87) | 100% |

**The direction and effect size of every signature gene are stable — all bootstrap intervals exclude zero and 98–100% of resamples agree on sign — but FDR significance survives only a minority of resamples (35–58% here, 38–78% on an independent rebuild).** With 5 patients, which genes clear the threshold depends on which patients are in the sample, and the window itself shifts with the draws. Report the signature as a direction, not as a fixed gene list.

---

## 6. Decision 3 — is the core signature CAR-independent? (new)

The guide requires that a signature must not depend on CAR transcripts if it is to transfer to AD, where no CAR T cells exist. Now that the CAR features are detected, this is testable.

| Signature | Cohen's d (cell level) | Patients higher in CAR+ | Patient p | Verdict |
| --- | --- | --- | --- | --- |
| count core | +0.50 | 5 / 5 | 0.0625 | **CAR-linked** |
| count activation | +0.15 | 5 / 5 | 0.0625 | ambiguous |
| module core | −0.06 | 2 / 5 | 1.00 | **CAR-independent** |
| module activation | +0.03 | 3 / 5 | 0.44 | ambiguous |

With 5 paired patients the smallest attainable Wilcoxon p is 0.0625, so no test here can reach FDR < 0.05; the judgement rests on effect size and on whether every patient moves the same way.

**Conclusion: the count-threshold core signature tracks the CAR and its transfer to AD is confounded. The module-score core signature does not, and is the one that should be transferred.** This reverses which signature should be treated as primary for Objective 3, and it is a better explanation for the weak transfer result than noise alone.

CXCR6+ T cells are also enriched for the CAR (51.1% vs 33.6% of CXCR6− T cells; cell-level Fisher OR 2.06, p 1.8e−29; patient-level Wilcoxon p 0.125, n=4). The cell-level test is anti-conservative and is reported only for completeness.

---

## 7. Objective 2 — communication

### 7.1 Who talks to whom

LIANA+ (rank aggregate and the CellChat scorer) on four conditions. R CellChat itself was not run: no R toolchain exists on this machine, and `harmonypy`/CellChat compilation both require a C++ compiler that is absent. This is a substitution, stated plainly.

Across 24 runs (4 conditions × 2 downsample sizes × 3 seeds):

| Condition | CXCL16–CXCR6 detected | Mean magnitude rank | Sender | Receiver |
| --- | --- | --- | --- | --- |
| ICANS | 6 / 6 | 0.041 | dendritic cell | **Treg** |
| IIH | 6 / 6 | 0.092 | classical monocyte | CD8 TEM |
| MCI/AD | 6 / 6 | 0.068 | dendritic cell | **CD8 TEM** |
| Healthy | 6 / 6 | 0.117 | dendritic cell | CD8 TEM |

The pair is stronger in disease than control in both cohorts, and the receiver differs between diseases. Top-50 interaction sets are 90–97% Jaccard-stable across seeds and downsample sizes (Step 2.5.1).

### 7.2 Does CXCL16–CXCR6 carry the network? (Step 2.3) — new

Su et al.'s trick: drop the pair from the resource and rerun.

| Comparison | Extra strong myeloid→T pairs in disease, full resource | After removing CXCL16–CXCR6 | Retained |
| --- | --- | --- | --- |
| ICANS vs IIH | 124 | 123 | 99% |
| MCI/AD vs healthy | 8 | 8 | 100% |

**The disease difference does not rest on CXCL16–CXCR6 alone.** The axis is one edge in a broader myeloid→T-cell shift, not the whole of it. Any claim that the axis *drives* neuroinflammation is unsupported by this analysis.

### 7.3 NicheNet ligand activity (Step 2.4) — new

NicheNet's published prior (Zenodo 3260758) with `predict_ligand_activities` reimplemented in Python: AUPR, AUROC and Pearson of each ligand's regulatory potential against the receiver's changed genes, over the receiver's expressed-gene background. Receiver = CXCR6+ T cells at ICANS onset (2,500 cells); 110 of 688 prior ligands are expressed in senders; 84 have a receptor expressed on the receiver.

| Gene set of interest | Top ligands with an expressed receptor | CXCL16 rank |
| --- | --- | --- |
| ICANS T-cell up vs IIH (999 genes, primary) | **IL18**, PECAM1, CD28, CALM1, ITGB7 | 25 of 110 |
| CXCR6+ vs CXCR6− up (12 genes) | CCL2, **CXCL16**, CD28, HMGB2, APP | **2 of 110** |
| Core + activation signature (8 genes) | CCL2, HMGB2, CD28, CD86, IL10 | 39 of 110 |

Two results worth saying out loud:

- **IL18 is a top-10 hit** (rank 3 of 110 here, Pearson 0.137, AUPR 0.245), is expressed in myeloid senders and has its receptor on the receiver. The guide named IL-18 as a candidate precisely because CXCL16+ myeloid cells co-express it in the ICANS brain. That prediction is borne out independently here. Do not quote the exact rank: ranks 2–10 of this gene set are separated by Pearson differences in the fourth and fifth decimal (IL18 0.13659, PECAM1 0.13655), and an independent rebuild of the whole pipeline put IL18 at rank 7 within the same cluster. "Top-10 myeloid ligand with its receptor on the receiver" is the claim that survives; "third" is not.
- **CXCL16 ranks 2nd** when the gene set is what actually separates CXCR6+ from CXCR6− cells — the contrast where the axis should show up — but only 25th against the broad disease gene set, which is consistent with section 7.2: real, but not dominant.

NicheNet's prior is biased toward well-studied ligands. Treat the ranking as hypotheses.

---

## 8. Spatial and protein support (new)

### 8.1 Visium HD, ICANS brain section GSM8968967 (Step 2.5.4)

CXCR6 is detected in only **14 bins of 291,208** at 8 µm — about 14 CXCR6 UMIs in the whole section — and that count does not change when bins are merged, so it is a property of the section and not of the binning. Analysis was therefore run at five scales (8–128 µm) with 64 µm primary, and all of them are reported.

| Result | Value |
| --- | --- |
| CXCL16 vs myeloid module (64 µm, 6,517 bins) | Spearman rho **0.247**, p 3e−91 |
| CXCL16 in myeloid-high vs myeloid-low bins | 0.293 vs 0.044, one-sided p ≈ 0 |
| CXCL16 vs choroid-plexus module | rho −0.067; TTR/FOLR1-high bins 0.130 vs 0.176 elsewhere, p 0.46 |
| CXCR6 adjacency to CXCL16 | **not testable** |

**CXCL16 is a myeloid ligand in tissue, not only in CSF** — the sanity gate confirmed in situ, in an independent assay. Two honest negatives go with it: CXCL16 is **not** enriched in the choroid-plexus module in this particular section, which the guide expected; and the "CXCL16+ myeloid cells next to CXCR6+ T cells" adjacency claim **cannot be confirmed or refuted** on this deposit, because the section carries too little CXCR6. A nominal adjacency signal appears only at the coarsest 128 µm bin and is not consistent across scales, so it is not claimed.

### 8.2 CSF CXCL16 protein (Step 3.5)

Recomputed from Piehl's S6 partial correlations (adjusted for age and gender).

| Group | Platform | NFL | GFAP | UCHL1 | pTau181 |
| --- | --- | --- | --- | --- | --- |
| MCI-AD | Olink | **0.647** (p 0.0004) | **0.601** (p 0.0012) | **0.534** (p 0.0049) | **0.460** (p 0.018) |
| HC | Olink | 0.346 (p 0.0022) | 0.295 (p 0.0098) | 0.276 (p 0.016) | 0.202 (p 0.080) |
| AD only | Olink | −0.063 | −0.199 | −0.510 (p 0.022) | −0.010 |
| AD | SomaScan | 0.643 (NEFL) | — | — | — |
| MCI | SomaScan | 0.488 (NEFL) | — | — | — |

CSF CXCL16 protein rises with neurodegeneration markers in MCI-AD on both platforms; the AD-only Olink block reverses sign on a very small group. On the ICANS side Lu et al. report CSF CXCL16 rising with ICANS grade by ELISA, quoted rather than recomputed because the deposit carries no per-patient ELISA values.

**ELISA, Olink PEA and SomaScan are different assays on different cohorts. Only the direction is comparable, never the magnitude.** The SomaScan sheet stores its matrices with the numbers run together without separators, so its p-values could not be parsed.

---

## 9. Objective 3 — cross-disease transfer

### 9.1 Signature transfer into AD CD8 TEM

Primary score decoupler AUCell, patient-level Mann-Whitney, 100 expression-matched null sets, 14 vs 45 patients.

| Signature | MCI/AD | Healthy | Delta | Patient p | Null p |
| --- | --- | --- | --- | --- | --- |
| Count core AUCell | 0.138 | 0.135 | +0.0030 | 0.59 | 0.15 |
| Count activation AUCell | 0.039 | 0.042 | −0.0036 | 0.61 | 0.49 |
| Mean-score core, sensitivity | 0.557 | 0.537 | +0.020 | 0.29 | not rerun |
| Module core AUCell | — | — | −0.0068 | 0.35 | 0.07 |

Expected before looking: the core signature replicates in AD CD8 TEM; the activation signature does not.

Observed: the count-signature **directions** match that expectation; no patient-level test is significant; the module-score core does not transfer. Section 6 now supplies a reason to prefer the module core on principle, and it is the one that fails most clearly — so the honest reading is that **the gene-level signature does not transfer**, while the axis-level finding (section 7.1) does.

### 9.2 Shared versus distinct

| Category | Genes | Pathways | Ligand–receptor pairs |
| --- | --- | --- | --- |
| Shared | 0 | 5 | CXCL16–CXCR6 |
| ICANS-only | 3,312 | 26 | CD40LG–CD53, IL16–CD4 |
| AD-only | 1 | 18 | IL16–CD9 |

Shared pathways, all with negative NES in both diseases: KEGG antigen processing and presentation, graft-versus-host disease, leishmaniasis, *Staphylococcus aureus* infection, systemic lupus erythematosus.

Gene-level log2FC concordance is weak in CD8 TEM (rho 0.030, p 0.058) and modest in CD4 TEM (rho 0.165, p 3e−23). The gene table is ICANS-heavy because AD DE is almost empty after FDR correction — 1 gene, C5orf56 in CD4 TEM.

**Zero shared genes with one shared ligand–receptor pair is the finding, not a failure.** The two diseases converge on the axis and diverge on everything downstream of it.

---

## 10. Supplementary and negative results

### 10.1 Non-classical monocytes

CellTypist returned zero in both datasets, which blocked a planned Piehl comparison. A marker-based rescue (subcluster myeloid cells excluding pDC; relabel where the non-classical score exceeds the classical score **and** FCGR3A is detected in more cells than CD14) recovered **59 cells in ICANS** and **0 in AD**.

In the AD deposit, CD14 is detected in 80–100% of cells in every myeloid subcluster and no cluster has FCGR3A above CD14 (best ratio 0.87). The canonical CD14-low/CD16-high population is not separable in this data, which **explains** CellTypist's result rather than contradicting it. The Piehl non-classical monocyte comparison remains uncomputable here. The 59 ICANS cells are too few per patient for pseudobulk DE.

This relabelling was done after the main results were seen, so it lives in `*_rescued.h5ad` under `shared_label_rescued` and the frozen `shared_label` behind every headline result is untouched.

### 10.2 Harmony merged embedding

Now produced (the earlier run failed because current `harmonypy` needs a C++ compiler; version 0.0.10 is pure Python). 28,661 cells, 19,443 shared genes. The cross-dataset neighbour fraction rises from 0.088 to 0.326 after correction (0.324 on an independent rebuild).

**For visualisation only.** Disease and batch are perfectly confounded across these two deposits, Harmony removes that difference by design, and no statistic in this project is computed on these coordinates.

---

## 11. Figures

| File | Content |
| --- | --- |
| `figure5_synthesis.png` | **Start here.** Axis strength by condition, sender/receiver table, ablation, and the cross-disease evidence ledger |
| `figure1_setup_signature.png` | Setup, CXCL16/CXCR6 localisation, ICANS DE, GSEA |
| `figure2_communication.png` | Ligand–receptor communication |
| `figure3_crossdisease.png` | AUCell transfer and shared/distinct counts |
| `figure_tcr.png` | Clonal size classes, CXCR6+ vs CXCR6− expansion, repertoire richness |
| `figure_nichenet.png` | Ligand activity ranking and ligand–target potential |
| `figure_spatial.png` | Visium HD myeloid/CXCL16/choroid/T-cell/CXCR6 maps |
| `figure_car.png` | CAR distribution and the Decision 3 test |
| `figure_stability.png` | LOPO and bootstrap stability, communication robustness |
| `figure_abundance.png` | propeller differential abundance |
| `figure_protein_cxcl16.png` | CSF CXCL16 protein vs neurodegeneration markers |
| `figure_ncm_rescue.png` | Non-classical monocyte rescue |
| `figure_harmony.png` | Merged embedding before and after Harmony |
| `umap_icans.png`, `umap_ad.png` | Per-dataset annotation UMAPs |
| `dotplot_ligands_*.png` | Sender/receiver expression confirmation |

---

## 12. Limitations

Stated plainly, because several of them bound the conclusions:

1. **Small n.** 5 ICANS patients. Several key tests sit at their minimum attainable p-value (0.0625 at n=5, 0.125 at n=4); unanimous direction is the evidence, not the p-value.
2. **Signature significance is unstable.** Direction is stable in 98–100% of bootstraps; FDR significance survives only 35–58% (38–78% on an independent rebuild).
3. **The count core signature is CAR-linked**, so its transfer to AD is confounded. The CAR-clean module core does not transfer.
4. **No CAR-T non-ICANS control exists** in the deposit, so "ICANS" cannot be separated from "CAR-T treatment". IIH controls also differ in age and sex, and the public ICANS files carry no per-patient age or sex, so ICANS models are unadjusted.
5. **Expression is not signalling.** LIANA and NicheNet infer potential communication from co-expression. Nothing here demonstrates that a signal is sent or received.
6. **R CellChat and nichenetr were not run.** LIANA+ (including its CellChat scorer) and a Python reimplementation against NicheNet's own published prior were substituted, because no R toolchain or C++ compiler is available on this machine.
7. **The spatial adjacency claim is untestable** on this deposit, and CXCL16 is not choroid-plexus-enriched in this section.
8. **Non-classical monocytes are not recoverable** in the AD deposit.
9. **Protein assays are not poolable** across the two papers.
10. **AD patient-level FDR reproduction failed** (1 gene). Piehl used cell-level MAST; this project uses patients as replicates, which is the more conservative choice and the reason for the difference. Tier A concordance is the check that does not depend on it.
11. **Context-dependent biology.** Su et al. suggest CXCR6+ CD8 T cells may be protective in amyloid models while Lu et al. link CXCR6+ T cells to ICANS severity. Nothing here resolves that, and the axis should not be described as simply harmful or protective.

---

## 13. Planned versus done

| Planned outcome | What was done | Status |
| --- | --- | --- |
| Reproducible pipeline, pinned environment, frozen config | `config/config.yaml`, `requirements.lock.txt`, 20 numbered scripts, one-command run | Done |
| Shared annotation across datasets | CellTypist Immune_All_Low collapsed to the frozen label set | Done |
| Sanity gate and published-finding checks | Passed; CXCL16 myeloid, CXCR6 T-lineage; checks documented | Done |
| Differential abundance (propeller) | propeller reimplemented with limma empirical Bayes; AD carries age and sex | Done |
| Pseudobulk DE, patient as replicate | PyDESeq2; ICANS `~ condition`, AD `~ condition + sex + age` | Done |
| CXCR6+ vs CXCR6− signature, frozen exclusions | Count and module contrasts; both reported; they disagree | Done |
| GSEA Hallmark + KEGG + Su TRM | NES and FDR saved for all three | Done |
| **TCR analysis (Step 1.6)** | **Clonotypes, size classes, diversity, CXCR6+ vs CXCR6− paired** | **Done (new)** |
| Cell–cell communication on all 4 conditions | LIANA+ rank aggregate and CellChat scorer; dot plots | Done, substitution |
| **CXCL16–CXCR6 ablation (Step 2.3)** | **Resource rebuilt without the pair; disease contrast re-measured** | **Done (new)** |
| **NicheNet ligand activity (Step 2.4)** | **NicheNet prior + predict_ligand_activities in Python; 3 gene sets** | **Done (new)** |
| **Communication robustness (Step 2.5.1)** | **24 runs: 2 sizes × 3 seeds × 4 conditions; 90–97% stable** | **Done (new)** |
| **Spatial check (Step 2.5.4)** | **Visium HD at 5 scales; co-localisation positive, adjacency untestable** | **Done (new)** |
| AD transfer with AUCell and matched nulls | decoupler AUCell, patient Mann-Whitney, 100 nulls | Done |
| Tier A concordance vs Piehl S1–S6 | Spearman and GSEA; S4 and S5 are the main tables | Done |
| Shared / ICANS-only / AD-only deliverable | Genes, pathways and L–R pairs with effect sizes, CIs, FDRs | Done |
| **Stability: leave-one-out and bootstrap (Sec 11.5)** | **LOPO on 4 cell types + 48 bootstraps on the signature** | **Done (new)** |
| **Protein-level link (Step 3.5)** | **Piehl S6 recomputed; ICANS side quoted** | **Done (new)** |
| **Decision 3: CAR-independence** | **CAR features found and the test run; count core is CAR-linked** | **Done (new)** |
| **Harmony visualisation** | **harmonypy 0.0.10; before/after embedding with the confounding warning** | **Done (new)** |
| **Non-classical monocyte comparison** | **Marker rescue attempted: 59 in ICANS, 0 in AD; explained** | **Attempted, not recoverable** |
| Publication-quality figures | 15 figures, PDF and PNG, with n and test names | Done |
| AD reproduction of Piehl FDR hits | Direction recovered; FDR recovery failed after debugging | Partial |

Checklist file: `results/tables/planned_vs_done_checklist.csv`.

---

## 14. What this supports, and what it does not

**Supported by this analysis:**

- CXCL16–CXCR6 is reproducibly detectable in CSF in both diseases and is stronger in disease than in matched controls in both.
- CXCL16 is a myeloid-derived ligand in CSF and in ICANS brain tissue.
- The receiving T-cell compartment differs between the diseases, and the CXCR6+ T cells in ICANS are polyclonal where AD's are reported clonal.
- IL-18 is an independently predicted co-signal from the same myeloid senders.

**Not supported, and not claimed:**

- That CXCL16–CXCR6 causes ICANS or Alzheimer's pathology.
- That the axis drives the wider myeloid→T-cell network — removing it changes the disease contrast by 1%.
- That an ICANS-derived gene signature transfers to AD. It does not, at the gene level, in this data.
- Any clinical or therapeutic implication.
