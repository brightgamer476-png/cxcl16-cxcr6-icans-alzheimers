# What to show

## The one-slide answer

**The CXCL16–CXCR6 axis is shared between ICANS and Alzheimer's CSF. The T cells that use it are not.**

Open `results/figures/figure5_synthesis.png` first — it carries the whole argument on one page.

## The three numbers to say out loud

1. **Shared axis.** CXCL16–CXCR6 detected in **24 of 24** communication runs, stronger in disease than its own control in both cohorts (ICANS 0.041 vs IIH 0.092; MCI/AD 0.068 vs healthy 0.117 magnitude rank, lower = stronger).
2. **Distinct receiver.** The strongest edge ends on **Treg in ICANS** and **CD8 TEM in AD**, in 6 of 6 runs per condition.
3. **Distinct T cells.** CXCR6+ T cells in ICANS are **less** clonally expanded than CXCR6− (6.9% vs 19.8%), in **4 of 4** patients — polyclonal, against the clonal CD8 cells reported in AD.

## Figure order for the talk

| # | File | What it shows |
| --- | --- | --- |
| 1 | `figure5_synthesis.png` | The whole story: axis strength, sender/receiver, ablation, evidence ledger |
| 2 | `figure1_setup_signature.png` | Setup, CXCL16/CXCR6 localisation, ICANS DE, GSEA |
| 3 | `figure2_communication.png` | Communication across four conditions |
| 4 | `figure_tcr.png` | The clonality contrast — the clearest distinct mechanism |
| 5 | `figure_nichenet.png` | Ligand ranking; IL-18 lands in the top 10, as the papers predicted |
| 6 | `figure_spatial.png` | CXCL16 is myeloid in brain tissue, not only in CSF |
| 7 | `figure3_crossdisease.png` | Transfer into AD (honest negative) |
| 8 | `figure_stability.png` | How much of this survives dropping a patient |
| 9 | `figure_car.png` | Decision 3: which signature is CAR-clean |
| — | `figure_abundance.png`, `figure_protein_cxcl16.png`, `figure_ncm_rescue.png`, `figure_harmony.png` | Supplementary |

Full write-up: `results/REPORT.md` and `results/CXCL16_CXCR6_CSF_report.pdf` (18 pages, every figure included).

## Questions you will get, and the answers

**"Did you run CellChat and NicheNet, like the papers?"**
NicheNet yes — against NicheNet's own published prior model, reimplemented in Python, because this machine has no R. CellChat no: LIANA+ was used, including its CellChat scorer. Both are stated as substitutions in the report.

**"Is the signature real?"**
Its *direction* is: every gene's bootstrap interval excludes zero and 98–100% of resamples agree on sign. Its *significance* is fragile: FDR survives only a minority of resamples with n=5 (35–58% here, 38–78% when the pipeline was rebuilt from scratch). Report it as a direction, not a gene list.

**"Does the axis drive the disease?"**
No, and this is tested. Removing CXCL16–CXCR6 from the interaction database changes the disease-vs-control difference by **1%** (124 → 123 extra strong myeloid→T pairs in ICANS). The axis is one edge in a broader shift.

**"Did you check it reproduces?"**
Yes — the whole pipeline was rerun from the raw GEO deposits with every processed object deleted first, including a re-parse of the 1.1 GB Piehl matrix. 3 h 23 min, all 22 steps completed. Of 24 automatically checked numbers, **21 reproduced exactly**. The 3 that moved were IL-18's rank inside a cluster of near-ties (3 → 7, where consecutive ligands differ in the fifth decimal), the bootstrap selection window (35–58% → 38–78%), and Harmony's mixing score in the third decimal. **No cell type, direction, signature gene, or conclusion changed.** Section 4.1 of the report has the table.

**"Does the ICANS signature transfer to AD?"**
Not at the gene level. The directions match the pre-stated expectation but no patient-level test is significant. The axis-level finding transfers; the gene-level signature does not.

**"Why so few significant genes in AD?"**
Patients are the replicate here; Piehl used cell-level MAST, which is far more liberal. Tier A concordance against their published tables is Spearman 0.61–0.75, so the reanalysis agrees with them in direction even though patient-level FDR is sparse.

## What changed in this pass

Nine steps from the project guide that the previous run left open are now done: TCR repertoire, Visium HD spatial, NicheNet, the CXCL16–CXCR6 ablation, downsampling robustness, leave-one-out and bootstrap stability, the protein link, propeller abundance, and the Harmony embedding.

One **correction**: the previous report said the ICANS matrix has no CAR transcript. It does — `msgv_fmc63_28z` and `pELPs_19_BBz`, in 1,948 cells. That made the guide's Decision 3 testable, and the answer matters: **the count-threshold core signature is CAR-linked (d = 0.50, 5/5 patients) while the module-score core is not.**

## Say these limitations out loud

- Pilot study. 5 ICANS patients; several tests sit at their minimum attainable p-value, so unanimous direction is the evidence, not the p-value.
- Expression is not signalling. LIANA and NicheNet infer potential communication.
- No CAR-T non-ICANS control exists, so ICANS cannot be separated from CAR-T treatment.
- The spatial adjacency claim is **untestable** here: the section carries ~14 CXCR6 UMIs. CXCL16 is also *not* choroid-plexus-enriched in this section, against expectation.
- Non-classical monocytes are not recoverable in the AD deposit, so that comparison stays open.
- Protein assays (ELISA, Olink, SomaScan) are not poolable — only direction is comparable.
