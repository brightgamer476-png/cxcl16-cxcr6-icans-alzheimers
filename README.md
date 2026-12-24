# CXCL16–CXCR6 cross-disease CSF analysis

Does the CXCL16–CXCR6 axis describe a shared cerebrospinal-fluid programme in ICANS and Alzheimer's / cognitive impairment, or the same chemokine pair used by different T cells in two different diseases?

**Answer from this pilot: the axis is shared, the T cells are not.**

- CXCL16–CXCR6 was detected in 24 of 24 communication runs and is stronger in disease than in its own control in both cohorts.
- The strongest edge ends on **Treg in ICANS** and **CD8 TEM in AD** (6 of 6 runs per condition).
- CXCR6+ ICANS T cells are *less* clonally expanded than CXCR6− (6.9% vs 19.8%, 4 of 4 patients) — polyclonal, against the clonal CD8 cells reported in AD.

This is a pilot / scoping analysis. Nothing here is a causal or clinical claim.

## Start here

1. `results/SHOW.md` — the one-slide answer, figure order, and the questions you will be asked
2. `results/figures/figure5_synthesis.png` — the whole argument on one page
3. `results/REPORT.md` — the full write-up
4. `results/CXCL16_CXCR6_CSF_report.pdf` — 18 pages, every figure included (also copied to your Desktop)
5. `results/tables/planned_vs_done_checklist.csv` — every planned outcome and its status

## Run it

Open the folder in VS Code, then:

```powershell
Set-ExecutionPolicy -Scope Process Bypass; .\setup_env.ps1
```

```powershell
.\run_pipeline.ps1
```

Select `.venv\Scripts\python.exe` as the interpreter (`Ctrl+Shift+P` → Python: Select Interpreter). To rerun one step:

```powershell
.\.venv\Scripts\python.exe .\py\10_tcr.py
```

Pinned versions are in `requirements.lock.txt`.

## Data

Processed public deposits only. No FASTQ reprocessing.

| Source | Accession | Used for |
| --- | --- | --- |
| Lu et al. 2025, *Genome Medicine* | [GSE269379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE269379) | ICANS CSF scRNA-seq, **scTCR-seq**, **Visium HD** |
| Piehl et al. 2022, *Cell* | [GSE200164](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200164) | AD / MCI CSF scRNA-seq |
| Piehl supplementary S1–S6 | `data/raw/papers/` | Tier A concordance and CSF CXCL16 protein |
| NicheNet prior model | [Zenodo 3260758](https://doi.org/10.5281/zenodo.3260758) | ligand activity prediction |

## Pipeline

| Step | Script | What it produces |
| --- | --- | --- |
| 0 | `py/00_download.py` | raw files present |
| 1 | `py/01_load_qc.py` | QC'd objects, CXCR6/CXCL16 present |
| 2 | `py/02_annotate.py` | shared labels, sanity gate |
| 3 | `py/03_pseudobulk_de.py` | pseudobulk DE tables |
| 4 | `py/04_signature.py` | core and activation signatures, GSEA |
| 5 | `py/05_communication.py` | LIANA+ rank aggregate and CellChat scorer |
| 6 | `py/06_score_transfer.py` | AUCell transfer into AD with matched nulls |
| 7 | `py/07_crossdisease.py` | shared / ICANS-only / AD-only deliverable |
| 9 | `py/09_tier_a.py` | concordance against Piehl S1–S6 |
| 10 | `py/10_tcr.py` | TCR clonotypes, diversity, CXCR6+ vs CXCR6− (Step 1.6) |
| 11 | `py/11_spatial.py` | Visium HD co-localisation and adjacency (Step 2.5.4) |
| 13 | `py/13_nichenet.py` | NicheNet ligand activity (Step 2.4) |
| 14 | `py/14_network_ablation.py` | CXCL16–CXCR6 ablation + robustness (Steps 2.3, 2.5.1) |
| 12 | `py/12_stability.py` | leave-one-out and bootstrap (Section 11.5) |
| 15 | `py/15_protein_cxcl16.py` | CSF CXCL16 protein link (Step 3.5) |
| 16 | `py/16_car.py` | CAR detection and the Decision 3 test |
| 17 | `py/17_abundance_propeller.py` | differential abundance by propeller (Step 1.1) |
| 18 | `py/18_ncm_rescue.py` | non-classical monocyte rescue |
| 19 | `py/19_harmony.py` | merged embedding, visualisation only |
| 8 | `py/08_figures.py` | figures 1–3 |
| 20 | `py/20_figures_extra.py` | TCR, stability and synthesis figures |
| — | `py/make_report_pdf.py` | renders `results/REPORT.md` + every figure to PDF |

## Analysis rules, frozen in `config/config.yaml`

- Patient is the unit of replication, never the cell.
- The two diseases are analysed separately and compared on effect sizes. Merged embeddings are for looking at only.
- Shared cell-type labels are used for every comparison.
- Signatures exclude CXCR6, CAR features, mitochondrial, ribosomal and cell-cycle genes.
- FDR 0.05, |log2FC| 0.25, minimum 10 cells, seed 42 — fixed before results were seen.
- AD models include age and sex, age centred and scaled. Public ICANS files carry no per-patient age or sex.

One config change was made after results were seen, and it is a bug fix rather than a threshold change: the CAR feature candidate list did not match the vendor names this deposit uses, so CAR features went undetected. See `config/config.yaml` and section 3 of the report.

## Limitations

1. **Pilot.** 5 ICANS patients. Several tests sit at their minimum attainable p-value (0.0625 at n=5), so unanimous direction is the evidence, not the p-value.
2. **Signature significance is unstable** under resampling (35–58% here, 38–78% on an independent rebuild) even though direction is not (98–100%).
3. **The count-threshold core signature is CAR-linked**, so its transfer to AD is confounded; the CAR-clean module core does not transfer.
4. **No CAR-T non-ICANS control** exists, so ICANS cannot be separated from CAR-T treatment.
5. **Expression is not signalling.** LIANA and NicheNet infer potential communication.
6. **R CellChat and nichenetr were not run** — no R toolchain or C++ compiler on this machine. LIANA+ (including its CellChat scorer) and a Python reimplementation against NicheNet's own published prior were used instead.
7. **Spatial adjacency is untestable** on this deposit (~14 CXCR6 UMIs in the section), and CXCL16 is not choroid-plexus-enriched there.
8. **Non-classical monocytes are not recoverable** in the AD deposit.
9. **Protein assays are not poolable** across the two papers; only direction is comparable.
10. **AD patient-level FDR reproduction failed** (1 gene). Piehl used cell-level MAST; this project uses patients as replicates. Tier A concordance is the check that does not depend on it.
