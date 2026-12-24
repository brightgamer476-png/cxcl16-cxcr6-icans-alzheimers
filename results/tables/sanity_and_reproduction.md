# Sanity gate and published-finding checks

## Localisation

Passed in both datasets.

- CXCL16 is highest in dendritic cells, then classical monocytes.
- CXCR6 is T-lineage restricted. ICANS top shared labels: Treg, CD8 TEM, CD4 TEM.
- AD top shared label is CD8 TEM, then NK. The unmapped `other` group is mostly MAIT, ILC3, and gamma-delta T cells and also has high CXCR6. Myeloid CXCR6 is low.

Tables: `cxcl16_cxcr6_localisation.csv`, `02_sanity_gate.json`.

## Two published findings per paper

### Lu et al., ICANS CSF

1. CXCR6 is up in ICANS effector T cells. Recovered: CD4 TEM log2FC 2.17, FDR 0.005; CD8 TEM log2FC 0.95, FDR 0.014.
2. CXCL16 is a myeloid ligand. Recovered by localisation and by ICANS classical-monocyte DE (CXCL16 down).

### Piehl et al., AD / cognitive impairment CSF

1. CXCR6 is up in impaired CD8 T / CD8 TEM cells. Direction recovered in patient-level CD8 TEM DE (log2FC 0.33, p 0.088, FDR 0.81). FDR recovery failed.
2. Tregs and monocytes are among the most dysregulated types. Piehl S4 cell-level MAST ranks Tregs, classical monocytes, and non-classical monocytes first. This patient-level reanalysis ranks CD4 TEM, CD8 TEM, then classical monocyte by nominal p < 0.05. Treg is fourth. Non-classical monocytes were not recovered by CellTypist.

## Why the AD FDR table is almost empty

The pipeline was debugged before the transfer result was kept:

- AD GEO counts are fractional. DESeq2 already rounds them to integers.
- AD age is now centered and scaled. Age and sex are in the AD model.
- After those fixes, AD still has one FDR hit: C5orf56 in CD4 TEM.
- Patient-level Mann-Whitney checks keep the same directions: CXCR6 up in CD8 TEM and Treg, IL32 up in Treg, APOC1 down in classical monocytes. None are significant.

Piehl treated cells as replicates. This assignment forbids that. The empty FDR table is a power and method difference, not an unrun DE step.

Tier A is the defensible cross-disease check: Spearman concordance against Piehl S4/S5 is high (median S4 rho 0.70; S5 CD8 TEM rho 0.74).
