from __future__ import annotations

# CellTypist Immune_All_Low labels collapsed onto the frozen shared set.
CELLTYPIST_TO_SHARED = {
    "Tcm/Naive helper T cells": "CD4 T",
    "Tem/Effector helper T cells": "CD4 TEM",
    "Tcm/Naive cytotoxic T cells": "CD8 T",
    "Tem/Temra cytotoxic T cells": "CD8 TEM",
    "Tem/Effector cytotoxic T cells": "CD8 TEM",
    "Tregs": "Treg",
    "Regulatory T cells": "Treg",
    "NK cells": "NK",
    "CD16+ NK cells": "NK",
    "CD16- NK cells": "NK",
    "Classical monocytes": "classical monocyte",
    "Non-classical monocytes": "non-classical monocyte",
    "Intermediate macrophages": "classical monocyte",
    "DC": "dendritic cell",
    "DC1": "dendritic cell",
    "DC2": "dendritic cell",
    "pDC": "dendritic cell",
    "Migratory DCs": "dendritic cell",
    "B cells": "B/plasma",
    "Plasma cells": "B/plasma",
    "Plasmablasts": "B/plasma",
    "Age-associated B cells": "B/plasma",
    "Memory B cells": "B/plasma",
    "Macrophages": "classical monocyte",
    "Alveolar macrophages": "classical monocyte",
    "Erythrophagocytic macrophages": "classical monocyte",
    "Mono-mac": "classical monocyte",
    "Type 1 helper T cells": "CD4 T",
    "Type 2 helper T cells": "CD4 T",
    "Type 17 helper T cells": "CD4 T",
    "Follicular helper T cells": "CD4 T",
    "CD16- NK cells": "NK",
    "CD16+ NK cells": "NK",
    "Regulatory T cells": "Treg",
    "Tem/Trm cytotoxic T cells": "CD8 TEM",
}


MARKER_GENES = {
    "CD4 T": ["CD3D", "CD4", "IL7R"],
    "CD8 T": ["CD3D", "CD8A", "CD8B"],
    "CD4 TEM": ["CD4", "GZMA", "CCL5"],
    "CD8 TEM": ["CD8A", "GZMB", "NKG7"],
    "Treg": ["FOXP3", "IL2RA", "CTLA4"],
    "NK": ["NKG7", "GNLY", "KLRD1"],
    "classical monocyte": ["CD14", "LYZ", "S100A8"],
    "non-classical monocyte": ["FCGR3A", "MS4A7", "LST1"],
    "dendritic cell": ["FCER1A", "CST3", "CLEC10A"],
    "B/plasma": ["MS4A1", "CD79A", "MZB1"],
    "axis": ["CXCL16", "CXCR6"],
}


def collapse_label(fine_label: str) -> str | None:
    if fine_label in CELLTYPIST_TO_SHARED:
        return CELLTYPIST_TO_SHARED[fine_label]
    text = str(fine_label).lower()
    if "treg" in text or "regulatory t" in text:
        return "Treg"
    if "nk" in text:
        return "NK"
    if "non-classical" in text or "nonclassical" in text:
        return "non-classical monocyte"
    if "macrophage" in text or "mono-mac" in text or "classical monocyte" in text or "cd14" in text:
        return "classical monocyte"
    if "dc" in text or "dendritic" in text:
        return "dendritic cell"
    if "plasma" in text or text.startswith("b cell") or " b cell" in text:
        return "B/plasma"
    if "cytotoxic" in text or "cd8" in text:
        if "tem" in text or "temra" in text or "effector" in text:
            return "CD8 TEM"
        return "CD8 T"
    if "helper" in text or "cd4" in text:
        if "tem" in text or "effector" in text:
            return "CD4 TEM"
        return "CD4 T"
    return None
