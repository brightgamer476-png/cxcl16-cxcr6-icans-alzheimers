from __future__ import annotations

import scanpy as sc


S_GENES = [
    "MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6",
    "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP", "HELLS", "RFC2", "RPA2", "NASP",
    "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2",
    "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2",
    "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8",
]
G2M_GENES = [
    "HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2",
    "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "FAM64A", "SMC4", "CCNB2",
    "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1",
    "KIF20B", "HJURP", "CDCA3", "HN1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1",
    "NCAPD2", "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1",
    "ANLN", "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA",
]


def cell_cycle_genes(var_names) -> set[str]:
    present = set(map(str, var_names))
    genes = set(S_GENES + G2M_GENES)
    # scanpy also ships the Tirosh list; keep both if available.
    try:
        genes.update(sc.queries.mitochondrial_genes)  # no-op safety, ignored below
    except Exception:
        pass
    return {g for g in genes if g in present}


def exclusion_mask(var_names, cfg: dict, extra: list[str] | None = None) -> set[str]:
    names = [str(v) for v in var_names]
    excluded = set(cfg["signature"]["exclude_genes"])
    if extra:
        excluded.update(extra)
    prefixes = tuple(cfg["signature"]["exclude_prefixes"])
    for gene in names:
        if gene.startswith(prefixes) or gene.upper().startswith(prefixes):
            excluded.add(gene)
    excluded.update(cell_cycle_genes(names))
    return excluded


def find_car_feature(var_names, cfg: dict) -> str | None:
    found = find_car_features(var_names, cfg)
    return found[0] if found else None


def find_car_features(var_names, cfg: dict) -> list[str]:
    """Every CAR construct feature in the matrix.

    GSE269379 names its CAR features after the vector (msgv_fmc63_28z,
    pELPs_19_BBz), so an exact-name list alone misses them; substring patterns
    from the config catch the vendor spellings.
    """
    names = [str(v) for v in var_names]
    candidates = set(cfg["signature"].get("car_feature_candidates", []))
    patterns = tuple(p.lower() for p in cfg["signature"].get("car_feature_patterns", []))
    found = []
    for gene in names:
        upper = gene.upper()
        lower = gene.lower()
        if gene in candidates or upper in {c.upper() for c in candidates}:
            found.append(gene)
        elif upper.startswith("CAR_"):
            found.append(gene)
        elif patterns and any(p in lower for p in patterns):
            found.append(gene)
    # Keep real human genes out (FCAR, BCAR1, SCARB2 ...).
    return [g for g in dict.fromkeys(found) if not g.isupper() or "_" in g]
