"""Shared paths, helpers and gene signatures for the RCC causal-ML project."""
from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
BIOLINKS = DATA / "tcga" / "biolinks"
JAV = DATA / "javelin101" / "csv"
CHECKMATE = DATA / "checkmate" / "csv"
RESULTS = ROOT / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"
DERIVED = DATA / "derived"

for _p in (RESULTS, TABLES, FIGURES, DERIVED):
    _p.mkdir(parents=True, exist_ok=True)


def save_table(df: pd.DataFrame, name: str, index: bool = False) -> Path:
    path = TABLES / name
    df.to_csv(path, index=index)
    print(f"  wrote {path.relative_to(ROOT)}  {df.shape}")
    return path


def save_fig(fig, name: str) -> Path:
    path = FIGURES / name
    fig.savefig(path, dpi=160, bbox_inches="tight")
    print(f"  wrote {path.relative_to(ROOT)}")
    return path


def zscore(df: pd.DataFrame, axis: int = 0) -> pd.DataFrame:
    """Z-score within cohort (default: per gene across samples)."""
    mu = df.mean(axis=axis)
    sd = df.std(axis=axis).replace(0, np.nan)
    if axis == 0:
        return (df - mu) / sd
    return df.sub(mu, axis=0).div(sd, axis=0)


def sig_score(expr_z: pd.DataFrame, genes, min_genes: int = 3):
    """Mean z-score of signature member genes. expr_z: genes x samples, z-scored per gene."""
    present = [g for g in genes if g in expr_z.index]
    if len(present) < min_genes:
        return None, present
    return expr_z.loc[present].mean(axis=0), present


# --------------------------------------------------------------------------
# Signatures. The two JAVELIN Renal 101 signatures are taken verbatim from the
# trial's own supplementary tables (S8 = angiogenesis, S10 is the unranked gene
# list); the rest are the canonical immuno-oncology / RCC signatures that the
# JAVELIN, IMmotion151 and CheckMate papers use, so that the same construct can
# be scored in both cohorts.
# --------------------------------------------------------------------------

# Motzer et al. 2020, JAVELIN Renal 101 26-gene immune signature
JAVELIN_26 = [
    "CD3G", "CD3E", "CD8B", "THEMIS", "TRAT1", "GRAP2", "CD247", "CD2", "CD96",
    "PRF1", "CD6", "IL7R", "ITK", "GPR18", "EOMES", "SIT1", "NLRC3", "CD244",
    "KLRD1", "SH2D1A", "CCL5", "XCL2", "CST7", "GFI1", "KCNA3", "PSTPIP1",
]

# JAVELIN Renal 101 angiogenesis signature (supplementary table 8)
JAVELIN_ANGIO = [
    "NRARP", "NRXN3", "CALCRL", "TEK", "ECSCR", "PTPRB", "CD34", "RAMP2", "KDR",
    "NOTCH4", "FLT1", "GJA5", "TBX2", "HEY2", "ARHGEF15", "SMAD6", "AQP1",
    "ENPP2", "EDNRB", "VIP", "KCNAB1", "RAMP3", "CACNB2", "CASQ2",
]

# McDermott et al. 2018 (IMmotion150) angiogenesis and T-effector signatures
IMMOTION_ANGIO = ["VEGFA", "KDR", "ESM1", "PECAM1", "ANGPTL4", "CD34"]
IMMOTION_TEFF = ["CD8A", "EOMES", "PRF1", "IFNG", "CD274"]
IMMOTION_MYELOID = ["IL6", "CXCL1", "CXCL2", "CXCL3", "CXCL8", "PTGS2"]

# Ayers et al. 2017 18-gene T-cell-inflamed GEP (pembrolizumab)
TCELL_INFLAMED_GEP = [
    "CCL5", "CD27", "CD274", "CD276", "CMKLR1", "CXCL9", "CXCR6", "HLA-DQA1",
    "HLA-DRB1", "HLA-E", "IDO1", "LAG3", "NKG7", "PDCD1LG2", "PSMB10", "STAT1",
    "TIGIT",
]

IFNG_6 = ["IFNG", "STAT1", "CXCL9", "CXCL10", "IDO1", "HLA-DRA"]

# Immune checkpoints, scored individually and as a block
CHECKPOINTS = ["CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "IDO1"]

# Hypoxia / HIF programme (Buffa-style core, restricted to robust members)
HYPOXIA = [
    "VEGFA", "SLC2A1", "CA9", "LDHA", "PGK1", "ALDOA", "ENO1", "P4HA1", "ADM",
    "NDRG1", "BNIP3", "PDK1",
]

# Myeloid / immunosuppressive
TAM_M2 = ["CD163", "MRC1", "MSR1", "CSF1R", "IL10", "VSIG4"]
TREG = ["FOXP3", "IL2RA", "IKZF2", "CTLA4", "TNFRSF18"]

# EMT / stroma (progression axis in ccRCC)
EMT = [
    "VIM", "CDH2", "FN1", "SNAI1", "SNAI2", "TWIST1", "ZEB1", "ZEB2", "MMP2",
    "MMP9", "SPARC", "COL1A1", "COL1A2", "COL5A2", "TGFB1",
]

# Proliferation (cell cycle)
CELL_CYCLE = [
    "MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "AURKA", "AURKB", "PLK1",
    "RRM2", "TYMS", "UBE2C", "BIRC5",
]

# Fatty-acid / OXPHOS loss marks aggressive ccRCC
FAO_OXPHOS = [
    "CPT1A", "CPT2", "ACADM", "ACADVL", "HADHA", "HADHB", "SDHB", "FH", "IDH1",
    "NDUFA4", "COX5A", "ATP5F1A",
]

# ccRCC drivers / 3p + 9p21 + 14q loss surrogates
CCRCC_DRIVERS = ["VHL", "PBRM1", "SETD2", "BAP1", "KDM5C", "MTOR", "TP53", "TSC1", "CDKN2A", "HIF1A", "EPAS1"]

SIGNATURES = {
    "JAVELIN_immune26": JAVELIN_26,
    "JAVELIN_angio24": JAVELIN_ANGIO,
    "IMmotion_angio": IMMOTION_ANGIO,
    "IMmotion_Teff": IMMOTION_TEFF,
    "IMmotion_myeloid": IMMOTION_MYELOID,
    "Tcell_inflamed_GEP": TCELL_INFLAMED_GEP,
    "IFNg_6": IFNG_6,
    "Checkpoints": CHECKPOINTS,
    "Hypoxia": HYPOXIA,
    "TAM_M2": TAM_M2,
    "Treg": TREG,
    "EMT_stroma": EMT,
    "Cell_cycle": CELL_CYCLE,
    "FAO_OXPHOS": FAO_OXPHOS,
}

# Single genes scored on their own in both cohorts (interpretable causal nodes)
SINGLE_GENES = [
    "CD8A", "CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2", "FOXP3", "IFNG",
    "CXCL9", "GZMB", "PRF1", "VEGFA", "KDR", "FLT1", "ESM1", "CA9", "SLC2A1",
    "HIF1A", "EPAS1", "VHL", "PBRM1", "BAP1", "SETD2", "KDM5C", "MKI67",
    "TOP2A", "VIM", "CDH1", "SAA1", "IL6", "CXCL8", "PTGS2", "CD163", "CSF1R",
    "NDUFA4L2", "PLOD2", "LOX", "SPP1", "TGFB1",
]


# --------------------------------------------------------------------------
# Survival helpers shared by the Q2 notebooks (JAVELIN and CheckMate).
# --------------------------------------------------------------------------
def km_rmst(t: np.ndarray, e: np.ndarray, tau: float) -> float:
    """Restricted mean survival time from the Kaplan-Meier curve, truncated at tau."""
    o = np.argsort(t)
    t, e = np.asarray(t)[o], np.asarray(e)[o]
    s, prev, area = 1.0, 0.0, 0.0
    n = len(t)
    i = 0
    while i < n and t[i] < tau:
        ti = t[i]
        j, d_ev = i, 0
        while j < n and t[j] == ti:
            d_ev += int(e[j])
            j += 1
        at_risk = n - i
        area += s * (ti - prev)
        if d_ev:
            s *= 1.0 - d_ev / at_risk
        prev = ti
        i = j
    return area + s * (tau - prev)


def pseudo_rmst(t: np.ndarray, e: np.ndarray, tau: float) -> np.ndarray:
    """Jackknife pseudo-observations for RMST: n*theta - (n-1)*theta_(-i).

    Gives every patient a value in months, censored or not, so a censored survival
    outcome becomes an ordinary regression target for any CATE learner.
    """
    t, e = np.asarray(t, float), np.asarray(e, int)
    n = len(t)
    full = km_rmst(t, e, tau)
    out = np.empty(n)
    idx = np.arange(n)
    for i in range(n):
        m = idx != i
        out[i] = n * full - (n - 1) * km_rmst(t[m], e[m], tau)
    return out
