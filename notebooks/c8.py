"""Shared helpers for the notebooks: data paths, loading, protein normalization, plot style."""
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"          # the four .h5ad files go here (01_data.ipynb downloads them)
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# scPerturb v1.3 on Zenodo (doi:10.5281/zenodo.10044268): file -> (bytes, md5)
ZENODO = "https://zenodo.org/api/records/10044268/files/{}/content"
FILES = {
    "FrangiehIzar2021_protein.h5ad": (24714445, "9d9337e30af69ffdcf5e831f96616ed1"),
    "FrangiehIzar2021_RNA.h5ad": (1458928348, "dc438f53c476a3dd562898654d48ed15"),
    "PapalexiSatija2021_eccite_protein.h5ad": (1191551, "07290242b0e835c9474bb816de9cda45"),
    "PapalexiSatija2021_eccite_RNA.h5ad": (147215278, "d9e8bfe20b0e7b0919be042e8fcf6d03"),
}

# 10 antibodies kept (02_effects.ipynb) and the gene(s) that encode each
PROTEINS = ["CD29", "CD44", "CD47", "CD9", "HLA_A", "CD59", "CD49f", "CD274", "CD58", "CD119"]
COGNATE = {"CD29": ["ITGB1"], "CD44": ["CD44"], "CD47": ["CD47"], "CD9": ["CD9"],
           "HLA_A": ["HLA-A", "HLA-B", "HLA-C"], "CD59": ["CD59"], "CD49f": ["ITGA6"],
           "CD274": ["CD274"], "CD58": ["CD58"], "CD119": ["IFNGR1"]}
LABEL = {"HLA_A": "MHC-I", "CD274": "PD-L1"}
ARMS = ["Control", "IFNγ", "Co-culture"]
IFNG_KO = ["IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1"]
BLUE, ORANGE, GRAY = "#257de0", "#f47230", "#B8BEC8"


def style():
    """Journal-like matplotlib defaults: Times New Roman, black text, thin axes."""
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["Times New Roman", "Times", "Liberation Serif", "DejaVu Serif"],
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "legend.frameon": False, "figure.dpi": 110, "savefig.dpi": 300,
    })


def _col(f, path):
    """Read an h5ad column (categorical or plain) as strings."""
    g = f[path]
    if isinstance(g, h5py.Group):
        cats = np.array([c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]])
        return cats[g["codes"][:]]
    return np.array([c.decode() if isinstance(c, bytes) else str(c) for c in g[:]])


def load_obs(name="FrangiehIzar2021_protein.h5ad"):
    """Cell metadata: knockout target, arm, MOI."""
    with h5py.File(DATA / name, "r") as f:
        obs = pd.DataFrame({"perturbation": _col(f, "obs/perturbation"),
                            "MOI": f["obs/MOI"][:] if "MOI" in f["obs"] else np.nan})
        if "perturbation_2" in f["obs"]:
            obs["arm"] = _col(f, "obs/perturbation_2")
    return obs


def load_adt(name="FrangiehIzar2021_protein.h5ad"):
    """Raw antibody counts (cells x antibodies) and the antibody table."""
    with h5py.File(DATA / name, "r") as f:
        X = f["X"]
        shape = tuple(int(s) for s in X.attrs["shape"])
        counts = sp.csc_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=shape).toarray()
        var = pd.DataFrame({k: _col(f, f"var/{k}") for k in f["var"] if k != "_index"})
    return counts, var


def paper_norm(counts, var, proteins=PROTEINS):
    """Frangieh et al. 2021 Methods: max(ln((c_a + 1) / (c_isotype + 1)), 0)."""
    col = {p: j for j, p in enumerate(var["protein"])}
    out = np.zeros((counts.shape[0], len(proteins)))
    for q, p in enumerate(proteins):
        j, iso = col[p], col[var["Isotype_control"][col[p]]]
        out[:, q] = np.maximum(np.log((counts[:, j] + 1) / (counts[:, iso] + 1)), 0)
    return out


def load_rna(name="FrangiehIzar2021_RNA.h5ad"):
    """Raw RNA counts (CSC, cells x genes), gene symbols and % mito."""
    with h5py.File(DATA / name, "r") as f:
        X = f["X"]
        shape = tuple(int(s) for s in X.attrs["shape"])
        counts = sp.csc_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=shape)
        genes = _col(f, "var/gene_symbol")
        pmito = f["obs/percent_mito"][:]
    return counts, genes, pmito


def analysis_cells(obs):
    """Cells used throughout: non-targeting controls with MOI <= 1, knockouts with exactly one guide."""
    ctrl = obs.perturbation.values == "control"
    return np.where(ctrl, obs.MOI.values <= 1, obs.MOI.values == 1)
