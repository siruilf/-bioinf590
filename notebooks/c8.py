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


# ---------------------------------------------------------------- model (sessions 3-5)
import anndata as ad                                              # noqa: E402
import scanpy as sc                                               # noqa: E402
import torch                                                      # noqa: E402
from sklearn.decomposition import PCA                             # noqa: E402

DEV = "cuda" if torch.cuda.is_available() else "cpu"


def cell_features(X, genes, pmito, nt, cognate, proteins, scale=1e6, n_hvg=2000, n_pc=50):
    """Own-mRNA matrix M and cell-state matrix Z, standardized on the control cells nt.

    X: raw counts (cells x genes). scale: 1e6 for Frangieh, 1e4 for Papalexi (their Methods).
    Z = n_pc PCs of the variable genes (genes encoding the measured proteins removed) + log UMI + % mito.
    """
    total = np.asarray(X.sum(1)).ravel()
    L = X.astype(np.float32).tocsr()
    L.data *= np.repeat((scale / total).astype(np.float32), np.diff(L.indptr))
    np.log1p(L.data, out=L.data)

    a = ad.AnnData(L[nt])
    sc.pp.highly_variable_genes(a, flavor="seurat", n_top_genes=n_hvg)
    own = {g for gs in cognate.values() for g in gs}
    hv = [j for j in np.where(a.var.highly_variable)[0] if genes[j] not in own]
    H = L[:, hv].toarray()
    H = np.clip((H - H[nt].mean(0)) / (H[nt].std(0) + 1e-8), -10, 10)
    pca = PCA(n_pc, svd_solver="randomized", random_state=0).fit(H[nt])
    cov = np.column_stack([np.log(total), pmito])
    cov = (cov - cov[nt].mean(0)) / cov[nt].std(0)
    Z = np.column_stack([pca.transform(H), cov]).astype(np.float32)

    gi = {g: j for j, g in enumerate(genes)}
    M = np.column_stack([np.log1p(scale * np.asarray(X[:, [gi[g] for g in cognate[p]]].sum(1)).ravel() / total)
                         for p in proteins])
    M = ((M - M[nt].mean(0)) / (M[nt].std(0) + 1e-8)).astype(np.float32)
    return M, Z, len(hv), float(pca.explained_variance_ratio_.sum())


class TwoRoute(torch.nn.Module):
    """y_hat = a * (own mRNA) + b + MLP(cell state)."""

    def __init__(self, n_z=52, n_p=10):
        super().__init__()
        self.a, self.b = torch.nn.Parameter(torch.zeros(n_p)), torch.nn.Parameter(torch.zeros(n_p))
        self.mlp = torch.nn.Sequential(torch.nn.Linear(n_z, 128), torch.nn.ReLU(),
                                       torch.nn.Linear(128, 128), torch.nn.ReLU(), torch.nn.Linear(128, n_p))

    def forward(self, m, z):
        return self.a * m + self.b + self.mlp(z)


def fit_two_route(m, z, y, seed):
    """Train on (m, z) -> y with MSE, 10% inner validation and early stopping.
    Returns a predict function and the validation-loss curve."""
    g = torch.Generator().manual_seed(seed)
    torch.manual_seed(seed)
    perm = torch.randperm(len(y), generator=g).numpy()
    va, tr = perm[: len(y) // 10], perm[len(y) // 10:]
    mu, sd = y[tr].mean(0), y[tr].std(0) + 1e-8
    T = lambda x: torch.tensor(x, dtype=torch.float32, device=DEV)
    Mt, Zt, Yt = T(m), T(z), T((y - mu) / sd)
    net = TwoRoute(z.shape[1], y.shape[1]).to(DEV)
    opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-5)
    best, state, bad, curve = np.inf, None, 0, []
    tr_t = torch.tensor(tr, device=DEV)
    for _ in range(200):
        net.train()
        order = tr_t[torch.randperm(len(tr), generator=g).to(DEV)]
        for s in range(0, len(order), 512):
            i = order[s:s + 512]
            loss = ((net(Mt[i], Zt[i]) - Yt[i]) ** 2).mean()
            opt.zero_grad(); loss.backward(); opt.step()
        net.eval()
        with torch.no_grad():
            v = ((net(Mt[va], Zt[va]) - Yt[va]) ** 2).mean().item()
        curve.append(v)
        if v < best - 1e-5:
            best, bad, state = v, 0, {k: t.clone() for k, t in net.state_dict().items()}
        elif (bad := bad + 1) >= 15:
            break
    net.load_state_dict(state)

    def predict(m2, z2):
        with torch.no_grad():
            return np.vstack([net(T(m2[s:s + 65536]), T(z2[s:s + 65536])).cpu().numpy()
                              for s in range(0, len(m2), 65536)]) * sd + mu
    return predict, curve


def knn_predict(z_tr, y_tr, z_q, k=20):
    """Mean protein of the k nearest training cells in Z space (idea from mixscape, Papalexi 2021)."""
    A, Yt = torch.tensor(z_tr, device=DEV), torch.tensor(y_tr, dtype=torch.float32, device=DEV)
    out = []
    for s in range(0, len(z_q), 4096):
        idx = torch.cdist(torch.tensor(z_q[s:s + 4096], device=DEV), A).topk(k, largest=False).indices
        out.append(Yt[idx].mean(1).cpu().numpy())
    return np.vstack(out)


def bh_fdr(p):
    """Benjamini-Hochberg FDR."""
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out
