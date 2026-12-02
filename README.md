# Protein-layer regulators of tumour surface immune proteins

BIOINF 590 final project (Challenge 8, Dupire et al. 2026).

**Question.** Which gene knockouts change a tumour cell's surface immune proteins (MHC-I, PD-L1, CD58, …) by more than their effect on the cell's RNA predicts?

**Idea.** A cell's transcriptome predicts much of its surface proteome. We learn that mapping from unperturbed (non-targeting) cells, use it to predict each knockout's surface proteins from the knockout's own transcriptome, and call the gap the **protein-layer effect**:

```
Δmeasured = ΔRNA-explained + Δprotein-layer        (per knockout, protein and arm)
```

A knockout with a large protein-layer effect acts after transcription. Example: the TAPBP (tapasin) knockout lowers MHC-I by 0.86–0.96, and RNA explains none of it.

![model](figures/fig2_architecture.png)

## Data

| Dataset | Paper | Cells | Knockouts | Proteins | Files |
|---|---|---|---|---|---|
| Frangieh 2021 (main) | Nat Genet 53:332–341, [doi:10.1038/s41588-021-00779-1](https://doi.org/10.1038/s41588-021-00779-1) | 218,331 patient-derived melanoma cells; 3 arms: control, IFN-γ, IFN-γ + T-cell co-culture | 248 + non-targeting | 20 antibodies + 4 isotype controls | `FrangiehIzar2021_RNA.h5ad` (1.46 GB), `FrangiehIzar2021_protein.h5ad` (25 MB) |
| Papalexi 2021 (replication) | Nat Genet 53:322–331, [doi:10.1038/s41588-021-00778-2](https://doi.org/10.1038/s41588-021-00778-2) | 20,729 THP-1 cells | 25 + non-targeting | CD86, PD-L1, PD-L2, CD366 | `PapalexiSatija2021_eccite_RNA.h5ad` (147 MB), `PapalexiSatija2021_eccite_protein.h5ad` (1 MB) |

All four files come pre-processed from **scPerturb v1.3** on Zenodo ([doi:10.5281/zenodo.10044268](https://doi.org/10.5281/zenodo.10044268)). `notebooks/01_data.ipynb` downloads them into `data/` and checks size and md5. Data are not stored in this repository.

## Run from scratch

```bash
git clone https://github.com/siruilf/-bioinf590.git
cd ./-bioinf590
conda create -n bioinf590 python=3.11 -y && conda activate bioinf590
pip install -r requirements.txt
cd notebooks && jupyter lab        # then run 01 → 02 → 03
```

| Session | Notebook | What it does | Output | Time |
|---|---|---|---|---|
| 1 | `01_data.ipynb` | Download and check the data; arms, knockouts, guides per cell; antibody signal vs background; Papalexi at a glance | `data/*.h5ad` | download + 1 min |
| 2 | `02_effects.ipynb` | Paper normalization; keep 10 measurable antibodies; single-guide cells; effect of each knockout within each arm; positive controls | `results/effects.csv` | < 1 min |
| 3 | `03_expected_surface.ipynb` | RNA features; two-route model and baselines; 5-fold cross-fitting × 3 seeds; gate 1 (accuracy) and gate 2 (negative control) | `results/gate1.csv`, `gate2.csv`, `decomposition.csv` | ~3 min (GPU), needs ~16 GB RAM |
| 4 | `04_ranking.ipynb` | Rank all 231 knockouts × 10 proteins × 3 arms with a permutation null and BH FDR (gate 3); refit per arm to diagnose the co-culture gap | `results/gate3.csv`, `diagnostic.csv` | ~3 min (GPU) |
| 5 | `05_papalexi.ipynb` | Same model on Papalexi 2021 (its own normalization): does it recover CMTM6 → PD-L1? | `results/papalexi.csv` | ~30 s |

`notebooks/c8.py` holds the shared paths, loaders, protein normalization, the two-route model and the plot style, so sessions 3–5 run the same code.

## Results so far

- **Gate 1.** On 38,649 held-out control cells, the two-route model predicts the 10 proteins with Pearson r 0.42–0.75, the best for every protein, but only 0.01–0.02 above ridge regression.
- **Gate 2, passed** (rule fixed before the first run). RNA explains the IFN-γ-pathway knockouts' drops in PD-L1 and MHC-I: ratio ΔRNA/Δmeasured 0.87–1.33 in the IFN-γ arm. In co-culture, MHC-I is borderline at 0.50–0.55: about half of that drop is not explained by RNA. The lowest ratio was 0.5001 in one run and 0.5037 in a rerun (GPU training is not bit-exact), so this pass is within run-to-run noise. This is the current open question.
- **Contrast.** TAPBP and B2M lower MHC-I with no RNA-explained change (ratio −0.13 to +0.02).
- **Gate 3, criterion (a) passed, (b) failed.** B2M and TAPBP rank 1 and 2 for MHC-I in every arm and seed (a). But EEF1G, ILF2 and MYC are still in the MHC-I top 10, none of them significant (b). Of ~6,900 tests per seed, 67–69 reach FDR < 0.05 in all three seeds (the count moves because ~14 cells sit on the FDR boundary and GPU training is not bit-exact).
- **New candidates.** ITGA3 → CD49f (+0.62 to +0.87) and SSR2 → CD9 (+0.40 to +0.48), both rank 1 in all three arms. Neither has been checked against the literature yet.
- **The co-culture gap is not a pooling artefact.** Refitting the model inside each arm moves the MHC-I ratios only from 0.50–0.55 to 0.50–0.60.
- **Independent validation.** On Papalexi 2021, CMTM6 → PD-L1 ranks 1 of 25 with an RNA-explained share of −0.09 to −0.07 (protein −0.193, CD274 mRNA +0.008) — a known protein-layer regulator recovered in a dataset the model was not tuned on. The negative control fails there (IFN-γ-pathway shares 0.43–0.49): every cell in that experiment has seen IFN-γ, there are only 2,386 control cells, and we did not apply the paper's mixscape filter.

![gate 2](figures/fig4_gate2.png)

## Where each part comes from

| Part | Source |
|---|---|
| Protein normalization `max(ln((c_a+1)/(c_iso+1)), 0)`, RNA `ln(1 + 10⁶·c/total)` | Frangieh 2021, Methods |
| Predicting surface protein from single-cell RNA | adapted from cross-omics imputation: Li 2025 (Genome Biol 26:46), totalVI (Nat Methods 18:272), Seurat v4 (Cell 184:3573) |
| 20 nearest control cells as a state-matched reference | adapted from mixscape (Papalexi 2021) |
| Control-only training, two-route model, decomposition, gates | ours |

## References

1. Frangieh CJ et al. Multimodal pooled Perturb-CITE-seq screens in patient models define mechanisms of cancer immune evasion. *Nat Genet* 53, 332–341 (2021).
2. Papalexi E et al. Characterizing the molecular regulation of inhibitory immune checkpoints with multimodal single-cell screens. *Nat Genet* 53, 322–331 (2021).
3. Mezzadra R et al. Identification of CMTM6 and CMTM4 as PD-L1 protein regulators. *Nature* 549, 106–110 (2017).
4. Burr ML et al. CMTM6 maintains the expression of PD-L1 and regulates anti-tumour immunity. *Nature* 549, 101–105 (2017).
5. Li CY et al. Benchmarking single-cell cross-omics imputation methods for surface protein expression. *Genome Biol* 26, 46 (2025).
6. Gayoso A et al. Joint probabilistic modeling of single-cell multi-omic data with totalVI. *Nat Methods* 18, 272–282 (2021).
7. Hao Y et al. Integrated analysis of multimodal single-cell data. *Cell* 184, 3573–3587 (2021).
8. Wu Y et al. PerturBench: benchmarking machine learning models for cellular perturbation analysis. NeurIPS 2025 Datasets and Benchmarks Track.
9. Dupire L et al. Fifteen challenges for generative AI applications to cell biology. *Cell* 189, 5870–5892 (2026).
