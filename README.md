# kitheron-biomet-nonlinear

Reproducible R pipeline and live meteorological monitoring workflow accompanying:
**"Spatial Cross-Checking and Gap-Aware Masking Safeguard Environmental Cold-Stress and Wearable Heart-Rate Variability Pipelines"** (Spyridon Kontos, 2026).

- **Software Archive (Zenodo DOI):** `https://doi.org/[INSERT SOFTWARE DOI AFTER v1.0.0 RELEASE]`
- **Dataset Archive (Zenodo DOI):** `https://doi.org/[INSERT RESERVED DATASET DOI]`
- **Preprint (medRxiv / arXiv):** `[INSERT PREPRINT DOI]`

## Repository Structure

- `.github/workflows/` — Automated GitHub Actions workflow for the live weather fetcher.
- `scripts/pipeline_spatial_cardio_shortcomm.R` — Unified two-pillar benchmark script (`set.seed(42)`).
- `data/` — Benchmark summary tables (`shortcomm_table1_spatial_kriging.csv`, `shortcomm_table2_hrv_transfer.csv`, `shortcomm_hrv_subjects_raw.csv`) and expected input paths.
- `kitheron.Rproj` — RStudio project file (ensures relative paths resolve from repository root).

## Methodological Summary

1. **Pillar 1 — Multi-Lead Spatial-Graph Quality Control:**
   - Evaluates daily temperatures across five stations in central Greece spanning 110–1,960 m elevation (Oinofyta, Thiva, Kaparelli, Mount Kitheron, and Parnassos Kelaria).
   - Benchmarks Naive 4-Lead Mean, Isotropic Matérn-3/2 Kriging, Anisotropic (elevation-aware) Matérn-3/2 Kriging, and Empirical Covariance BLUP under leak-free 5-fold contiguous blocked cross-validation.
   - Quantifies single-lead corruption stability via the Graph Laplacian Fiedler eigenvalue (algebraic connectivity, $\lambda_2$) and adjacency Frobenius distortion under empirical saturation spikes (60.0 °C) and wireless freezes (25.6 °C).

2. **Pillar 2 — Gap-Aware, Tie-Safe Nonlinear HRV Fault Transfer:**
   - Transplants Mount Kitheron's empirical binary sensor-fault masks (wireless freeze, out-of-bounds saturation spikes set to 2,500 ms, and 60-beat zero-variance dropout set to 0 ms) onto human RR-interval recordings (five non-overlapping 2,000-beat windows from `RHRV::HRVData`, filtered to 300–2,000 ms; with optional PhysioNet loader).
   - Evaluates SDNN, fixed-tolerance ($r = 0.2 \times \text{SD}$) gap-aware Sample Entropy ($m = 2$), Recurrence Quantification Analysis (`REC`, `DET`), and tie-safe Gaussian-jittered Permutation Entropy ($m = 4, 5$; $\tau = 1, 2, 3$) across ground-truth, corrupted raw, and gap-aware `NA`-masked series.

## Requirements & Reproduction

Open `kitheron.Rproj` in RStudio (or run from the repository root) with **R (>= 4.2)** and packages `httr`, `dplyr`, `readr`, `tidyr`, `tibble`, and `RHRV`:

```bash
Rscript scripts/pipeline_spatial_cardio_shortcomm.R
