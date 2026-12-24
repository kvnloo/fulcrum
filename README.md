# Fulcrum (v0.13.0)

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/fulcrum/blob/main/paper/FULCRUM.pdf) *(method paper covers up to v0.12.0; v0.13.0 wild cluster bootstrap changes are documented below and in [CHANGELOG.md](CHANGELOG.md))*

**Zero-tuning continuous manifold differential abundance and transcriptional state-shift inference for single-cell genomics.**

https://github.com/user-attachments/assets/1f212a2c-fcda-408e-8a4a-e9fb123a793d

*Fulcrum — Did the cells change in number or in state? (4:45 explainer; [full 1080p60 master MP4](https://github.com/openevidence/fulcrum/releases/download/v0.4.0/FULCRUM_explainer_1080p60.mp4)).*

Fulcrum asks two questions of every region of a single-cell manifold: did these cells become more or less common (differential abundance, DA), and did their gene expression change (intrinsic state shift)? It is cluster-free, has zero dataset-specific tuning knobs, and scales to millions of cells and thousands of donors on CPU or GPU.

It handles real clinical designs: multiple covariates, splines, 3+ level omnibus tests, arbitrary linear contrasts, and repeated biopsies or timepoints via `block_key`.

## What's new in v0.13.0

- **Majority-guarded harmonic-depth leaves (`quantize.py`):** Uses a majority-guarded harmonic effective depth (`|S| > D/2`) and `n_eff_donor`-scaled mass floor (keeping **19** open sensitive constants tracked honestly), keeping strays and deep-donor minorities (`1×40k`, `2×30k`: **0/60** aligned) from warping leaves.
- **Multi-resolution inference + Webb-6 Wild Cluster Bootstrap (`multires.py`):** Unifies `q >= 1` ranking (`da_score`) and FWER calling (`da_sig`, `da_fdr`) via average-linkage overlap communities (`q = 1` split penalty), Smyth EB moderation, smooth `(1+h)(1-h)+h²=1` unit-leverage completion (`1v20` 4× TPR 0.54→**0.99**, Perez 31×2 **0/40**), and Poisson-floor numerators.
- **Large ranking & calling-power gains:** On 120 unseen 6-cohort scenarios, lifts AUPRC 0.423 → **0.499 (+7.6 pp)**, AUROC 0.726 → **0.765**, and F1 **2.19×** (0.061 → **0.133**, 19 → **27** called, FDP **0.022**). On 90 Open Mirror scenarios, lifts mean AUPRC 0.740 → **0.770**, median AUPRC 0.819 → **0.852**, and F1 0.290 → **0.464 (+17.4 pp)** with **0/40** R7 nulls.
- **Severe donor imbalance & high-leverage nulls (`align="auto"`):** Cuts 100× no-SD **9.1×** (**8/200** vs 73/200, 2 paired sets), 100× depth **8–22×** (6v6 46→**6**, 2v13 65→**3**), `q = 2` shallow arm **6.8×** (27→**4**/100), 15v15 gene **13×** (13→**1**/100); holds continuous leverage (**0–7/100**), unshifted `1×300` (**0/100**), unshifted `1×450` (**2/100**), and Perez 31×2 (**0/40**).
- **Skewness-robust gene testing (`intrinsic.py`) & donor-ID invariance:** Adds conservative cross-gene median-pooled Peter Hall (1992) skewness-adjusted gene testing (15v15 donor log-SD 0.2 vs 0.6: **1/100** gene FP; Kang DE genes 1,537 → **1,619**) and label-free `C_leaf` donor canonicalization (**0** flips and **0.0** FDR drift on unblocked Dann, Kang, and Wilk under donor-ID renaming).
- **Bounded large-scale VRAM/RAM & faster 4-level omnibus:** Node-tiled GPU & zero-4D BLAS omnibus cut 1M×1,000-donor omnibus **1.8×** in RAM (1.55→**0.87 GiB**) & **2.0×** in time (126→**63 s**), hold 2M×2,000d L4 VRAM at **1.54 GiB** (**52 s**), cut Perez 4-level omnibus RAM to **1.65 GiB** (vs 2.23), and cut Perez 32-core CPU RAM **−179/−137 MB**.
- **Honest sensitivity trades:** Higher FDP on Dann (0.122→**0.255**) and Rare 0.5% (0.016→**0.232**); elevated nulls on Kang 3× UMI+PCA (38→**69**/70), shifted shallow `1×900` (`1v19`: 9→**35**/200; `1v29`: 51→**33**/200), Kang 127 paired swaps (4→**12**, `block_key` 1→**8**), and `1×40k` unaligned (1→**9**/60).
- **Cohort gene & state trades:** Smillie drops state (16.0→**0.0%** on our saved 30-PC HVG-2000 PCA, varying 0–15% across equivalent PCAs) and genes (**0** vs 0 paired on that PCA; **67** published in v0.12.0); Stephenson raw counts adjust 4,788→**4,255** genes (**79.3%** state), Hagai rises **202→296**.

<details><summary>Earlier releases (v0.12.0, v0.11.1, v0.11.0, v0.9.1, v0.9.0, v0.8.1, v0.8.0, v0.7.0)</summary>

### What's new in v0.12.0

- **Two-pass pairwise Fréchet WFR (`wfr.py`):** Replaced the single LOO reference with symmetric pairwise KL-UOT Sinkhorn using a centered-geometry coherence scale (exact all-pairs D ≤ 512; tie-safe 64-peer stratified sample D > 512), lifting 6-cohort unseen AUPRC +6.5 pp and Kang DE genes 1,429 → 1,537.
- **Scale-invariant NB zero-truncation exposure & exact orbit math:** Added quantum-normalized Poisson-moment exposure debiasing, exact `q >= 2` orbit `p_min_attainable`, principal-angle mixed block rotation, zero-leaf pruning, `float64` split projections, and pandas nullable dtype coercion.

### Earlier releases (v0.11.1 – v0.7.0)

- Full history in [CHANGELOG.md](CHANGELOG.md).

</details>

## Known issues (0.13.0)

- **Molecule-level UMI depth thinning with refit PCA:** Kang 3× donor cell subsampling (supplied PCA) stays nominal (**6/70**, 32.0 vs 5.0 mean false cells on Modal; 4/70 on another host). Under 3× molecule-level UMI thinning + refit Scanpy HVG(2000) PCA, false calls rise from 38/70 (127.2 cells) to **69/70** (**953.8** cells); this remains an active target.
- **Elevated FDP on dense planted boundaries:** Multi-resolution community calling raises FDP on Dann 25k (0.255) and Rare 0.5% (0.232) compared to v0.12.0 (0.122, 0.016), trading boundary specificity for **2.2×** higher real-cohort F1 (at 0.022 FDP on 120 unseen scenarios) and **4.0×** higher Rare 0.5% F1.
- **Shared-direction skewness assumption (`HallPooled`):** The pooled Peter Hall (1992) gene-test skewness adjustment assumes a common arm-skewness direction across genes; an adversarial 50/50 mixture of opposite-sign skewed genes cancels the pooled median.
- **Large single-cluster shifts (`>= 4` units):** Moving one cluster by 4 or more units raises false DA runs (19/24 → 24/24 runs > 5% false cells at 4 units in v0.12.0) as the tradeoff for keeping genuine novel case-only states stationary during alignment.
- **Unobserved global scaling & non-count inputs:** Compositional shifts affecting > 50% of cells cannot be uniquely anchored from proportions alone (`alt_reference_lfc_shift` warns when support < 50%). Pre-logged, binary, and fractional matrices are skipped by default for `test_intrinsic=True` unless `allow_non_count=True`.
- **Small unbalanced groups with 3× higher donor variance & unaligned `1×40k`:** Over 400 paired aligned runs, `3v12` and `6v18` (3× SD in the small arm) give **23/400 (5.8%)** and **32/400 (8.0%)** false runs (vs 12/400 and 17/400 in v0.12.0), while `10v30` (2× SD) stays nominal at **20/400 (5.0%)**. Unaligned `1×40k vs 29×900` gives **9/60** (vs **0/60** with default `align="auto"`).
- **Single shallow donor with embedding shift (`align="auto"`):** Unshifted shallow donors stay low (`1×300`: 0/100; `1×450`: 2/100; `1×900 vs 29×40k` s2: **4/40**). With a 0.5-SD donor shift, `align="auto"` gives **33/200 (16.5%)** at `1v29` (vs 51/200) and **35/200 (17.5%)** at `1v19` (vs 9/200; equal-depth 4/100, `align="none"` 1/100).
- **Paired-design exact size & Smillie sensitivity:** Replacing exact orbits with the wild bootstrap trades paired exactness on Kang's 127 swaps (**12/127** `~ label+rep` vs 4/127; **8/127** `block_key` vs 1/127). On Smillie 88 biopsies, our saved 30-PC PCA gives 16.0→**0.0%** state and 0→**0** genes (**67** published in v0.12.0), with state varying 0–15% across equivalent PCAs.
- **Within-patient renaming & `n_draws_capped`:** Unblocked sample renaming is exact (**0** flips, **0.0** FDR drift; patient-covariate renaming shifts state FDR ≤ 0.005, **0** flips). Kang `block_key` ties drift ≤ 0.0135 FDR and 53 state calls (**0** DA calls in our 12-renaming receipt; up to 45 DA calls seen in one independent renaming). `n_draws_capped` reports `False` at 32,768 draws.
- **Omnibus `leaf_table["lfc_raw_log2"]`:** On `q >= 2` omnibus contrasts, `da_lfc` and `leaf_table["lfc_log2"]` are 0.0, while `leaf_table["lfc_raw_log2"]` currently stores the unsigned omnibus magnitude rather than 0.0.
- **Cross-machine floating-point ties:** On borderline runs with identical cluster distances, CPU BLAS differences across host architectures can shift individual calls (Kang 3× cell subsampling gave **3→6/70** [5→32 cells] on one host vs **4→4/70** [1.8→42.1 cells] on another).
- **Ranking vs calling:** `da_score` is a continuous multi-resolution ranking score (non-zero even on nulls with 0 called cells); always use `da_sig` or `da_fdr` to call significance.

## Why Fulcrum?

- **Clusters hide biology.** Cluster-based pseudobulk (DESeq2/edgeR, scCODA) misses sub-cluster rare states, continuous gradients and transitional cells.
- **Neighborhood DA breaks under closure (when a minority expands).** On the internal 5× expansion fixture (50% → 83.3% of one block), Milo and CNA call 98.6–99.5% of unchanged cells falsely depleted while Fulcrum v0.13.0 calls **0.104%** (when >50% expands, Fulcrum warns with `alt_reference_lfc_shift`).
- **Abundance and expression get conflated.** Fulcrum reports both separately, with gene-level attribution for state shifts.

## How it works

1. **Quantize the manifold.** Cells are split recursively along donor-balanced `float64` principal axes with Schwarz-BIC 7-start histogram EM, using a majority-guarded harmonic effective donor depth (`|S| > D/2`) and `n_eff_donor`-scaled mass floor so neither tiny strays nor deep minorities distort leaf resolution.
2. **Anchor the composition.** Label-blind spectral weights favor leaves that are distinct and replicated across donors, so an expanding population cannot shift the baseline of unchanged ones:

$$
\tilde{v}_m \propto \left(1 - e^{-N_{\text{eff}} \omega_m}\right) \frac{D_{\text{eff}}(m)}{D} \left(e^{-\tau_{\text{comp}} L}\right)_{mm}
$$

3. **Robust compositional gauge.** A spectral heat-trace Cauchy-weighted gauge fixes donor offsets (including single-leaf common-shift centering) without assuming most cell types are unchanged.
4. **Two-pass pairwise Fréchet alignment.** With `align="auto"`, each sample is aligned against peer samples via symmetric pairwise KL-UOT Sinkhorn with a smooth centered-geometry coherence scale (keeping novel populations stationary; include sort factors in `design` for sorted fractions) and James–Stein displacement and isotropic log-scale shrinkage across two passes.
5. **Multi-resolution donor testing.** A converged weighted-SVD Poisson-lognormal GLMM feeds average-linkage overlap community Bayes factors (`q = 1` split penalty; `q >= 2` `0.1 × τ_comp` smoothing + twin sandwich completion) and a canonicalized Webb-6 Wild Cluster Bootstrap with Smyth EB moderation and smooth `(1+h)(1-h)+h²=1` unit-leverage completion.
6. **State shifts and genes.** Streamed sparse statistics with quantum-normalized Negative-Binomial zero-truncation exposure debiasing test within-leaf expression shifts and rank driving genes via Bell–McCaffrey HC2/CR2 meta-tests with pooled Peter Hall (1992) skewness adjustment, with no dense cell × gene matrix.

## Installation

```bash
pip install fulcrum-sc
```

Or from source:

```bash
git clone https://github.com/openevidence/fulcrum.git
cd fulcrum
pip install -e .
```

Optional CUDA acceleration, used automatically for N ≥ 50,000 or with `device="cuda"`:

```bash
pip install "fulcrum-sc[gpu]"
```

## Quickstart

```python
import anndata as ad
import fulcrum as fl

adata = ad.read_h5ad("cohort.h5ad")  # also supports backed="r" out-of-core AnnData

res = fl.fit(
    adata,
    design="~ condition + batch + age",
    sample_key="donor_id",
    contrast="condition",       # or omnibus "severity", spline "bs(age, df=3)", or "severity[T.Severe] - severity[T.Mild]"
    block_key=None,             # pass "patient_id" when multiple biopsies/timepoints share a patient!
    use_rep="X_pca",            # or "X_scVI", etc.
    test_intrinsic=True,        # streamed sparse intrinsic state shifts + gene attribution
    align="auto",               # two-pass pairwise Frechet WFR pullback ("none" to disable)
    device="auto",              # auto-uses CUDA GPU on large cohorts, CPU otherwise
)

print(f"DA sig: {res.da_sig.mean():.1%}")
print(res.leaf_table.head())     # Leaf-level DA & state-shift statistics
if res.state_sig is not None:    # None if non-count X skipped by default guard
    print(f"State sig: {res.state_sig.mean():.1%}")
    print(res.gene_table(top_n=20))  # Top genes driving intrinsic state shifts
```

For raw arrays without `AnnData`:

```python
res = fl.fit_arrays(
    Z=embedding_float32,         # (N, K)
    sample_ids=donor_array,      # (N,)
    sample_meta=donor_df,        # DataFrame indexed by donor_id
    design="~ condition + batch",
    contrast="condition",
)
```

## Benchmarks

### Multi-Cohort & Open Comparison (Fulcrum v0.13.0)

All v0.13.0 tests (133/133 CUDA; 129 passed, 4 skipped, 0 failed CPU without PyTorch), GPU VRAM / CPU omnibus memory checks, gradient null-branch check, and parity checks ran on the final wheel.

Paired cohort, scenario, and null receipts ran on the pre-tiling `multires.py` build verified bit-for-bit identical (0 flips, 0.0 FDR drift on CPU/CUDA `q = 1` and `q >= 2`):

- **120 unseen-seed 6-cohort scenarios (`align="auto"`):** Lifts AUPRC **0.423 → 0.499 (+7.6 pp)**, AUROC **0.726 → 0.765 (+3.9 pp)**, and F1 **2.19×** (**0.061 → 0.133**, 19 → **27** called, FDP **0.022**), improving AUPRC on 5/6 cohorts (`kong` +14.1, `wilk` +10.8, `kang` +10.7, `tms_mus` +7.7, `tms_pan` +2.5, `kidney` −0.4 pp).
- **120 6-cohort development scenarios (`align="auto"`):** Lifts AUPRC **0.412 → 0.461 (+4.9 pp)**, AUROC **0.692 → 0.730 (+3.7 pp)**, and F1 **2.24×** (**0.045 → 0.101**, 19 → **30** called, FDP 0.056 vs 0.037).
- **90 Open Mirror scenarios (5 cohorts × 6 regimes + 40 R7 nulls):** Lifts mean AUPRC **0.740 → 0.770 (+2.9 pp)**, median AUPRC **0.819 → 0.852 (+3.2 pp)**, AUROC **0.825 → 0.843**, and F1 **0.290 → 0.464 (+17.4 pp; 55 → 67 called)** (`R2_rare_pop` F1 **4.3×** to **0.453**; `R3_grad` F1 **4.0×** to **0.227**, `grad_spearman` 0.347 vs 0.353), with **0/20** R7a and **0/20** R7b nulls.
- **144 multi-cohort mirror scenarios (`align="auto"`):** Lifts AUPRC **0.730 → 0.746 (+1.6 pp)**, AUROC **0.815 → 0.821**, and F1 **0.318 → 0.435 (+11.7 pp; 83 → 106 called; FDP 0.198 → 0.260)**, including `R2_rare` AUPRC 0.514 → **0.544** (F1 **3.2×**, 0.130 → **0.411**) and `R3_grad` AUPRC 0.436 → **0.476** (F1 **5.0×**, 0.042 → **0.213**).
- **Dann 2022 planted-DA (25k cells):** Lifts `da_score` AUPRC **0.888 → 0.911 (+2.3 pp)**, AUROC **0.986 → 0.990**, and TPR **0.744 → 0.859 (+11.5 pp)** while trading FDP 0.122 → **0.255** and `1 - da_fdr` AUPRC 0.872 → **0.728** (F1 **0.798** vs 0.805; 0 shuffle/rotation/scale/role-swap/donor-relabel flips; 5-seed flip rate **0.00104**).
- **Perez 1.26M SLE PBMC (274 samples, 1,263,676 cells, same-container ABBA):** On 32-core CPU, cuts peak RAM **−179 MB** aligned (3,567 → **3,388 MB**, **3.31 GiB** vs 3.48 GiB; 264.9 → **272.4 s**) and **−137 MB** unaligned (2,975 → **2,838 MB**; 94.2 → **106.6 s**). On NVIDIA H200, runs in **96.2 s** aligned (vs 74.6 s) and **46.8 s** unaligned (vs 24.9 s).
- **Paired nulls, blocks & 1-vs-N (`align="auto"`):** 100× no-SD **8/200** vs 73/200 (2 paired sets); `1v20` null **1/100** & 4× TPR 0.54→**0.99** (`1v15` **0/10**); `1×300`/`1×450` **0** & **2/100**; Perez 31×2 **0/40**; 1-patient×3 **2/100** (`+age` **1/100**, `q=2` **3/60**); dose sweep **0–7/100**; `q=2 1v15v15` **5/200**; **0** relabel flips.

### Calibration and compositional closure

![Fulcrum Calibration and Closure](figures/fig1_calibration_and_closure.png)

| Null design (α = 0.05) | False-positive runs |
|---|---:|
| Kang 3× donor cell subsampling (supplied PCA, all 70 splits) | **6/70** (mean **32.0** cells vs 3/70, 5.0 in v0.12.0) |
| Kang 3× UMI thinning + refit Scanpy PCA (all 70 splits) | **69/70** (mean **953.8** cells vs 38/70, 127.2 in v0.12.0) |
| Real donor shuffles: Wilk 50 + Kong 50 (same 100 perms) | **5/100** DA, **3/100** state, **0/100** gene (v0.12.0: 0, 3, 0) |
| Open Mirror R7 real donor shuffles (5 cohorts, 40 perms) | **0/20** R7a full, **0/20** R7b 3-vs-3 (abstains at α = 0.05) |
| Uneven cells/donor (100× no-SD, 100× SD, 33×, 10×, 1×) | **1**, **5**, **1**, **1**, **1** / 100 (v0.12.0: 38, 18, 26, 13, 1) |
| 100× fewer cells (6v6, 2v13) & `q = 2` shallow arm (4×200 vs 8×4,000) | **6/100**, **3/100**, **4/100** (v0.12.0: 46, 65, 27) |
| Deep minority donors (`1×40k` vs 29×900, `2×30k` vs 13×600) | **0/60**, **0/60** (v0.12.0: 1, 0) |
| Shallow single donor + 0.5-SD shift (`1×900` vs 29×9k, 19×9k; `align="auto"`) | **33/200 (16.5%)**, **35/200 (17.5%)** (v0.12.0: 51, 9; `align="none"` 1/100) |
| Shallow single donor no shift (`1×300` vs 29×3k, `1×450` vs 29×5k, `1×900` vs 29×40k s2) | **0/100**, **2/100**, **4/40** (v0.12.0: 0, 0, 0) |
| Paired Kang within-patient label swaps (all 127: `~ label+rep`, `block_key`) | **12/127 (9.4%)**, **8/127 (6.3%)** (v0.12.0: 4/127, 1/127) |
| Unequal donor SD (`3v12` 3×, `6v18` 3×, `10v30` 2×; 400 runs) & 15v15 gene | **23/400**, **32/400**, **20/400**, **1/100** gene (v0.12.0: 12, 17, 14, 13) |
| Unequal blocks (`6×1 vs 6×4`) & two clusters M = 2 (det, binom) | **1/100**, **0/120**, **0/120** (v0.12.0: 5, 0, 6) |
| Kong 18-donor binomial raw-count thinning (`align="none"`, 60 runs) | **6/60** state, **0/60** gene (v0.12.0: 4, 1) |
| Structureless Gaussians (16k/60k/250k/60k D = 600) & clustered D = 600 | **0/5** every scale; **0/3** D = 600 FP, CPU/GPU & shuffle flips |
| Donor-ID string relabeling (unblocked: Dann, Kang, Wilk) | **0** DA & state flips (**0.0** max FDR drift on all 3) |

**Extreme closure trap** (one population expands from 50% to 83.3%; 5 seeds Fulcrum v0.13.0, 3 seeds others):

| Method | Unchanged false calls | TPR | AUPRC |
|---|---:|---:|---:|
| **Fulcrum v0.13.0** (3.08s) | **0.104%** | **1.000** | **1.000** |
| Milo (k=30) | 98.6% | 0.008 | 0.431 |
| Milo (k=100) | 99.4% | 0.001 | 0.430 |
| CNA | 99.5% | 0.971 | 0.656 |
| Pseudobulk DESeq2 (Leiden clusters) | 3.2% | 1.000 | 1.000 |
| scCODA (56.6s MCMC) | 0.0% | — | — |

Pseudobulk DESeq2 and scCODA need discrete pre-clustering and miss embedded rare states.

### Power and abundance vs state decomposition

![Fulcrum Power and Decomposition](figures/fig2_power_and_decomposition.png)

| Benchmark (10 seeds Rare/Grad, 5 Closure/Multicov; 3 others) | **Fulcrum v0.13.0** | Milo (k=30) | Milo (k=100) | CNA | PB-DESeq2 |
|---|---:|---:|---:|---:|---:|
| Rare 0.5% subpopulation — AUPRC (oracle 0.825) | **0.746** | 0.244 | 0.153 | 0.232 | 0.022 |
| Rare 0.5% subpopulation — TPR | **0.551** | 0.010 | 0.004 | 0.000 | 0.000 |
| Rare 0.5% subpopulation — FDP (10-seed mean) | **0.232** | 0.033 | 0.000 | 0.000 | 0.000 |
| Continuous gradient — AUPRC | **0.986** | 0.966 | 0.989 | 0.959 | 0.962 |
| Continuous gradient — TPR | **0.974** | 0.526 | 0.908 | 0.914 | 0.985 |
| Continuous gradient — FDP | **0.143** | 0.007 | 0.050 | 0.131 | 0.186 |
| Continuous gradient — Null-branch FP | **0.000** | 0.000 | 0.000 | 0.024 | 0.083 |
| Continuous gradient — Unchanged-cell FP | **0.085** (v0.12.0: 0.063) | — | — | — | — |
| Extreme closure (50% → 83%) — AUPRC | **1.000** | 0.431 | 0.430 | 0.656 | 1.000 |
| Extreme closure (50% → 83%) — TPR | **1.000** | 0.008 | 0.001 | 0.971 | 1.000 |
| Extreme closure (50% → 83%) — Unchanged FP | **0.00104** | 0.9864 | 0.9936 | 0.9951 | 0.0324 |
| Multi-covariate confounded — AUPRC | **1.000** | 0.958 | 0.999 | 0.954 | 1.000 |
| Multi-covariate confounded — TPR | **0.997** | 0.276 | 0.972 | 0.874 | 1.000 |
| Multi-covariate confounded — FDP | **0.0000** | 0.003 | 0.011 | 0.117 | 0.116 |

- **Rare 0.5% F1 leap (10 seeds):** Fulcrum v0.13.0 jumps Rare 0.5% F1 **4.0×** (**0.149 → 0.600**, TPR 0.093 → **0.551**, AUPRC 0.659 → **0.746**).
- **Kang 2018 PBMC IFN-β** (24,673 cells, 8 paired donors, v0.13.0): **90.7%** intrinsic state shift (**1,619** genes at FDR ≤ 0.05 vs 1,537 in v0.12.0; **1,852** vs 1,738 with `block_key="replicate"`) and **15.7%** DA calls under `~ label + replicate` (**22.7%** with `block_key="replicate"`; **0.00000** 5-seed flip rate; 21.2 s full H200).

### Held-out single-cell cohorts and scale

![Fulcrum Clinical Atlases and 10M Scaling](figures/fig3_clinical_and_scale.png)

| Cohort (Fulcrum v0.13.0) | Cells, samples | DA time (GPU) | DA sig | State sig | DE genes | Shuffled null |
|---|---|---:|---:|---:|---:|---:|
| Kang 2018 PBMC IFN-β | 24,673, 16 samples | 21.2s (H200 full) | 15.7% | 90.7% | **1,619** | **12/127** (`~ label+rep`), **8/127** (`block_key`) |
| Stephenson 2021 COVID-19 PBMC | 59,873 (public subset), 113 patients | 10.0s (H200) | 10.4% | 97.1% | **828** | **0/10** (v0.8.0) |
| Hagai 2018 4-species LPS | 77,642, 25 samples | 37.3s (H200) | 23.0% | 76.6% | **742** | **0/10** DA (v0.13.0), **0/10** state, **0/10** gene (v0.12.0) |
| Smillie 2019 ulcerative colitis (88 biopsies, 30 subjects) | 235,229, 88 biopsies | 53.2s (H200) | 33.8% | 0.0% | **0** | **1/10** (v0.8.0) |
| Zhang 2021 breast cancer (TNBC, v0.9.0) | 489,490, 78 samples | 23.1s (H100) | 38.4% | — | — | **0/10** (v0.8.0) |
| Perez 2022 SLE PBMC | 1,263,676, 274 samples | 96.2s (H200) | 64.4% | — | — | — |

- **Pre-logged cohort inputs (`allow_non_count=True`):** Stephenson (`~ Status + Site + sex`) and Hagai (`~ condition + species`) are pre-logged and ran with `allow_non_count=True` (default skips non-count matrices); pre-logged genes adjust 1,028→**828** and 821→**742** under Hall pooling.
- **Higher cohort DA calling:** Higher calling power lifts DA calls across all five cohorts vs v0.12.0: Kang 0.6→**15.7%**, Stephenson 3.3→**10.4%**, Hagai 2.2→**23.0%**, Smillie 19.5→**33.8%**, and Perez 40.2→**64.4%**.
- **Recovered raw-count check (default `allow_non_count=False`):** Inverting log-normalization to true integer counts lifts Hagai (**202 → 296** genes, 33.4% → **38.6%** state) and Stephenson state (**76.5% → 79.3%**), while Hall skewness pooling lowers Stephenson genes (**4,788 → 4,255**, max round err 0.011).
- **Smillie 88 biopsies (paired v0.12.0 → v0.13.0):** On our saved 30-PC HVG-2000 PCA (`block_key="Subject"`), DA rises 19.5%→**33.8%** (**16.4%** vs 8.1% `+ Location`), state drops 16.0%→**0.0%** (varying 0–15% across numerically equivalent PCAs), and genes read 0→**0** paired (vs **67** published in v0.12.0 on its original PCA).
- **Wilk COVID (same-PCA paired):** DA calls are **18.8%** vs 49.5% aligned and **32.8%** vs 12.4% with `align="none"`.
- **Large-scale CPU & many-donor scaling (same-host paired):** Perez 1.26M 32-core CPU cuts peak RAM **−179 MB** aligned (3,567 → **3,388 MB**, 264.9 → **272.4 s**; v0.12.0 published 2,996 MB on an earlier host) and **−137 MB** unaligned (2,975 → **2,838 MB**, 94.2 → **106.6 s**).
- **2,000 donors (200k cells) on CPU:** Runs in **73.2 s** (vs 43.6 s) at **2,176 MB** (vs 2,199 MB same-container; v0.12.0 published 536 MB on an earlier single-process harness, **0** FP).
- **Same-H200 GPU cohort timings (v0.12.0 → v0.13.0):** Stephenson H200 DA drops 11.0 → **10.0 s**, while Kang (19.0 → **21.2 s**), Hagai (30.1 → **37.3 s**), Smillie (24.0 → **53.2 s**), and Perez (74.6 → **96.2 s** aligned; 24.9 → **46.8 s** unaligned) run slower.
- **Synthetic scaling (same NVIDIA H200, 10D 6-cluster, 3-rep median):** 100k cells in **0.43 s** (vs 0.45 s v0.12.0); 1M cells in **1.37 s** (vs 1.39 s v0.12.0; historical v0.9.0 H100 10M-cell benchmark: 7.11 s at 1.72 GB VRAM).
- **Bounded large-scale GPU VRAM (NVIDIA L4, paired `v0.12.0 → v0.13.0`):** 2M cells × 2,000 donors (675 leaves, `device="auto"`) **1.54 → 1.54 GiB** (57.3 → **52.3 s**); 2M × 1,000 donors (1,340 leaves) **2.85 → 2.85 GiB** (144.8 → **87.4 s**); Perez 1.26M **2.10 → 2.47 GiB** unaligned (63.2 → 95.8 s) and **2.23 → 2.47 GiB** aligned (169.8 → 207.6 s).
- **Bounded 4-level omnibus CPU RAM & speed (8 cores, paired `v0.12.0 → v0.13.0`):** 1M cells × 1,000 donors (674 leaves) **1.55 → 0.87 GiB** (126.4 → **62.8 s**); Perez 1.26M `disease_state` **2.23 → 1.65 GiB** (155.9 → 216.6 s at 8,192 vs 512 draws).

## Limitations

- **Cell-level FDP at fuzzy boundaries:** Multi-resolution calling trades higher FDP on Dann 25k (**0.255** vs 0.122), Rare 0.5% (**0.232** vs 0.016), and continuous gradient (**0.143** vs 0.111) for substantially higher recall, ranking AUPRC, and real-cohort F1.
- **Molecule-level UMI depth thinning with refit PCA:** Kang 3× donor cell subsampling on supplied PCA stays nominal (**6/70** vs 3/70 on Modal), whereas 3× molecule-level UMI thinning + refit Scanpy PCA shifts the input embedding and increases calls (38/70 → **69/70**); this remains an active target.
- **Shared-direction skewness (`HallPooled`):** Cross-gene median skewness pooling protects against asymmetric donor-variance inflation (15v15 sd 0.2 vs 0.6: 1/100 gene FP), but opposite-sign skewed gene mixtures cancel the pooled median.
- **Large single-cluster shifts (`>= 4` units):** Moving one cluster by 4 or more units raises false DA runs (24/24 > 5% false cells at 4 units) as the tradeoff for keeping genuine novel case-only states stationary during alignment.
- **Undeclared sorted fractions:** Smillie biopsies are epithelial vs lamina propria sorted fractions (33.8% DA unadjusted vs 16.4% with `+ Location`). When samples contain isolated sorted populations and the sort factor is omitted from `design`, `align="auto"` can pull distinct fractions closer; pass the sort factor in `design` (or `align="none"`).
- **Large-cohort 64-peer shortcut (D > 512):** Above 512 donors, the approximate 64-peer sample can differ from exact all-pairs on individual calls at similar average accuracy against truth; identical integer cluster-count profiles break ties by donor ID order.
- **Small discrete designs:** DA abstains when `p_min_attainable > alpha` (4-1-1 and 2-2-2 omnibus report exact `p_min_attainable = 1/15 = 0.067`). State rotates when `q_min_attainable > alpha` (`df_resid >= 1`).
- **Non-count & uniform-shift limits:** Depth-shifted `log1p`, binary 0/1, and `sqrt` inputs need raw counts via `layer=` or `log_depth` in `design`. A uniform identical shift across ≥ 60% of genes cannot be separated from library size without spike-ins.
- **Identical majority shifts:** `reference_weight_share < 0.5` warns (with `alt_reference_lfc_shift`) when no coherent mode holds ≥ 50% of reference weight; a coherent shift across > 50% of replicated cells forms its own ≥ 50% mode indistinguishable from minority contraction without spike-ins or known anchors.
- **Unordered nominal omnibus coding:** Unordered categorical omnibus targets written as bare factors (`x`, `Q('x')`, `C(x)`, or `C(Q('x'))`) are coded with sorted levels; ordered factors, scalar or linear contrasts, nuisance references, and explicit Patsy contrast specs keep their requested coding.

<details><summary>Fixed internal constants</summary>

Fulcrum exposes zero dataset-specific tuning knobs. Fixed conventions in `src/fulcrum/` are listed below (**19** open sensitive constants remain tracked, including `quantize.py`'s one-vote-per-donor leaf floor).

New `multires.py` constants stay flat on calibrated nulls and Dann accuracy across 0.5×/2×, while unaligned Wilk DA calling varies with `LOG_EFFECT_VAR` (25.8–36.6%) and `(1 - 1/M)/log(M)` (30.0–36.6%).

| Module | Fixed constants | Role |
|---|---|---|
| `quantize.py` | Harmonic `effective_depth` (`card(S) > D/2`); `min(1/n_eff_donor, 0.5)`; top min(3, k_act) axes; 256 bins; 7-start EM (35-step); var floor max(0.05 v₁, 4 dx²); `lp >= -50`; GPU N ≥ 50k | Stray- & deep-minority-safe leaves (7 of 19 tracked sensitive constants) |
| `wfr.py` | Two-pass KL-UOT (`n_passes = 2`, tol 1e-6); coherence `r_pair` (`q25`, `0.5*d_intra`, `2*r_pair`, `4*global_iso`, `0.1*tau`); `dm_counts >= 4`; ±1.5 clip; D > 512 64-peer | Pairwise Fréchet alignment (6 of 19 tracked sensitive constants) |
| `gauge.py`, `glmm.py` | Cauchy floor `0.25*se_med^2`, 0.5 breakdown, zero-leaf pruning; thin-SVD PQL (tol 1e-10, 500 cap, damp 0.5), `eta` in [-12, 18], `sigma2_0` in [0, 4], `1e-4` var floor, lev ≤ 0.90 | Compositional gauge & nuisance NB-GLMM (3 of 19 tracked sensitive constants) |
| `multires.py` | `LOG_EFFECT_VAR = 1.0`; prior `(1 - 1/M)/log(M)`; Webb-6 (`±sqrt(0.5, 1, 1.5)`); `0.1 × τ_comp` omnibus; 0.9 split-noise clamp; Wilson stop (32,768 cap); 15-pt SURE; `CACHED` node tiling | Multi-resolution community inference & bounded VRAM/RAM |
| `calibration.py`, `intrinsic.py` | Exact orbit `p_min`; 36-pt GCV; NB zero-truncation exposure debiasing (`it <= 1`); cross-gene median-pooled Hall (1992) gene `t` | Omnibus calibration & skewness-robust gene testing (3 of 19 tracked sensitive constants) |

</details>

## Citation

See [`CITATION.cff`](CITATION.cff), or use:

```bibtex
@software{tarashansky2026fulcrum,
  author  = {Tarashansky, Alexander},
  title   = {Fulcrum: Zero-Tuning Continuous Manifold Differential Abundance and Transcriptional State-Shift Inference},
  version = {0.13.0},
  year    = {2026},
  url     = {https://github.com/openevidence/fulcrum}
}
```

## License

MIT License. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
