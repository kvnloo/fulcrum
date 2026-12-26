# Fulcrum (v0.14.0)

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/fulcrum/blob/main/paper/FULCRUM.pdf) *(the paper covers v0.12.0; later changes are in [CHANGELOG.md](CHANGELOG.md) and [docs/DEPTH_AND_EXPRESSION.md](docs/DEPTH_AND_EXPRESSION.md))*

**Zero-tuning continuous manifold differential abundance and transcriptional state-shift inference for single-cell genomics.**

https://github.com/user-attachments/assets/1f212a2c-fcda-408e-8a4a-e9fb123a793d

*Fulcrum — Did the cells change in number or in state? (4:45 explainer; [full 1080p60 master MP4](https://github.com/openevidence/fulcrum/releases/download/v0.4.0/FULCRUM_explainer_1080p60.mp4)).*

Fulcrum asks two questions of every region of a single-cell manifold: did these cells become more or less common (differential abundance, DA), and did their gene expression change (intrinsic state shift)? It is cluster-free, has zero dataset-specific tuning knobs, and scales to millions of cells and thousands of donors on CPU or GPU.

It handles real clinical designs: multiple covariates, splines, 3+ level omnibus tests, arbitrary linear contrasts, and repeated biopsies or timepoints via `block_key`.

## What's new in v0.14.0

- **Equal sequencing depth and cell counts (`depth.py`, `looks.py`):** When raw counts are given and one group is deeper or has more cells per donor, Fulcrum thins surplus molecules/cells across 4 looks and projects thinned cells back into your embedding via a learned map.
- **Depth-confounded false alarms cut 4–43×:** On Kang 3× UMI thinning + refit PCA with counts, false DA runs drop 62 → **6/70** (59 → **5/70** on our paired CPU suite); across 4 open cohorts (≥ 10 donors, recomputed Scanpy PCA) false calls drop **5,170 DA + 225 state → 0 DA + 0 state**; across 24 unseen cohorts 23 → **1/48** DA & 8 → **2/48** state; across 2,240 unequal-arm runs 1,580 → **51** DA (2.3%) & 1,927 → **45** state (2.0%).
- **Hierarchical expression testing (`expression.py`):** Tests whole communities against donor-specific null expectations via exact permutation FWER; across 24 unseen cohorts lifts changed-cell recall 5% → **55%** (**19/24** cohorts) and matches oracle-cell-type edgeR on right genes (**31,581** vs 31,382) with **7.0×** fewer wrong genes (**900** vs 6,271).
- **Population-addressed genes & clinical leaps:** Names DE genes per changed population with community-level FDR (`res.states`, `res.state_community`, `res.state_doubt`). Recovers **2,478–3,448** genes on Smillie 88 biopsies (up from 0–1 across all 4 PCA embeddings), **3,934–4,129** on Kang, and **10,329** on 1.26M Perez.
- **Label-free invariance & cleanup:** Renaming samples, `block_key` values, or Kang patient factors gives **0** DA & **0** state flips (**0.00000** max FDR drift on GPU, ≤ 0.00002 across hosts; vs 53 state flips in v0.13.0). Deletes 1,212 lines of dead legacy code, upgrades `argsort` to `kind="stable"`, fixes `n_draws_capped` & omnibus `lfc_raw_log2 = 0.0`, and cuts abundance-only Perez time 1.1–1.2×.
- **Honest cost & trades:** Passing raw counts takes **1.6–8.0×** longer across GPU cohorts in Figure 3C (e.g. Kang 21.6 s H200 → 138.1 s L4; Smillie 186–223 s → 329–361 s on L4; Perez 1.26M with counts: 35.9 vs 13.1 min and 33.6 vs 15.7 GB on 16 CPU cores). Stephenson recovered counts drop 4,255 → **1,655** genes (5-seed range 1,324–1,655) after equalizing Healthy's 26% deeper libraries (100% state).

<details><summary>Earlier releases (v0.13.0 – v0.7.0)</summary>

### What's new in v0.13.0

- **Majority-guarded harmonic-depth leaves (`quantize.py`):** Uses a majority-guarded harmonic effective depth (`|S| > D/2`) and `n_eff_donor`-scaled mass floor so stray or deep-minority donors do not distort leaf resolution.
- **Multi-resolution inference + Webb-6 Wild Cluster Bootstrap (`multires.py`):** Unifies `q >= 1` ranking (`da_score`) and FWER calling (`da_sig`, `da_fdr`) via overlap communities, Smyth EB moderation, and unit-leverage completion, lifting 120 unseen scenarios +7.6 pp AUPRC and 2.19× F1.
- **Bounded large-scale VRAM/RAM & skewness-robust linear gene test (`intrinsic.py`):** Node-tiled GPU & zero-4D BLAS omnibus bound memory to 1.4–2.9 GiB at 2M cells × 1,000–2,000 donors.

### Earlier releases (v0.12.0 – v0.7.0)

- Full history in [CHANGELOG.md](CHANGELOG.md).

</details>

## Known issues (0.14.0)

- **Depth equalization requires raw counts:** Pass `layer=` (or `test_intrinsic=True`) for depth equalization. From an embedding alone without counts, Kang 3× UMI thinning still trips 63/70 false DA runs (same as v0.13.0).
- **Variance-confounded groups:** If one arm has an extra 40% donor-to-donor variance in every gene, expression calls occur in 2/24 program-variance and 3/24 genewise-variance unseen-cohort runs (3/24 and 1/18 with explicit stored zeros; 0/42 DA false calls).
- **1-vs-N and 2-pair expression abstention:** One donor vs several and two paired donors do not run the count expression test, as no permutation distinguishes condition from a single unusual donor.
- **Seed variation with counts & community borders:** Without counts, 5-seed abundance flips stay near zero (Kang 0.00000, Dann 0.00104). With raw counts when depth or cell-count thinning triggers across 4 looks, 5-seed pairwise disagreement on real cohorts is 0.0–1.3% for expression on Kang/Stephenson/Wilk (35.0% mean, up to 45.5% on Hagai 4-species) and 22–54% for abundance (6.5–51.5% of all cells flipping across 5 seeds). Because whole communities are called, ~17–18% of called cells in unseen-cohort studies lie outside the perturbed cell type (21% with 4 against 4 donors).
- **Sub-population shifts & uniform global scaling:** A compositional shift between unresolved subtypes inside one community changes its mean expression; a uniform shift shared by most genes cannot be separated from library size without spike-ins.
- **Multi-DOF (`q >= 2`) fallback & CPU execution:** Contrasts with `q >= 2` degrees of freedom test abundance without depth thinning and, like non-count inputs (`allow_non_count=True`), fall back to the v0.13.0 linear expression test (`HallPooled`, which assumes shared-direction arm skewness). The new 1-DOF count expression test runs on CPU even when `device="cuda"`.
- **Row/axis-order & BLAS ties:** Reordering cells/genes gives 0 flips across our 12 tested count cohorts. On degenerate embedding-only WFR Gram ties, floating-point summation order under row or latent-axis permutation can shift discrete Ward macro-groups (tracked for v0.15.0).
- **Multi-resolution boundary FDP & elevated nulls:** Community calling keeps Dann 25k FDP at 0.255 and Rare 0.5% at 0.232; shifted shallow single-donor nulls (1×900 vs 19×9k / 29×9k, 0.5 SD shift) sit at 28/200 and 25/200; Perez 10× arm-depth sits at 10/80 aligned and 12/40 unaligned; Kang 127 paired swaps sit at 12/127 (8/127 with `block_key`); Wilk+Kong 100 perms sit at 3/100 DA, 4/100 state, 3/100 gene (nominal 5%).
- **Large single-cluster shifts (`>= 4` units):** Moving one cluster ≥ 4 units raises false DA runs (24/24 runs > 5% false cells at 4 units) as the tradeoff for keeping genuine novel case-only states stationary.
- **Gene count comparability:** v0.13.0 returns one global gene list at FDR ≤ 0.05; v0.14.0 returns one FDR ≤ 0.05 list per changed community, and cohort totals count the union of unique genes across communities.

## Why Fulcrum?

- **Clusters hide biology.** Cluster-based pseudobulk (DESeq2/edgeR, scCODA) misses sub-cluster rare states, continuous gradients, and transitional cells.
- **Neighborhood DA breaks under closure.** On the 5× expansion fixture (50% → 83.3%), Milo and CNA falsely call 98.6–99.5% of unchanged cells depleted while Fulcrum v0.14.0 calls **0.104%** (and warns via `alt_reference_lfc_shift` when > 50% expands).
- **Abundance, depth, and expression get conflated.** Fulcrum equalizes depth when counts are given and separates abundance shifts from intrinsic expression changes with per-population gene attribution.

## How it works

1. **Equalize sequencing depth and cell numbers (`depth.py`, `looks.py`).** When counts are given and one group is deeper or has more cells per donor than chance, surplus molecules and cells are thinned across 4 looks and mapped into your embedding by a learned ridge projection.
2. **Quantize the manifold (`quantize.py`).** Cells split recursively along donor-balanced `float64` principal axes via Schwarz-BIC 7-start histogram EM, using a majority-guarded harmonic effective donor depth (`|S| > D/2`) and `n_eff_donor`-scaled mass floor.
3. **Anchor the composition (`gauge.py`).** Label-blind spectral weights favor leaves that are distinct and replicated across donors, so an expanding population cannot shift the baseline of unchanged ones:

$$
\tilde{v}_m \propto \left(1 - e^{-N_{\text{eff}} \omega_m}\right) \frac{D_{\text{eff}}(m)}{D} \left(e^{-\tau_{\text{comp}} L}\right)_{mm}
$$

4. **Robust compositional gauge (`gauge.py`).** A spectral heat-trace Cauchy-weighted gauge fixes donor offsets without assuming most cell types are unchanged.
5. **Two-pass pairwise Fréchet alignment (`wfr.py`).** With `align="auto"`, samples align via symmetric pairwise KL-UOT Sinkhorn with a centered-geometry coherence scale and James–Stein displacement and isotropic log-scale shrinkage.
6. **Multi-resolution donor testing (`glmm.py`, `multires.py`).** A converged weighted-SVD Poisson-lognormal GLMM feeds average-linkage overlap community Bayes factors and a canonicalized Webb-6 Wild Cluster Bootstrap with Smyth EB moderation, unit-leverage completion, and adaptive sequential stopping.
7. **Hierarchical expression testing (`expression.py`).** For every leaf and community, donors are compared with what their cell mix expects; total gene evidence is held against exact donor-label permutations to control family-wise error at 5%.
8. **Population-addressed genes (`expression.py`).** Each called community estimates its fraction of changed genes by maximum likelihood, assigns each gene to its highest-odds community, and computes community-level permutation FDR.

[docs/DEPTH_AND_EXPRESSION.md](docs/DEPTH_AND_EXPRESSION.md) walks through steps 1, 7, and 8 in full detail.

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
    block_key=None,             # pass "patient_id" when multiple biopsies/timepoints share a patient
    use_rep="X_pca",            # or "X_scVI", etc.
    layer="counts",             # raw counts (default: adata.X); also enables depth equalization
    test_intrinsic=True,        # changes of expression and per-population changed genes
    align="auto",               # two-pass pairwise Frechet WFR pullback ("none" to disable)
    device="auto",              # auto-uses CUDA GPU on large cohorts, CPU otherwise
)

print(f"DA sig: {res.da_sig.mean():.1%}")
print(res.leaf_table.head())     # Leaf-level DA & state-shift statistics
if res.state_sig is not None:    # None if non-count X skipped by default guard
    print(f"State sig: {res.state_sig.mean():.1%}")
    print(res.states.communities)    # which populations changed, and how surely
    print(res.gene_table(top_n=20))  # top genes of every changed population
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

All v0.14.0 tests pass (**223/223** on L4 CUDA; **219 passed, 4 skipped, 0 failed** on CPU without PyTorch), with bit-exact **0.0** CUDA-vs-CPU parity on 55,200 cells with a 3× depth gap, `align="auto"`, and `test_intrinsic=True` (44 == 44 DE genes at FDR ≤ 0.05).

### One group is sequenced less deeply

Nothing differs between groups except depth or cell count (1-DOF contrasts, raw counts given to both versions). Observed false-call rates sit at or below 5% on nearly every suite (strictly below 5% on the 2,240-run simulated grid: 2.3% abundance, 2.0% expression; 8.6% abundance / 2.9% expression on Kang 70 splits).

| One group has | Data | Runs | Abundance, v0.13.0 | Abundance, v0.14.0 | Expression, v0.13.0 | Expression, v0.14.0 |
|---|---|---:|---:|---:|---:|---:|
| nothing less | 12 development cohorts, donors dealt to two groups | 144 | 5 | **4** | 5 | **4** |
| a third of the molecules | Kang 2018, all 70 splits | 70 | 62 | **6** | 3 | **2** |
| a third of the molecules | the 12 development cohorts | 144 | 43 | **7** | 21 | **0** |
| a third of the molecules | 24 cohorts never used for expression | 48 | 23 | **1** | 8 | **2** |
| a third of the molecules | simulated, 4 to 12 donors a side | 2,240 | 1,580 | **51** | 1,927 | **45** |
| a third of the molecules | simulated, one kind of cell only | 60 | 60 | **0** | 49 | **1** |
| a tenth of the cells | 12 development cohorts, 24 draws each | 288 | 17 | **18** | 9 | **12** |

![Unequal sequencing depth and changes of expression](figures/fig4_depth_and_expression.png)

### Finding changes of expression

One annotated cell type is perturbed in half of the donors (up to 20 donors per study) across 24 cohorts whose expression was never used in development.

Fulcrum matches oracle-cell-type edgeR on right genes in the main halved-gene setting (**31,581** vs 31,382) while naming far fewer wrong genes across all five tested regimes (**900** vs 6,271, **7.0×** fewer; on thinned and 30%-drop regimes edgeR names more right genes at much higher false counts).

| Changed in one cell type | Studies | Cells found, v0.13.0 | Cells found, v0.14.0 | Right genes, v0.14.0 | Wrong genes, v0.14.0 | Right genes, edgeR | Wrong genes, edgeR |
|---|---:|---:|---:|---:|---:|---:|---:|
| a fifth of its genes halved | 48 | 5% | **55%** | **31,581** | **900** | 31,382 | 6,271 |
| the same, 4 against 4 donors | 24 | 0% | **36%** | **7,640** | **457** | 7,419 | 2,204 |
| the same, one group with a third of the molecules | 24 | 9% | **41%** | **7,992** | **232** | 11,717 | 3,811 |
| a fifth of its genes lowered by 30% | 24 | 0% | **28%** | **2,122** | **118** | 2,655 | 3,712 |
| a fiftieth of its genes halved | 24 | 0% | **25%** | **851** | **44** | 925 | 3,653 |

- **Comparator notes:** edgeR is BH-corrected within each cell type (globally across all types: 18,884 right, 4,411 wrong in row 1); limma-voom within each type names 34,599 right and 10,126 wrong. v0.13.0 names 143 right genes in row 1 and ≤ 32 in rows 2–5.
- **Pre-registered targets & transparency:** After the first blind look (55% recall, 31,114 right / 819 wrong, 12/14 targets met), one simulation-guided mend gave these release numbers; 3 of 14 targets missed (outside-type call share 17.3% mean / 18.3% pooled, and 21.1% at 4v4, vs 10% target; thinned recall 41.1% vs 43.7% target).

**Donor scaling on Perez 2022** (400 cells/donor, genes halved or lowered 30%, 6 studies/row):

| Donors | Changed genes | Found, v0.13.0 | Found, v0.14.0 | Found, edgeR told the types | Wrong of all named, v0.14.0 | Wrong of all named, edgeR |
|---:|---:|---:|---:|---:|---:|---:|
| 20 donors | 5,082 | 4 | **563** | 720 | 3.8% | 3.5% |
| 40 donors | 5,980 | 125 | **1,220** | 745 | 4.2% | 11.9% |
| 80 donors | 9,486 | 433 | **2,929** | 1,288 | 2.8% | 3.5% |
| 160 donors | 11,420 | 1,110 | **4,644** | 1,350 | 3.8% | 3.4% |
| 260 donors | 12,542 | 1,605 | **5,877** | 1,443 | 5.0% | 4.9% |

### Real cohorts, with counts

| Cohort | Samples | Cells changed, v0.13.0 | Cells changed, v0.14.0 | Genes, v0.13.0 | Genes, v0.14.0 |
|---|---:|---:|---:|---:|---:|
| Kang 2018, interferon β | 16 | 91% | **100%** | 1,619 | **3,934** |
| Hagai 2018, LPS, four species | 25 | 39% | **60%** | 296 | **1,511** |
| Smillie 2019, ulcerative colitis, four PCAs | 88 | 0–13% | **36–45%** | 0–1 | **2,478–3,448** |
| Stephenson 2021, COVID-19 | 113 | 79% | **100%** | 4,255 | 1,655 |
| Perez 2022, lupus, 1.26 million cells | 274 | 97% | **100%** | 6,637 | **10,329** |

With counts, Perez 1.26M takes 35.9 min and 33.6 GB on 16 CPU cores (13.1 min and 15.7 GB in v0.13.0); Kang takes 130 s on 8 cores (26 s in v0.13.0). Paired GPU cohort runs are below and in Figure 3A.

### Multi-Cohort Abundance Parity (v0.14.0 vs v0.13.0)

Without counts, abundance ranking and calling preserve v0.13.0 parity across every multi-cohort suite (no mean shifts by > 0.2 pp):

- **120 unseen-seed 6-cohort scenarios (`align="auto"`):** AUPRC 0.5025 → **0.5027**, AUROC 0.7659 → **0.7660**, F1 **0.1330** (27 called, FDP **0.0215**).
- **120 6-cohort development scenarios (`align="auto"`):** AUPRC 0.4605 → **0.4603**, AUROC 0.7295 → **0.7294**, F1 **0.1008** (30 called, FDP **0.0556**).
- **90 Open Mirror scenarios (5 cohorts × 6 regimes + 40 R7 nulls):** Mean AUPRC 0.7697 → **0.7700**, AUROC 0.8432 → **0.8450**, F1 0.4636 → **0.4621** (67 → **68** called, FDP 0.2335 → **0.2327**), with **0/20** R7a and **0/20** R7b nulls.
- **144 multi-cohort mirror scenarios (`align="auto"`):** Identical **0.7457** AUPRC, **0.8212** AUROC, **0.4353** F1 (**106** called, FDP **0.2598**).
- **Dann 2022 planted-DA (25k cells):** Identical **0.9114** AUPRC, **0.9902** AUROC, **0.8591** TPR, **0.7979** F1, **0.2551** FDP, **0** shuffle/rotation/scale/role-swap/donor-relabel flips, and **0.00104** 5-seed flip rate.

### Calibration and compositional closure

![Calibration and compositional closure](figures/fig1_calibration_and_closure.png)

| Null / Invariance Test (v0.14.0 vs v0.13.0) | Fulcrum v0.14.0 Result |
|---|---|
| Kang 3× UMI thinning + refit PCA, raw counts given (70 splits) | **5/70** DA (122.4 cells; v0.13.0: 59/70, 755.1), **4/70** state, **2/70** gene |
| Kang real-DA Poisson redraw (5 seeds) / Kong 10× Poisson redraw | **0/5** state & **0/5** gene (v0.13.0: 2/5 state); Kong **0/10** DA, **0/10** state, **0/10** gene |
| Kong 60 count-thinning runs (2×/5×) | **2/60** state, **2/60** gene (3.3%; v0.13.0: 1/60 state, 2/60 gene) |
| Real donor shuffles: Wilk 50 + Kong 50 (100 perms) | **3/100** DA, **4/100** state, **3/100** gene (all ≤ 5% nominal) |
| Open Mirror R7 real donor shuffles (5 cohorts, 40 perms) | **0/20** R7a full, **0/20** R7b 3-vs-3 (abstains at α = 0.05) |
| Perez 10× arm-depth (274 samples, 80 aligned / 40 unaligned) | 10/80 aligned (v0.13.0: 9/80), 12/40 unaligned (v0.13.0: 12/40) |
| Severe 100× depth imbalance (`6v6`, `2v13`, `10v10` no-SD/SD) | **2/100** (`6v6`), **0/100** (`2v13`), **2/200** no-SD, **5/200** SD |
| Deep minority 1×40k vs 29×900 / 2×30k vs 13×600 (`auto`) | **0/60** (1×40k), **0/60** (2×30k); unaligned 5/60 & 5/60 |
| Shifted shallow 1×900 vs 19×9k / 29×9k (0.5 SD shift) | 28/200 (1v19, v0.13.0: 27/200), 25/200 (1v29); equal-depth 1/100 |
| Unequal donor SD (`3v12`, `6v18` 3× SD; `10v30` 2× SD; 400 runs) | 33/400, 29/400, 32/400 DA; HallPooled 15v15 **5/100** gene (nominal) |
| Kang `block_key` (6 renamings) & patient-factor (14 renamings) | **0** DA & **0** state flips, **0.00000** max FDR drift on GPU (≤ 0.00002 across hosts; v0.13.0: 53 flips) |
| Kang 5-seed (without counts) / Dann 5-seed / Gaussians (10k–250k) | **0.00000** Kang flips (without counts); 0.00104 Dann flips; **0** false cells |
| Real-cohort 5-seed with counts (Kang, Wilk, Stephenson, Hagai) | State pair-disagree **0.0–1.3%** (Kang/Stephenson/Wilk), 35.0% (Hagai); DA pair-disagree 22.2–53.9% (6.5–51.5% all-cell flips across 4-look thinning) |

**Compositional closure benchmark (5× expansion of 50% → 83.3% of cells, `~ condition + batch`):**

| Method | Unchanged false calls | TPR | AUPRC | Wall time |
|---|---:|---:|---:|---:|
| **Fulcrum v0.14.0** | **0.104%** | **1.000** | **1.000** | 2.79 s |
| Milo (k = 30) | 98.6% | 0.008 | 0.431 | 1.3 s |
| Milo (k = 100) | 99.4% | 0.001 | 0.430 | 2.0 s |
| CNA | 99.5% | 0.971 | 0.656 | 0.4 s |
| DESeq2 (oracle clusters) | 3.2% | 1.000 | 1.000 | 0.2 s |
| scCODA (oracle clusters) | 0.027% | 1.000 | 1.000 | 45.2 s |

*Comparator values from our v0.9.1 official clean benchmark (3 seeds; 1 seed for scCODA); Fulcrum v0.14.0 and v0.13.0 match identically on all closure accuracy metrics.*

### Power and abundance vs state decomposition

![Power and abundance vs state decomposition](figures/fig2_power_and_decomposition.png)

| Benchmark (`~ condition + batch`) | Fulcrum v0.14.0 | Milo (k=30) | Milo (k=100) | CNA | DESeq2 (oracle) |
|---|---:|---:|---:|---:|---:|
| Rare 0.5% subpopulation — AUPRC | **0.746** | 0.244 | 0.153 | 0.232 | 0.022 |
| Rare 0.5% subpopulation — TPR | **0.551** | 0.010 | 0.004 | 0.000 | 0.000 |
| Rare 0.5% subpopulation — FDP | 0.232 | 0.033 | 0.000 | 0.000 | 0.000 |
| Continuous gradient — AUPRC | **0.986** | 0.966 | 0.989 | 0.959 | 0.962 |
| Continuous gradient — TPR | **0.974** | 0.526 | 0.908 | 0.914 | 0.985 |
| Continuous gradient — FDP | 0.143 | 0.007 | 0.050 | 0.131 | 0.186 |
| Continuous gradient — Null-branch FP | **0.000** | — | — | — | — |
| Extreme closure (50% → 83%) — AUPRC | **1.000** | 0.431 | 0.430 | 0.656 | 1.000 |
| Extreme closure (50% → 83%) — TPR | **1.000** | 0.008 | 0.001 | 0.971 | 1.000 |
| Extreme closure (50% → 83%) — Unchanged FP | **0.0010** | 0.986 | 0.994 | 0.995 | 0.032 |
| Multi-covariate confounded — AUPRC | **1.000** | 0.958 | 0.999 | 0.954 | 1.000 |
| Multi-covariate confounded — TPR | **0.997** | 0.276 | 0.972 | 0.874 | 1.000 |
| Multi-covariate confounded — FDP | **0.00004** | 0.003 | 0.011 | 0.117 | 0.116 |

### Held-out single-cell cohorts & GPU scale

![Clinical cohorts and production scaling](figures/fig3_clinical_and_scale.png)

| Cohort (paired GPU runs) | Size | DA time (GPU) | DA sig | State sig | DE genes (FDR ≤ 0.05) | Shuffled null |
|---|---|---:|---:|---:|---:|---|
| Stephenson 2021 COVID-19 PBMC | 59,873 cells, 113 patients | 14.8s (L4) | 10.4% | 97.1% | 829 (1,655 recovered counts; 100.0% state) | — |
| Hagai 2018 4-species LPS | 77,642 cells, 25 samples | 262.6s (H200, logged; 421.6s L4 counts) | 23.0% | 76.6% | 742 (1,511 recovered counts; 59.8% state) | **1/10** DA, **0/10** state, **0/10** gene |
| Smillie 2019 ulcerative colitis (88 biopsies, 30 subjects) | 235,229 cells, 88 biopsies | 328.9s (L4, full) | 34.5% | **43.5%** | **2,478** (2,478–3,448 across 4 PCAs) | — |
| Zhang 2021 breast cancer | 150,985 cells, 44 samples | 23.1s (H100, v0.12.0) | 38.4% | — | — | **0/10** |

- **Abundance-only Perez 1.26M (274 samples, 1,263,676 cells) runs 1.1–1.2× faster everywhere:** H200 aligned **70.6 s** (vs 86.7 s; unaligned **32.8 s** vs 36.4 s), L4 aligned **150.6 s / 2.15 GiB** (vs 177.6 s / 2.16 GiB), 32-core CPU **289.1 s / 3.39 GiB** (vs 332.9 s / 3.37 GiB), and 8-core 4-level omnibus **92.3 s / 1.73 GiB** (vs 105.0 s / 1.67 GiB, **0** flips 1 vs 8 OpenBLAS threads).
- **Many-leaf bounded memory & 1M synthetic scale:** 2M × 2,000d (`M=622`, **1.37 GiB / 45.1 s** on L4), 2M × 1,000d (`M=797`, **1.71 GiB / 53.2 s** on L4), 1M × 1,000d 4-level omnibus (`M=600`, **1.25 GiB / 23.0 s** on 8 CPU cores), 6-cluster 100k/1M H200 **1.09 s / 2.54 s** (`align="auto"`), 10M cells **7.1 s / 1.72 GiB** (historical v0.9.0 H100).

## Limitations

- **Small cohorts (`D_arm < 4` or `G_block < 6`) & multi-DOF contrasts:** With 3 vs 3 donors, exact two-sided permutation has `p_min = 1/10 = 0.10` and cannot reject at `alpha = 0.05`. Count expression uses random-direction signs when fewer than `1 / alpha` permutations exist, abstains on 1-vs-N or 2-pair designs, and multi-DOF (`q >= 2`) contrasts test abundance without depth thinning using the v0.13.0 linear expression test.
- **Non-count & uniform-shift limits:** Depth-shifted `log1p`, binary 0/1, and `sqrt` inputs need raw counts via `layer=` or `log_depth` in `design`. A uniform shift across ≥ 60% of genes cannot be separated from library size without spike-ins.
- **Identical majority shifts:** `reference_weight_share < 0.5` warns (with `alt_reference_lfc_shift`) when no coherent mode holds ≥ 50% of reference weight.
- **Unordered nominal omnibus coding:** Bare unordered categorical omnibus targets (`x`, `Q('x')`, `C(x)`) are coded with sorted levels; ordered factors, scalar contrasts, and explicit Patsy specs keep their requested coding.

<details><summary>Fixed internal constants</summary>

Fulcrum exposes zero dataset-specific tuning knobs. Fixed conventions in `src/fulcrum/` are audited below (**25** open sensitive constants remain tracked: 19 from v0.13.0, 2 in `multires.py`, and 4 in `expression.py`).

| Module | Fixed constants | Role |
|---|---|---|
| `quantize.py` | Harmonic `effective_depth` (`card(S) > D/2`); `min(1/n_eff_donor, 0.5)`; top min(3, k_act) axes; 256 bins; 7-start EM; var floor; `lp >= -50`; GPU N ≥ 50k | Stray- & deep-minority-safe leaves (7 of 25 tracked) |
| `wfr.py` | Two-pass KL-UOT (`n_passes = 2`, tol 1e-6); coherence `r_pair` (`q25`, `0.5*d_intra`, `2*r_pair`, `4*global_iso`, `0.1*tau`); `dm_counts >= 4`; ±1.5 clip; 64-peer | Pairwise Fréchet alignment (6 of 25 tracked) |
| `gauge.py`, `glmm.py` | Cauchy floor `0.25*se_med^2`, 0.5 breakdown, zero-leaf pruning; thin-SVD PQL (tol 1e-10, 500 cap, damp 0.5), `eta` in [-12, 18], `sigma2_0` in [0, 4], lev ≤ 0.90 | Compositional gauge & nuisance NB-GLMM (3 of 25 tracked) |
| `multires.py` | `LOG_EFFECT_VAR = 1.0`; prior `(1 - 1/M)/log(M)`; Webb-6 (`±sqrt(0.5, 1, 1.5)`); `0.1 × τ_comp`; 0.9 clamp; adaptive Wilson stop (32,768 cap); 15-pt SURE; tiling | Multi-resolution community inference (2 of 25 tracked) |
| `depth.py`, `expression.py`, `looks.py` | Effect sizes 1 & 1/4; changed-gene prior G^(-1/2); 4 looks; log scale; [full list & sensitivity](docs/DEPTH_AND_EXPRESSION.md#what-is-fixed) | Equal depth & hierarchical expression (4 of 25 tracked) |
| `calibration.py`, `intrinsic.py` | Exact orbit `p_min`; 36-pt GCV; NB zero-truncation exposure debiasing (`it <= 1`); cross-gene median-pooled Hall (1992) gene `t` | Omnibus calibration & linear fallback (3 of 25 tracked) |

</details>

## Citation

See [`CITATION.cff`](CITATION.cff), or use:

```bibtex
@software{tarashansky2026fulcrum,
  author  = {Tarashansky, Alexander},
  title   = {Fulcrum: Zero-Tuning Continuous Manifold Differential Abundance and Transcriptional State-Shift Inference},
  version = {0.14.0},
  year    = {2026},
  url     = {https://github.com/openevidence/fulcrum}
}
```

## License

MIT License. Copyright (c) 2026 Alexander Tarashansky, OpenEvidence.
