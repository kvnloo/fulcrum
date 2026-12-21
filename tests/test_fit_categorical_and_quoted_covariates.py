"""Regression tests for unused categorical levels and Q()-quoted design covariates."""
from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import fulcrum


def _make_adata():
    rng = np.random.default_rng(17)
    n_samples = 9
    cells_per = 16
    n_cells = n_samples * cells_per
    Z = rng.normal(size=(n_cells, 4)).astype(np.float32)
    samples = [f"s{i}" for i in range(n_samples) for _ in range(cells_per)]
    conds = (["ctrl"] * 3 + ["trt"] * 3 + ["veh"] * 3)
    cell_conds = [c for c in conds for _ in range(cells_per)]
    obs = pd.DataFrame(
        {
            "sample": pd.Categorical(samples),
            "condition": pd.Categorical(cell_conds, categories=["ctrl", "trt", "veh"]),
            "treat-arm": cell_conds,
        },
        index=[f"c{i}" for i in range(n_cells)],
    )
    adata = ad.AnnData(X=np.zeros((n_cells, 2), dtype=np.float32), obs=obs)
    adata.obsm["X_pca"] = Z
    return adata


def test_fit_handles_unused_categorical_levels_in_subsetted_adata():
    adata = _make_adata()
    sub = adata[adata.obs["condition"] != "veh"].copy()
    # Unused cohort level retained in CategoricalDtype (e.g. fixed schema or AnnData view)
    sub.obs["condition"] = pd.Categorical(sub.obs["condition"], categories=["ctrl", "trt", "veh"])
    assert "veh" in sub.obs["condition"].cat.categories

    clean = sub.copy()
    clean.obs["condition"] = clean.obs["condition"].cat.remove_unused_categories()

    res_sub = fulcrum.fit(sub, design="~ condition", sample_key="sample", align="none", n_draws=32, seed=0)
    res_clean = fulcrum.fit(clean, design="~ condition", sample_key="sample", align="none", n_draws=32, seed=0)

    assert "veh" in sub.obs["condition"].cat.categories  # caller obs is not mutated
    np.testing.assert_allclose(res_sub.da_lfc, res_clean.da_lfc, rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(res_sub.da_fdr, res_clean.da_fdr, rtol=1e-6, atol=1e-6)

    # fit_arrays() directly with cohort sample_meta containing an unused categorical level
    cohort_meta = adata.obs.groupby("sample", observed=True).first()
    res_arr = fulcrum.fit_arrays(
        Z=sub.obsm["X_pca"],
        sample_ids=sub.obs["sample"].astype(str).to_numpy(),
        sample_meta=cohort_meta,
        design="~ condition",
        align="none",
        n_draws=32,
        seed=0,
    )
    np.testing.assert_allclose(res_arr.da_lfc, res_clean.da_lfc, rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize("design", ['~ Q("treat-arm")', "~ Q('treat-arm')"])
def test_fit_validates_invariance_for_quoted_covariates(design: str):
    adata = _make_adata()
    sub = adata[adata.obs["condition"] != "veh"].copy()

    # Constant within sample succeeds
    res = fulcrum.fit(sub, design=design, sample_key="sample", align="none", n_draws=32, seed=0)
    assert np.all(np.isfinite(res.da_lfc))

    # Varying within sample must raise ValueError
    sub_bad = sub.copy()
    sub_bad.obs.iloc[0, sub_bad.obs.columns.get_loc("treat-arm")] = "trt"
    with pytest.raises(ValueError, match=r"Covariate 'treat-arm' is not constant within sample_key='sample'"):
        fulcrum.fit(sub_bad, design=design, sample_key="sample", align="none", n_draws=32, seed=0)
