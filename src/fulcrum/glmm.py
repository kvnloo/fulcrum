"""Donor-Level Multi-Covariate QuasiPoisson-Lognormal Laplace GLMM & Smyth EB Dispersion."""
from __future__ import annotations
from dataclasses import dataclass
import ast
import math
import warnings
import numpy as np
import pandas as pd
import patsy
from scipy.special import digamma, polygamma


def nuisance_basis(
    X0: np.ndarray,
    rtol: float = 1e-10,
    full_matrices: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Orthonormal basis Q for col(X0) and (if full_matrices=True) its complement B; safe for 0-column X0."""
    X0 = np.asarray(X0, dtype=np.float64)
    D = X0.shape[0]
    if X0.shape[1] == 0:
        Q = np.zeros((D, 0), dtype=np.float64)
        return (Q, np.eye(D, dtype=np.float64)) if full_matrices else (Q, np.zeros((D, 0), dtype=np.float64))
    U, s, _ = np.linalg.svd(X0, full_matrices=full_matrices)
    rank = int(np.sum(s > rtol * s[0])) if (s.size > 0 and s[0] > 0.0) else 0
    if full_matrices:
        return U[:, :rank], U[:, rank:]
    return U[:, :rank], np.zeros((D, 0), dtype=np.float64)


def _parse_linear_contrast_expr(expr: str, col_names: list[str]) -> np.ndarray | None:
    """Parse simple linear contrast expressions like 'group[T.C] - group[T.B]' or '0.5*a + 0.5*b - c'."""
    s = expr.strip()
    if not any(op in s for op in (" - ", " + ", "*")):
        return None
    terms: list[tuple[float, str]] = []
    buf = []
    sign = 1.0
    depth = 0
    for ch in s:
        if ch in "([":
            depth += 1
            buf.append(ch)
        elif ch in ")]":
            depth = max(depth - 1, 0)
            buf.append(ch)
        elif depth == 0 and ch in "+-" and len("".join(buf).strip()) > 0:
            terms.append((sign, "".join(buf).strip()))
            buf = []
            sign = 1.0 if ch == "+" else -1.0
        elif depth == 0 and ch in "+-" and len("".join(buf).strip()) == 0:
            sign = 1.0 if ch == "+" else -1.0
        else:
            buf.append(ch)
    if "".join(buf).strip():
        terms.append((sign, "".join(buf).strip()))
    if len(terms) < 2:
        return None
    vec = np.zeros(len(col_names), dtype=np.float64)
    for sgn, tok in terms:
        coef = sgn
        name = tok
        if "*" in tok:
            parts = tok.split("*", 1)
            try:
                coef *= float(parts[0].strip())
                name = parts[1].strip()
            except ValueError:
                return None
        if name not in col_names:
            return None
        vec[col_names.index(name)] += coef
    if float(np.linalg.norm(vec)) <= 1e-12:
        return None
    return vec


def _extract_q_col(node: ast.AST) -> str | None:
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "Q"
        and len(node.args) == 1
        and len(node.keywords) == 0
        and isinstance(node.args[0], ast.Constant)
        and isinstance(node.args[0].value, str)
    ):
        return node.args[0].value
    return None


def _bare_nominal_col(expr: str) -> str | None:
    """Return the column name iff expr is strictly x, Q('x'), C(x), or C(Q('x'))."""
    body = ast.parse(expr.strip(), mode="eval").body
    if (
        isinstance(body, ast.Call)
        and isinstance(body.func, ast.Name)
        and body.func.id == "C"
        and len(body.args) == 1
        and len(body.keywords) == 0
    ):
        body = body.args[0]
    if isinstance(body, ast.Name):
        return body.id
    return _extract_q_col(body)


def _scale_norm_col(col: np.ndarray) -> np.ndarray:
    """Affine-normalize a 1D finite column to [0, 1] by its span (ignoring ULP rounding on constant columns)."""
    arr = np.asarray(col, dtype=np.float64)
    lo = float(np.min(arr))
    span = float(np.max(arr)) - lo
    if span <= 1e-12 * max(float(np.max(np.abs(arr))), 1.0):
        return np.zeros_like(arr)
    return (arr - lo) / span


def _is_binary_numeric_col(col: np.ndarray) -> bool:
    """Return True iff a 1D finite design column has exactly two distinct values (scale-invariant)."""
    arr = np.asarray(col, dtype=np.float64)
    if arr.ndim != 1 or arr.size < 2 or not np.all(np.isfinite(arr)):
        return False
    lo = float(np.min(arr))
    span = float(np.max(arr)) - lo
    if span <= 1e-12 * max(float(np.max(np.abs(arr))), 1.0):
        return False
    return int(np.unique(np.round((arr - lo) / span, 9)).size) == 2


def build_design_matrix(
    sample_meta: pd.DataFrame,
    design: str,
    contrast: str | np.ndarray | list[float] | None = None,
) -> tuple[np.ndarray, list[str], list[int], np.ndarray | None, bool, str]:
    """
    Parse Patsy formula into full-rank numeric design matrix X (D, P) and target contrast column(s).

    Supports:
      - 1-DoF scalar contrasts (single column name or binary factor term),
      - Multi-DoF omnibus tests (3+ level factor term like 'severity' or spline 'bs(age, df=3)'),
      - Arbitrary linear contrast vectors (numeric array of length P or expression like 'group[T.C] - group[T.B]').

    Validates finite values, full column rank, and intercept presence (unless a zero-sum contrast is given).
    """
    meta = sample_meta.copy()
    # Coerce pandas nullable extension dtypes (Int64/Float64/boolean/string/ArrowDtype) to standard NumPy/object dtypes for Patsy (panbiota#14)
    for _col in list(meta.columns):
        _dt = meta[_col].dtype
        if isinstance(_dt, pd.CategoricalDtype):
            continue
        if isinstance(_dt, pd.api.extensions.ExtensionDtype):
            if pd.api.types.is_bool_dtype(_dt):
                meta[_col] = meta[_col].to_numpy(dtype=bool) if not meta[_col].isna().any() else meta[_col].to_numpy(dtype=object, na_value=np.nan)
            elif pd.api.types.is_numeric_dtype(_dt):
                meta[_col] = meta[_col].to_numpy(dtype=np.float64, na_value=np.nan)
            else:
                meta[_col] = meta[_col].to_numpy(dtype=object, na_value=np.nan)
    dm = patsy.dmatrix(design, data=meta, return_type="dataframe")
    if len(dm) != len(meta):
        n_dropped = len(meta) - len(dm)
        raise ValueError(
            f"Design formula {design!r} dropped {n_dropped} sample(s) due to missing/NaN values in sample metadata. "
            f"Impute or filter missing covariates before calling fulcrum.fit()."
        )
    X = dm.to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(X)):
        raise ValueError(f"Design matrix for {design!r} contains non-finite (NaN or infinite) values.")
    col_names = list(dm.columns)
    dinfo = dm.design_info
    D, P = X.shape



    term_is_cat: dict[str, bool] = {}
    col_is_cat: list[bool] = [False] * P
    for term_name, sl in dinfo.term_name_slices.items():
        term_obj = next((t for t in dinfo.terms if t.name() == term_name), None)
        if term_obj is None or len(term_obj.factors) == 0:
            is_cat = True
        else:
            is_cat = all(
                dinfo.factor_infos[f].type == "categorical"
                for f in term_obj.factors
                if f in dinfo.factor_infos
            )
        term_is_cat[term_name] = is_cat
        for idx in range(sl.start, sl.stop):
            col_is_cat[idx] = is_cat

    has_intercept = "Intercept" in col_names

    c_vec: np.ndarray | None = None
    contrast_label: str = ""
    if isinstance(contrast, (np.ndarray, list, tuple)):
        c_arr = np.asarray(contrast, dtype=np.float64).ravel()
        if c_arr.shape != (P,) or not np.all(np.isfinite(c_arr)) or float(np.linalg.norm(c_arr)) <= 1e-12:
            raise ValueError(f"Numeric contrast vector must be finite, non-zero, and have length {P}, got shape {c_arr.shape}.")
        c_vec = c_arr
        contrast_label = "linear_contrast"
    elif isinstance(contrast, str):
        c_parsed = _parse_linear_contrast_expr(contrast, col_names)
        if c_parsed is not None:
            c_vec = c_parsed
            contrast_label = contrast.strip()

    if c_vec is not None:
        if not has_intercept and abs(float(np.sum(c_vec))) > 1e-6:
            raise ValueError(
                f"No-intercept design {design!r} with non-zero-sum contrast {contrast!r} tests a group mean against zero. "
                f"Include an intercept (e.g. '~ group') or supply a difference contrast (e.g. 'group[B] - group[A]')."
            )
        # Check full rank before linear-contrast reparameterization
        s_v = np.linalg.svd(X, compute_uv=False)
        tol_r = max(D, P) * np.finfo(np.float64).eps * (float(s_v[0]) if len(s_v) > 0 else 1.0)
        if int(np.sum(s_v > tol_r)) < P:
            raise ValueError(f"Design matrix for {design!r} is rank-deficient; cannot evaluate linear contrast {contrast!r}.")
        _, _, Vt = np.linalg.svd(c_vec[None, :], full_matrices=True)
        N_c = Vt[1:, :]
        A = np.vstack([c_vec[None, :], N_c])
        X = X @ np.linalg.inv(A)
        col_names = [contrast_label] + [f"_nuis_{k}" for k in range(P - 1)]
        target_cols = [0]
        nz_c = np.where(np.abs(c_vec) > 1e-12)[0]
        target_is_cat = all(col_is_cat[j] for j in nz_c) or _is_binary_numeric_col(X[:, 0])
        # Keep nuisance-row strata iff every stratum either carries zero residual contrast weight
        # or contains at least two distinct target values (guarantees no target level is ever isolated
        # into its own stratum in WFR pullback or Stage-1 offsets, across 3+-level, cross-term, and
        # interaction-term contrasts alike).
        batch_strata = None
        nz_set = set(int(j) for j in nz_c)
        nuis_all_cat = all(col_is_cat[j] for j in range(P) if j not in nz_set)
        if (all(col_is_cat) or (target_is_cat and nuis_all_cat)) and P >= 2:
            X_nuis_n = np.column_stack([_scale_norm_col(X[:, j]) for j in range(1, P)])
            keys = [tuple(np.round(X_nuis_n[d], 6)) for d in range(D)]
            keys_arr = np.empty(len(keys), dtype=object)
            keys_arr[:] = keys
            _, cand_strata = np.unique(keys_arr, return_inverse=True)
            cand_strata = cand_strata.astype(np.int32)
            x_t = _scale_norm_col(X[:, 0])
            Q0, _, _ = np.linalg.svd(X[:, 1:], full_matrices=False)
            x_res = x_t - Q0 @ (Q0.T @ x_t)
            safe_strata = True
            for s_val in np.unique(cand_strata):
                grp = np.where(cand_strata == s_val)[0]
                if float(np.max(np.abs(x_res[grp]))) > 1e-9 and len(np.unique(np.round(x_t[grp], 6))) < 2:
                    safe_strata = False
                    break
            if safe_strata:
                batch_strata = cand_strata
        return X, col_names, target_cols, batch_strata, target_is_cat, contrast_label

    if not has_intercept:
        raise ValueError(
            f"Design formula {design!r} has no intercept; testing a single column without an intercept tests a group mean "
            f"against zero. Include an intercept (e.g. '~ group') or pass an explicit difference contrast (e.g. 'group[B] - group[A]')."
        )

    if contrast is None:
        non_int = [(name, sl) for name, sl in dinfo.term_name_slices.items() if name != "Intercept"]
        if len(non_int) == 0:
            raise ValueError(f"Design formula {design!r} contains only an intercept and no non-intercept predictors.")
        first_term, first_sl = non_int[0]
        first_cols = list(range(first_sl.start, first_sl.stop))
        if len(first_cols) == 0:
            raise ValueError(f"Default contrast term {first_term!r} produced 0 design columns (constant factor with only one level).")
        if len(first_cols) > 1:
            raise ValueError(
                f"Default contrast term {first_term!r} is a multi-level factor with {len(first_cols)} design columns "
                f"({[col_names[i] for i in first_cols]}). Specify contrast={first_term!r} for a multi-DoF omnibus test "
                f"or an explicit column name (e.g. {col_names[first_cols[0]]!r})."
            )
        target_cols = first_cols
        contrast_label = col_names[target_cols[0]]
    else:
        assert isinstance(contrast, str)
        if contrast in col_names:
            target_cols = [col_names.index(contrast)]
            contrast_label = contrast
        elif contrast in dinfo.term_name_slices:
            sl = dinfo.term_name_slices[contrast]
            target_cols = list(range(sl.start, sl.stop))
            if len(target_cols) == 0:
                raise ValueError(f"Contrast term {contrast!r} produced 0 design columns (constant factor with only one level).")
            contrast_label = contrast if len(target_cols) > 1 else col_names[target_cols[0]]
        else:
            matches = []
            for term in dinfo.terms:
                if len(term.factors) != 1:
                    continue
                tname = term.name()
                if tname == f"C({contrast})" or tname.startswith(f"C({contrast},"):
                    sl = dinfo.term_name_slices[tname]
                    matches.extend(range(sl.start, sl.stop))
            if len(matches) == 0:
                raise ValueError(f"Contrast {contrast!r} not found in design columns {col_names}.")
            target_cols = matches
            contrast_label = contrast if len(target_cols) > 1 else col_names[target_cols[0]]

    target_set = set(target_cols)
    target_is_cat = all(col_is_cat[j] for j in target_cols) or (len(target_cols) == 1 and _is_binary_numeric_col(X[:, target_cols[0]]))

    if target_is_cat and len(target_cols) > 1:
        # Canonicalize only bare nominal targets (x, Q('x'), C(x), C(Q('x')))
        # never referenced inside any non-bare factor expression in the design.
        # Non-bare references are matched conservatively (by Name, string
        # Constant, or Attribute) so order-dependent Patsy expressions and
        # nuisance references in interaction models keep their exact coding.
        target_names: set[str] = set()
        non_bare_refs: set[str] = set()
        columns = set(meta.columns)
        for term in dinfo.terms:
            sl = dinfo.term_name_slices[term.name()]
            is_target_term = any(j in target_set for j in range(sl.start, sl.stop))
            for factor in term.factors:
                bare_col = _bare_nominal_col(factor.name())
                if bare_col is not None and bare_col in columns:
                    if is_target_term:
                        target_names.add(bare_col)
                    continue
                for node in ast.walk(ast.parse(factor.name().strip(), mode="eval")):
                    if isinstance(node, ast.Name) and node.id in columns:
                        non_bare_refs.add(node.id)
                    elif isinstance(node, ast.Constant) and isinstance(node.value, str) and node.value in columns:
                        non_bare_refs.add(node.value)
                    elif isinstance(node, ast.Attribute) and node.attr in columns:
                        non_bare_refs.add(node.attr)
        target_names -= non_bare_refs
        changed = False
        for name in sorted(target_names):
            value = meta[name]
            if isinstance(value.dtype, pd.CategoricalDtype) and not value.cat.ordered:
                categories = list(value.cat.categories)
                try:
                    canonical = sorted(categories)
                except TypeError:
                    # Mixed-type fallback order is arbitrary (e.g. repr sorts 10 before 2) but deterministic.
                    canonical = sorted(categories, key=lambda x: (type(x).__module__, type(x).__qualname__, repr(x)))
                if categories != canonical:
                    meta[name] = value.cat.reorder_categories(canonical)
                    changed = True
        if changed:
            return build_design_matrix(meta, design, contrast)

    nuis_terms = [
        name for name, sl in dinfo.term_name_slices.items()
        if name != "Intercept" and not any(j in target_set for j in range(sl.start, sl.stop))
    ]
    same_term_other_cols = [
        j for name, sl in dinfo.term_name_slices.items()
        if any(k in target_set for k in range(sl.start, sl.stop))
        for j in range(sl.start, sl.stop)
        if j not in target_set
    ]
    all_nuis_cat = all(term_is_cat.get(t, False) for t in nuis_terms) and (len(same_term_other_cols) == 0)
    if all_nuis_cat:
        nuis_cols = [
            j for j in range(P)
            if (j not in target_set) and (col_names[j] != "Intercept")
        ]
        if len(nuis_cols) == 0:
            batch_strata = np.zeros(D, dtype=np.int32)
        else:
            X_nuis_n = np.column_stack([_scale_norm_col(X[:, j]) for j in nuis_cols])
            keys = [tuple(np.round(X_nuis_n[d], 6)) for d in range(D)]
            keys_arr = np.empty(len(keys), dtype=object); keys_arr[:] = keys
            _, batch_strata = np.unique(keys_arr, return_inverse=True)
            batch_strata = batch_strata.astype(np.int32)
    else:
        batch_strata = None

    if batch_strata is not None and target_is_cat and (D - int(np.linalg.matrix_rank(X))) >= 1:
        _tt = np.column_stack([_scale_norm_col(X[:, j]) for j in target_cols])
        if all(float(np.max(np.ptp(_tt[batch_strata == _s], axis=0))) < 1e-6 for _s in np.unique(batch_strata)):
            batch_strata = None

    # Exact target-identifiability rank check (catches nested collinear designs like ~ condition + patient)
    # while cleanly pruning redundant nuisance-only columns (e.g. collinear batch/species indicators) via pivoted QR!
    nuis_all = [j for j in range(P) if j not in target_set]
    X0_raw = X[:, nuis_all]
    Xp_raw = X[:, target_cols]
    s_x0 = np.linalg.svd(X0_raw, compute_uv=False) if X0_raw.shape[1] > 0 else np.array([])
    tol_x0 = max(D, P) * np.finfo(np.float64).eps * (float(s_x0[0]) if len(s_x0) > 0 else 1.0)
    r_x0 = int(np.sum(s_x0 > tol_x0))
    s_full = np.linalg.svd(np.hstack([X0_raw, Xp_raw]), compute_uv=False)
    tol_full = max(D, P) * np.finfo(np.float64).eps * (float(s_full[0]) if len(s_full) > 0 else 1.0)
    r_full = int(np.sum(s_full > tol_full))
    if r_full < r_x0 + len(target_cols):
        raise ValueError(
            f"Design matrix for {design!r} is rank-deficient: target contrast {contrast_label!r} is collinear with nuisance covariates "
            f"(rank {r_full} < {r_x0 + len(target_cols)}). Remove collinear covariates or pass block_key=... for nested factors."
        )
    if r_x0 < X0_raw.shape[1]:
        # Reduce collinear nuisance columns cleanly via QR with column pivoting
        from scipy.linalg import qr as scipy_qr
        _, _, piv = scipy_qr(X0_raw, pivoting=True)
        keep_nuis = sorted(nuis_all[int(k)] for k in piv[:r_x0])
        keep_all = sorted(keep_nuis + list(target_cols))
        X = X[:, keep_all]
        col_names = [col_names[j] for j in keep_all]
        target_cols = [keep_all.index(j) for j in target_cols]

    return X, col_names, target_cols, batch_strata, target_is_cat, contrast_label


def smyth_eb_shrink(
    s2: np.ndarray,
    df: np.ndarray,
) -> tuple[np.ndarray, float, float, np.ndarray]:
    """Exact analytical Smyth (2004) Empirical Bayes variance moderation via digamma/trigamma moments."""
    s2 = np.asarray(s2, dtype=np.float64)
    df = np.maximum(np.asarray(df, dtype=np.float64), 1.0)
    valid = np.isfinite(s2) & (s2 > 0) & np.isfinite(df) & (df >= 1.0)
    if int(np.sum(valid)) < 3:
        s02 = float(np.median(s2[valid])) if np.any(valid) else 1.0
        return s2.copy(), 0.0, s02, df.copy()

    z = np.log(s2[valid])
    df_v = df[valid]
    e_z = z - digamma(0.5 * df_v) + np.log(0.5 * df_v)
    mean_ez = float(np.mean(e_z))
    var_ez = float(np.var(e_z, ddof=1)) - float(np.mean(polygamma(1, 0.5 * df_v)))

    if var_ez <= 1e-6:
        d0 = 1e6
        s02 = float(np.exp(mean_ez))
        return np.full_like(s2, s02), d0, s02, df + d0

    # Invert trigamma(d0 / 2) = var_ez via damped Newton iteration
    y = max(1.0 / var_ez, 1e-2)
    for _ in range(30):
        f_val = float(polygamma(1, y)) - var_ez
        if abs(f_val) < 1e-10:
            break
        fp_val = float(polygamma(2, y))
        step = f_val / fp_val
        y_new = y - step
        if y_new <= 1e-4:
            y = 0.5 * y
        else:
            y = y_new
    d0 = float(2.0 * y)
    s02 = float(np.exp(mean_ez + digamma(0.5 * d0) - math.log(0.5 * d0)))
    s2_post = (d0 * s02 + df * s2) / (d0 + df)
    return s2_post, d0, s02, df + d0


def smyth_eb_shrink_batch(
    s2_mat: np.ndarray,
    df_mat: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Exact vectorized 2D batch evaluation of Smyth (2004) Empirical Bayes variance moderation.
    Matches row-wise smyth_eb_shrink(s2_mat[b], df_mat[b]) identically across all B rows.
    Returns (s2_post (B, M), d0 (B,)).
    """
    s2 = np.asarray(s2_mat, dtype=np.float64)
    df = np.maximum(np.asarray(df_mat, dtype=np.float64), 1.0)
    B, M = s2.shape
    valid = np.isfinite(s2) & (s2 > 0.0) & np.isfinite(df) & (df >= 1.0)
    n_val = np.sum(valid, axis=1)  # (B,)

    s2_post = s2.copy()
    d0_out = np.zeros(B, dtype=np.float64)
    if not np.any(n_val >= 3):
        return s2_post, d0_out

    # Fast path when all rows have all entries valid (common case in DA score draws)
    all_valid = bool(np.all(valid)) and M >= 3
    if all_valid:
        half_df = 0.5 * df
        e_z = np.log(s2) - digamma(half_df) + np.log(half_df)
        mean_ez = np.mean(e_z, axis=1)
        var_ez = np.var(e_z, axis=1, ddof=1) - np.mean(polygamma(1, half_df), axis=1)
        small_v = var_ez <= 1e-6
        d0_out[small_v] = 1e6
        if np.any(small_v):
            s2_post[small_v] = np.exp(mean_ez[small_v])[:, None]
        act = ~small_v
        if np.any(act):
            ve = var_ez[act]
            y = np.maximum(1.0 / ve, 1e-2)
            for _ in range(30):
                f_val = polygamma(1, y) - ve
                upd = np.abs(f_val) >= 1e-10
                if not np.any(upd):
                    break
                fp_val = polygamma(2, y[upd])
                y_new = y[upd] - f_val[upd] / fp_val
                y[upd] = np.where(y_new <= 1e-4, 0.5 * y[upd], y_new)
            d0_a = 2.0 * y
            s02_a = np.exp(mean_ez[act] + digamma(0.5 * d0_a) - np.log(0.5 * d0_a))
            d0_out[act] = d0_a
            s2_post[act] = (d0_a[:, None] * s02_a[:, None] + df[act] * s2[act]) / (d0_a[:, None] + df[act])
        return s2_post, d0_out

    for bi in range(B):
        sp_b, d0_b, _, _ = smyth_eb_shrink(s2[bi], df[bi])
        s2_post[bi] = sp_b
        d0_out[bi] = d0_b
    return s2_post, d0_out


def _batched_wls(X: np.ndarray, W: np.ndarray, y: np.ndarray, ridge: float = 1e-7) -> tuple[np.ndarray, np.ndarray]:
    """Batched weighted least squares across M anchors: X (D, P), W (D, M), y (D, M) -> beta (M, P), XtWX (M, P, P)."""
    D, P = X.shape
    M = W.shape[1]
    XtWX = np.einsum("dp,dm,dq->mpq", X, W, X, optimize=True)
    # Scale-relative ridge floor for numerical invertibility
    tr_scale = np.maximum(np.trace(XtWX, axis1=1, axis2=2) / max(P, 1), 1.0)
    eye = np.eye(P, dtype=np.float64)[None, :, :]
    XtWX_reg = XtWX + (ridge * tr_scale)[:, None, None] * eye
    XtWy = np.einsum("dp,dm->mp", X, W * y, optimize=True)
    beta = np.linalg.solve(XtWX_reg, XtWy[:, :, None])[:, :, 0]
    return beta, XtWX_reg


def laplace_score_newton(
    C: np.ndarray,
    mu0: np.ndarray,
    kappa: np.ndarray,
    sigma2_0: np.ndarray,
    max_iter: int = 8,
    tol: float = 1e-8,
) -> np.ndarray:
    """
    Exact Poisson-Lognormal Laplace posterior mode u_hat solving:
      (C - mu0 * exp(u)) / kappa - u / sigma2_0 = 0
    Returns exact marginal score residual s = u_hat / sigma2_0, identically evaluated for
    both observed and resampled bootstrap counts.
    """
    pos = sigma2_0 > 0.0
    s2_pos = np.where(pos, sigma2_0, 1.0)
    inv_s2 = 1.0 / s2_pos
    k_safe = np.maximum(kappa, 1e-4)
    lam_k = mu0 / k_safe
    c_k = C / k_safe
    w_init = np.where(pos, s2_pos / (s2_pos + 1.0 / np.maximum(lam_k, 1e-8)), 0.0)
    u_lap = np.clip(w_init * np.log((C + 0.5) / (mu0 + 0.5)), -8.0, 8.0)
    for _ in range(max_iter):
        eu = np.exp(np.clip(u_lap, -12.0, 12.0))
        f_val = c_k - lam_k * eu - u_lap * inv_s2
        fp_val = -(lam_k * eu + inv_s2)
        step = np.where(pos, np.clip(-f_val / np.minimum(fp_val, -1e-12), -2.0, 2.0), 0.0)
        u_lap = np.clip(u_lap + step, -10.0, 10.0)
        if float(np.max(np.abs(step))) < tol:
            break
    return np.where(pos, u_lap * inv_s2, c_k - lam_k)


@dataclass
class NullOnlyFit:
    """Strictly contrast-blind nuisance-only (X0) PLN-GLMM fit for exchangeable score testing."""
    mu0: np.ndarray           # (D, M)
    W0: np.ndarray            # (D, M)
    score_resid: np.ndarray   # (D, M) exact Laplace score s_dm = u_hat / sigma2_0
    sigma2_0: np.ndarray      # (M,)
    phi_min: np.ndarray       # (M,) W0-weighted QuasiPoisson variance floor
    df_total: np.ndarray      # (M,) = d0 + (D - P)
    u_resid: np.ndarray       # (D, M) strictly contrast-blind HC2-corrected null latent residuals


def fit_null_only_batch(
    C: np.ndarray,
    log_offset: np.ndarray,
    X0: np.ndarray,
    P_full: int,
    kappa: np.ndarray | None = None,
) -> NullOnlyFit:
    """
    Fit strictly contrast-blind nuisance-only (X0) QuasiPoisson-Lognormal GLMM.
    Never accesses target contrast x_p -> evaluating observed or permuted contrasts via the
    identical score functional guarantees exact finite-sample exchangeability under H0.
    """
    C = np.maximum(np.asarray(C, dtype=np.float64), 0.0)
    D, M = C.shape
    P0 = X0.shape[1]
    if kappa is None:
        kappa = np.ones((D, M), dtype=np.float64)
    else:
        kappa = np.clip(np.asarray(kappa, dtype=np.float64), 1e-4, 1.0)
    off = np.asarray(log_offset, dtype=np.float64)[:, None]

    # Initialize nuisance-only log-rate
    rate0 = (C + 0.5) / np.exp(np.clip(off, -18.0, 18.0))
    eta0 = np.clip(np.log(np.maximum(rate0, 1e-8)), -18.0, 18.0)
    W_init = np.maximum(C + 0.5, 1.0)
    beta0, _ = _batched_wls(X0, W_init, eta0, ridge=1e-7)
    eta = np.clip(off + X0 @ beta0.T, -18.0, 18.0)
    sigma2_0 = np.full(M, 0.05, dtype=np.float64)
    df0 = max(float(D - P0), 1.0)

    # Uniform damped PQL/IRLS loop (zero iteration-indexed regime switch!)
    prev_dev = np.inf
    converged = False
    for _ in range(500):
        mu0 = np.maximum(np.exp(eta), 1e-8)
        W0 = 1.0 / (sigma2_0[None, :] + kappa / mu0)
        z_work = eta - off + np.clip((C - mu0) / mu0, -10.0, 10.0)
        sw = np.sqrt(W0).T                                       # (M, D)
        Aw = sw[:, :, None] * X0[None, :, :]                     # (M, D, P0)
        U_w, s_w, Vt_w = np.linalg.svd(Aw, full_matrices=False)
        tol_s = max(D, P0) * np.finfo(np.float64).eps * np.maximum(s_w[:, :1], 1e-30)
        keep_s = s_w > tol_s
        inv_s = np.where(keep_s, 1.0 / np.where(keep_s, s_w, 1.0), 0.0)
        Ut_y = np.einsum("mdr,md->mr", U_w, sw * z_work.T)
        beta_new = np.einsum("mrp,mr->mp", Vt_w, Ut_y * inv_s)
        prev_eta = eta
        beta0 = 0.7 * beta_new + 0.3 * beta0
        eta = np.clip(off + X0 @ beta0.T, -12.0, 18.0)
        step_b = float(np.max(np.abs(eta - prev_eta)))
        mu0 = np.maximum(np.exp(eta), 1e-8)

        U_keep = U_w * keep_s[:, None, :]
        h0 = np.clip(np.sum(U_keep * U_keep, axis=2).T, 0.0, 0.90)
        rel = (C - mu0) / mu0
        pois_var = kappa / mu0
        denom_h = np.maximum(1.0 - h0, 0.1)
        excess = rel * rel / denom_h - pois_var
        w_mom = W0 * W0
        s2_new = np.clip(np.sum(w_mom * excess, axis=0) / np.maximum(np.sum(w_mom, axis=0), 1e-30), 0.0, 4.0)
        step_s = float(np.max(np.abs(s2_new - sigma2_0)))
        sigma2_0 = 0.5 * s2_new + 0.5 * sigma2_0

        dev = float(np.mean(W0 * rel * rel))
        if step_b < 1e-10 and step_s < 1e-10 and abs(prev_dev - dev) < 1e-10 * max(prev_dev, 1.0):
            converged = True
            break
        prev_dev = dev
    if not converged:
        warnings.warn(
            "Null GLMM PQL did not reach 1e-10 fixed-point tolerance within 500 iterations.",
            UserWarning,
            stacklevel=3,
        )

    # Unified Smyth EB moderation of null biological dispersion
    s2_for_eb = np.maximum(sigma2_0, 1e-4)
    sigma2_0, _, _, _ = smyth_eb_shrink(s2_for_eb, np.full(M, df0))

    mu0 = np.maximum(np.exp(eta), 1e-8)
    s2_safe = np.maximum(sigma2_0, 0.0)[None, :]
    W0 = 1.0 / (s2_safe + kappa / mu0)
    score_resid = laplace_score_newton(C, mu0, kappa, sigma2_0[None, :])
    ss0 = np.sum((score_resid * score_resid) / np.maximum(W0, 1e-12), axis=0)

    # Smyth EB moderation of total null dispersion phi0 = ss0 / df0
    phi0_raw = np.maximum(ss0 / df0, 1e-4)
    _, d0, s02, _ = smyth_eb_shrink(phi0_raw, np.full(M, df0))
    df_full = max(float(D - P_full), 1.0)
    df_total = d0 + df_full

    pois_frac = (kappa / mu0) / (s2_safe + kappa / mu0)
    phi_min = np.clip(
        np.sum(W0 * pois_frac, axis=0) / np.maximum(np.sum(W0, axis=0), 1e-12),
        1e-3, 1.0,
    )

    # Strictly contrast-blind HC2-corrected null latent residuals for Mammen H0-PLN wild bootstrap!
    XtWX0 = np.einsum("dp,dm,dq->mpq", X0, W0, X0, optimize=True)
    tr_s = np.maximum(np.trace(XtWX0, axis1=1, axis2=2) / max(P0, 1), 1.0)
    XtWX0_inv = np.linalg.inv(XtWX0 + (1e-7 * tr_s)[:, None, None] * np.eye(P0)[None, :, :])
    h0_final = np.clip(np.einsum("dp,mpq,dq->dm", X0, XtWX0_inv, X0, optimize=True) * W0, 0.0, 0.90)
    log_res0 = np.clip(np.log((C + 0.5) / (mu0 + 0.5)), -4.0, 4.0) / np.sqrt(1.0 - h0_final)
    shrink_u = sigma2_0[None, :] / (sigma2_0[None, :] + kappa / mu0)
    u_raw = np.sqrt(np.clip(shrink_u, 0.0, 1.0)) * log_res0
    u_raw -= np.mean(u_raw, axis=0, keepdims=True)
    emp_var = np.sum(u_raw * u_raw, axis=0) / max(float(D), 1.0)
    scale_u = np.where(emp_var > 1e-10, np.sqrt(np.clip(sigma2_0 / np.maximum(emp_var, 1e-10), 0.25, 4.0)), 1.0)
    u_resid = u_raw * scale_u[None, :]

    return NullOnlyFit(
        mu0=mu0,
        W0=W0,
        score_resid=score_resid,
        sigma2_0=sigma2_0,
        phi_min=phi_min,
        df_total=df_total,
        u_resid=u_resid,
    )
