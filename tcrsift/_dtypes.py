# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Internal helpers for normalizing AnnData obs dtypes after h5ad round-trips.

anndata serialization is not dtype-preserving for object columns: string
columns are returned as ``Categorical``, bool columns as object/Categorical,
and integer columns as ``float64`` whenever NaN values were introduced. This
breaks downstream code that assumes the in-memory original dtype:

  - Categorical CDR3 columns reject ``.fillna("")`` and string concatenation
    (issue #11)
  - object/None bool columns can't be serialized back to h5ad (issue #3)
  - object columns of all-None values trip h5py during write (issue #5)

``rehydrate_obs(adata)`` re-pins the dtypes for the columns tcrsift owns,
to be called at pipeline-stage entry. Idempotent and cheap.
"""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd

# Columns tcrsift writes as plain Python strings. After an h5ad round-trip
# anndata returns them as pandas.Categorical, which rejects setitem with
# new categories.
_STRING_COLS: frozenset[str] = frozenset(
    {
        "CDR3_alpha",
        "CDR3_beta",
        "CDR3ab",
        "sample",
        "patient_id",
        "enrichment_method",
        "timepoint",
        "apc_type",
        "antigen_type",
        "antigen_description",
        "antigen_name",
        "antigen_sequence",
        "epitope_sequence",
        "mhc_allele",
        "antigen_names",
        "antigen_sequences",
        "epitope_sequences",
        "source",
        "control_sample",
        "expected_tcell_type",
        "Tcell_type",
        "tissue",
        "pre_sorted",
        "species",
        "TRA_1_v_gene",
        "TRA_1_d_gene",
        "TRA_1_j_gene",
        "TRA_1_c_gene",
        "TRB_1_v_gene",
        "TRB_1_d_gene",
        "TRB_1_j_gene",
        "TRB_1_c_gene",
        "TRA_1_contig_id",
        "TRB_1_contig_id",
        "TRA_1_vdj_aa",
        "TRA_1_vdj_nt",
        "TRB_1_vdj_aa",
        "TRB_1_vdj_nt",
        "TRA_1_partial_vdj_aa",
        "TRA_1_partial_vdj_nt",
        "TRB_1_partial_vdj_aa",
        "TRB_1_partial_vdj_nt",
        "TRA_1_cdr3",
        "TRB_1_cdr3",
        "TRA_2_cdr3",
        "TRB_2_cdr3",
        "TRA_2_v_gene",
        "TRA_2_j_gene",
        "TRB_2_v_gene",
        "TRB_2_j_gene",
    }
)

# Columns tcrsift writes as bool.
_BOOL_COLS: frozenset[str] = frozenset(
    {
        "has_TRA",
        "has_TRB",
        "has_both_chains",
        "multi_TRA",
        "multi_TRB",
        "multi_chain",
        "is_complete_clone",
        "is_doublet",
        "is_CD4",
        "is_CD8",
        "is_confident",
        "confident_and_complete",
        "TRA_pass_umi",
        "TRB_pass_umi",
        "filter:min_cd3",
        "filter:pass_qc",
        "filter:min_genes",
        "filter:max_genes",
        "filter:min_counts",
        "filter:max_counts",
        "filter:min_mito",
        "filter:max_mito",
    }
)

# Columns tcrsift writes as int.
_INT_COLS: frozenset[str] = frozenset(
    {
        "TRA_count",
        "TRB_count",
    }
)


def _to_clean_object_series(s: pd.Series) -> pd.Series:
    """Convert Categorical / Arrow StringDtype / nullable object columns to plain
    ``object`` with ``pd.NA`` / ``np.nan`` normalized to ``None`` for h5py.

    When 100% of entries are missing (``len(s) > 0``), returns ``float64`` ``NaN``
    because AnnData's ``write_h5ad`` rejects all-``None`` ``object`` arrays
    (``infer_dtype == 'empty'``), whereas ``float64`` ``NaN`` round-trips cleanly
    and supports ``.fillna("")`` / ``.isna()`` without error.
    """
    if len(s) > 0 and not s.notna().any():
        return pd.Series(np.nan, index=s.index, dtype=float)
    # Coerce non-null values (e.g. numeric timepoint/pool IDs) to str so
    # AnnData write_h5ad never fails with "Can't implicitly convert non-string
    # objects to strings" (#422).
    arr = s.astype("string").astype(object)
    return arr.where(pd.notna(arr), None)


def _coerce_bool_array(s: pd.Series) -> np.ndarray:
    """Coerce boolean / nullable / stringified boolean Series to plain ``bool``."""
    from ._schema import truthy_flag_series

    return truthy_flag_series(s).to_numpy(dtype=bool)


def rehydrate_obs(adata: ad.AnnData) -> ad.AnnData:
    """Normalize known obs columns (and any StringDtype columns) to the dtypes
    tcrsift and h5py expect.

    Mutates ``adata.obs`` in place; returns ``adata`` for chaining. Apply at
    every pipeline-stage entry and prior to ``write_h5ad`` to immunize against
    h5ad-roundtrip and Pandas 2.x/3.x ``StringDtype`` / ``pd.NA`` drift.

    Idempotent: re-running on already-normalized data is a no-op.
    """
    obs = adata.obs
    columns = set(obs.columns)

    for col in list(obs.columns):
        if col in _BOOL_COLS or col in _INT_COLS:
            continue
        s = obs[col]
        if col in _STRING_COLS or isinstance(s.dtype, pd.StringDtype):
            if s.dtype == np.dtype(float) and len(s) > 0 and not s.notna().any():
                continue
            if not pd.api.types.is_object_dtype(s) or s.isna().any():
                obs[col] = _to_clean_object_series(s)
        elif isinstance(s.dtype, pd.CategoricalDtype) and isinstance(
            s.cat.categories.dtype, pd.StringDtype
        ):
            obs[col] = pd.Series(
                pd.Categorical.from_codes(
                    s.cat.codes,
                    categories=s.cat.categories.astype(object),
                    ordered=s.cat.ordered,
                ),
                index=s.index,
            )
        elif pd.api.types.is_object_dtype(s) and s.isna().any():
            if len(s) > 0 and not s.notna().any():
                obs[col] = pd.Series(np.nan, index=s.index, dtype=float)
            else:
                non_na = s.dropna()
                if all(isinstance(x, str) for x in non_na):
                    obs[col] = s.where(pd.notna(s), None)
                elif all(isinstance(x, (bool, np.bool_)) for x in non_na):
                    obs[col] = s.astype("boolean")
                else:
                    inferred = s.where(pd.notna(s), np.nan).infer_objects()
                    if pd.api.types.is_object_dtype(inferred):
                        # Mixed scalar types (e.g. int + str + None) cannot be
                        # serialized by anndata.write_h5ad; stringify non-null values.
                        inferred = inferred.map(lambda x: None if pd.isna(x) else str(x))
                    obs[col] = inferred

    if isinstance(obs.index.dtype, pd.StringDtype):
        obs.index = obs.index.astype(object)

    var = getattr(adata, "var", None)
    if var is not None:
        for col in list(var.columns):
            if isinstance(var[col].dtype, pd.StringDtype):
                var[col] = _to_clean_object_series(var[col])
        if isinstance(var.index.dtype, pd.StringDtype):
            var.index = var.index.astype(object)

    for col in _BOOL_COLS & columns:
        if obs[col].dtype != np.dtype(bool):
            obs[col] = _coerce_bool_array(obs[col])

    for col in _INT_COLS & columns:
        if obs[col].dtype != np.dtype(np.int64):
            values = pd.to_numeric(obs[col], errors="coerce").to_numpy()
            mask = pd.isna(values)
            obs[col] = np.where(mask, 0, values).astype(np.int64)

    return adata
