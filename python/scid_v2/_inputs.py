"""Use the published scID R engine directly from a Scanpy workflow."""

import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


def _select_expression(object_or_path, layer):
    if isinstance(object_or_path, (str, Path)):
        object_or_path = ad.read_h5ad(object_or_path)
    if not isinstance(object_or_path, ad.AnnData):
        raise TypeError("Pass AnnData or a path to an .h5ad file")
    obj = object_or_path
    if obj.isbacked:
        raise ValueError("Pass an in-memory AnnData object (backed matrices are not supported)")
    if not obj.obs_names.is_unique or not obj.var_names.is_unique:
        raise ValueError("Cell and gene IDs must be unique")
    if layer == "X":
        if "X" in obj.layers:
            raise ValueError("Layer name 'X' conflicts with .X; rename the named layer explicitly")
        selected = obj.X
    elif layer in obj.layers:
        selected = obj.layers[layer]
    else:
        raise ValueError(f"No layer named {layer!r}")
    if selected is None:
        raise ValueError("The selected expression matrix is empty")
    return obj, selected


def _encode_numpy_scalar(value):
    if isinstance(value, np.generic):
        if value.dtype.kind in ("i", "u"):
            return int(value)
        if value.dtype.kind == "f":
            return float(value)
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serializable")


def _run_bridge(obj, expression, request, rscript):
    # AnnData is cells x genes; the legacy R engine requires genes x cells.
    matrix = sparse.coo_matrix(expression.T)
    request.update({"genes": obj.var_names.tolist(), "cells": obj.obs_names.tolist()})
    here = Path(__file__).resolve().parent
    if rscript != "Rscript" and Path(rscript).exists():
        rscript = str(Path(rscript).resolve())
    with TemporaryDirectory(prefix="scid-") as temp:
        directory = Path(temp)
        (directory / "input.json").write_text(
            json.dumps(request, allow_nan=False, default=_encode_numpy_scalar),
            encoding="utf-8",
        )
        # The gene and cell axes have distinct IDs even when their values are symmetric.
        mmwrite(directory / "input.mtx", matrix, precision=17, symmetry="general")
        try:
            run = subprocess.run(
                [rscript, "--vanilla", str(here / "_bridge.R"), temp],
                cwd=directory,
                capture_output=True,
                text=True,
                check=False,
            )
        except FileNotFoundError as error:
            raise RuntimeError("Put Rscript on PATH or pass its path via rscript=") from error
        if run.returncode:
            raise RuntimeError(f"scID failed:\n{run.stderr.strip() or run.stdout.strip()}")
        return json.loads((directory / "output.json").read_text(encoding="utf-8"))


def _reference_labels(reference, label_key):
    if label_key not in reference.obs.columns:
        raise ValueError("Choose an existing reference .obs label column")
    labels = reference.obs[label_key]
    if labels.isna().any():
        raise ValueError("The reference label column has missing entries")
    return labels.astype(str).tolist()


def fit_anndata(reference, *, label_key, layer, log_fc=0.5, rscript="Rscript"):
    """Fit reusable reference weights from explicit labels and raw counts.

    reference may be an AnnData object or an .h5ad path. Returns
    (signature_weights, marker_table); no target is needed or seen.
    """
    reference, expression = _select_expression(reference, layer)
    result = _run_bridge(reference, expression, {
        "operation": "fit",
        "labels": _reference_labels(reference, label_key),
        "log_fc": log_fc,
    }, rscript)
    return result["weights"], pd.DataFrame(result["markers"])


def score_anndata(target, signature_weights, *, layer,
                  allow_missing_genes=False, seed=None, rscript="Rscript"):
    """Return labels and scores keyed by target cell ID; do not modify the input.

    target may be an AnnData object or an .h5ad path. Select a normalized
    layer or explicitly select "X"; no normalization is performed.
    """
    target, expression = _select_expression(target, layer)
    result = _run_bridge(target, expression, {
        "operation": "score",
        "weights": signature_weights,
        "allow_missing_genes": allow_missing_genes,
        "seed": seed,
    }, rscript)
    cells = target.obs_names
    if result["cells"] != cells.tolist():
        raise RuntimeError("scID returned a different target cell order")
    scores = np.asarray(result["scores"], dtype=float)
    labels = pd.Series(result["labels"], index=cells, name="scid_label")
    return labels, pd.DataFrame(scores.T, index=cells, columns=result["populations"])
