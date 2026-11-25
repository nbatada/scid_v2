"""Fit and score scID signatures with AnnData and the scidv2 R package."""

from ._inputs import fit_anndata, score_anndata

__all__ = ["fit_anndata", "score_anndata"]
