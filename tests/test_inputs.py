import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from scid_v2 import score_anndata


@pytest.fixture
def scoring_inputs():
    rng = np.random.default_rng(99)
    lower = np.tril(rng.uniform(0, 1, size=(12, 12)), k=-1)
    expression = lower + lower.T
    expression[:6, :6] += 10
    expression[6:, 6:] += 10
    target = ad.AnnData(
        expression,
        obs=pd.DataFrame(index=[f"C{i}" for i in range(12)]),
        var=pd.DataFrame(index=[f"G{i}" for i in range(12)]),
    )
    weights = {"A": {"G0": 1, "G1": 0.5}, "B": {"G6": 1, "G7": 1}}
    return target, weights


@pytest.mark.parametrize("matrix_type", [np.asarray, sparse.csr_matrix], ids=["dense", "sparse"])
def test_symmetric_square_input_retains_gene_ids(scoring_inputs, matrix_type):
    target, weights = scoring_inputs
    rectangular = target[:, :-1].copy()  # The omitted gene has no signature weight.
    target.X = matrix_type(target.X)
    rectangular.X = matrix_type(rectangular.X)

    expected_labels, expected_scores = score_anndata(rectangular, weights, layer="X", seed=13)
    labels, scores = score_anndata(target, weights, layer="X", seed=13)

    pd.testing.assert_index_equal(labels.index, target.obs_names)
    pd.testing.assert_index_equal(scores.index, target.obs_names)
    pd.testing.assert_series_equal(labels, expected_labels)
    pd.testing.assert_frame_equal(scores, expected_scores, check_exact=True)


def test_numpy_numeric_scalars_match_builtin_values(scoring_inputs):
    target, weights = scoring_inputs
    target = target[:, :-1].copy()
    expected_labels, expected_scores = score_anndata(target, weights, layer="X", seed=13)

    weights["A"] = {"G0": np.int64(1), "G1": np.float32(0.5)}
    labels, scores = score_anndata(target, weights, layer="X", seed=np.uint32(13))

    pd.testing.assert_series_equal(labels, expected_labels)
    pd.testing.assert_frame_equal(scores, expected_scores, check_exact=True)


@pytest.mark.parametrize(
    "unsupported",
    [np.array([1]), np.array(1), np.bool_(True), np.timedelta64(1, "ns")],
    ids=["array", "zero-dimensional-array", "numpy-bool", "numpy-timedelta"],
)
def test_unsupported_numpy_values_are_rejected(scoring_inputs, unsupported):
    target, weights = scoring_inputs
    weights["A"]["G0"] = unsupported

    with pytest.raises(TypeError, match="not JSON serializable"):
        score_anndata(target, weights, layer="X")


@pytest.mark.parametrize("nonfinite", [np.float32(np.nan), np.float32(np.inf)],
                         ids=["nan", "infinity"])
def test_nonfinite_numpy_weights_are_rejected(scoring_inputs, nonfinite):
    target, weights = scoring_inputs
    weights["A"]["G0"] = nonfinite

    with pytest.raises(ValueError, match="Out of range float values"):
        score_anndata(target, weights, layer="X")
