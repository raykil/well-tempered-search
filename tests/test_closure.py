"""M0 closure test: the verifier must reproduce arXiv:2009.01720 before judging anything new."""
import pytest

from wtsearch import stage1_symbolic as s1
from wtsearch.models import KNOWN_MODELS

POSITIVE = [m for m in KNOWN_MODELS if m.expect_well_tempered]


@pytest.mark.parametrize("model", POSITIVE, ids=lambda m: m.name)
def test_lambda_cancels_for_published_models(model):
    assert s1.lambda_cancels(model)


@pytest.mark.parametrize("model", KNOWN_MODELS, ids=lambda m: m.name)
def test_well_tempered_verdict(model):
    try:
        residual = s1.degeneracy_residual(model)
        ok = s1.nondegenerate(model)
    except NotImplementedError:
        pytest.skip("stage 1b/1c not implemented yet (M0)")
    import sympy as sp
    verdict = s1.lambda_cancels(model) and ok and sp.simplify(residual) == 0
    assert verdict == model.expect_well_tempered
