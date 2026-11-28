"""Stage 4 closure: our likelihoods reproduce the published flat LCDM posteriors (mean within 0.2 sigma, width within 5%)."""
import numpy as np
import pytest

from wtsearch import stage4_data as s4
from wtsearch.models import SHIFT_SYMMETRIC_G3_G4_K as SEC5, M, s
from test_background import HC, PARAMS

pytestmark = pytest.mark.skipif(not s4.RAW.exists(), reason="run data/fetch.sh first")
H_I = 2 / 15  # Fig. 3 start
SEC5_M0_BEST = [0.30599226, -1.12573734, -4.72006118]  # Omega_m today, log10(-s), log10(phidot_i / H_c): DESI + DES-Dovekie


def sec5_m0(x, Lambda=0.0):
    return s4.expansion(SEC5, {**PARAMS, M: 0.0, s: -10**x[1]}, Lambda, H_I, 10**x[2] * HC, x[0], 1e4 / HC)


def agrees(x, chi2, mean, std):
    p = np.exp(-(chi2 - chi2.min()) / 2) / np.exp(-(chi2 - chi2.min()) / 2).sum()
    m = (p * x).sum()
    return abs(m - mean) < 0.2 * std and abs(np.sqrt((p * (x - m)**2).sum()) / std - 1) < 0.05


def test_desi_dr2_bao():
    """arXiv:2503.14738 Eq. 17: Omega_m = 0.2975 +- 0.0086, h r_d = 101.54 +- 0.73 Mpc."""
    bao = s4.load_bao()
    om, hrd = np.meshgrid(np.linspace(0.25, 0.35, 101), np.linspace(97, 106, 91), indexing="ij")
    chi2 = np.vectorize(lambda o, h: s4.chi2(s4.bao_model(s4.lcdm(o), bao, h), bao))(om, hrd)
    assert agrees(om, chi2, 0.2975, 0.0086) and agrees(hrd, chi2, 101.54, 0.73)


@pytest.mark.parametrize("load, mean, std", [(s4.load_dovekie, 0.330, 0.015), (s4.load_pantheonplus, 0.334, 0.018)])
def test_sn_only(load, mean, std):
    """SN only: DES-Dovekie (arXiv:2511.07517) and Pantheon+ (arXiv:2202.04077), from their abstracts."""
    data, om = load(), np.linspace(0.2, 0.5, 301)
    assert agrees(om, np.array([s4.chi2(s4.sn_model(s4.lcdm(o), data), data) for o in om]), mean, std)


def test_m0_expansion_independent_of_lambda():
    """With M = 0 the phi shift removes Lambda completely, so the fits below hold for any Lambda."""
    z = np.linspace(0, 2.5, 50)
    assert all(np.allclose(sec5_m0(SEC5_M0_BEST, lam)(z), sec5_m0(SEC5_M0_BEST)(z), rtol=1e-6) for lam in (1.0, 1e8))


def test_sec5_as_published_fits_like_lcdm():
    """Fig. 3 run with today where Omega_m = om0 (one parameter, like LCDM): the same chi2 as LCDM."""
    sn = s4.load_dovekie()
    published = s4.fit(lambda x: s4.expansion(SEC5, PARAMS, 1.0, H_I, 3e-5 * HC, x[0], 2e3 / HC), [0.3], sn)
    assert abs(published[0] - s4.fit(lambda x: s4.lcdm(x[0]), [0.3], sn)[0]) < 0.05


def test_sec5_m0_best_fit_is_fine_tuned():
    """M = 0 best fit has chi2 6.1 below LCDM (1645.28), but moving phidot_i by 0.02% costs over 1000."""
    bao, sn = s4.load_bao(), s4.load_dovekie()
    chi2 = lambda x: s4.total_chi2(sec5_m0(x), bao, sn)
    assert abs(chi2(SEC5_M0_BEST) - 1639.20) < 0.05 and chi2(np.add(SEC5_M0_BEST, [0, 0, 1e-4])) > 3000


def test_mocks_have_the_data_covariance():
    """At the true model, mock chi2 averages to the number of measurements (less one for the SN offset)."""
    rng = np.random.default_rng(1)
    for data, n_mocks in ((s4.load_bao(), 400), (s4.load_dovekie(), 10)):
        dof = np.linalg.matrix_rank(data[3])
        draws = [s4.chi2(data[2], s4.mock(data, data[2], rng)) for _ in range(n_mocks)]
        assert abs(np.mean(draws) / dof - 1) < 3 * np.sqrt(2 / (n_mocks * dof))
