"""Stage 2 closure: run_background reproduces the Sec. 5 runs of arXiv:2009.01720 (Figs. 1-3, units M_Lambda = 1)."""
import numpy as np
import pytest
import sympy as sp

from wtsearch.models import LINEAR_G4_K as LIN, SHIFT_SYMMETRIC_G3_G4_K as SEC5, Hc, Lam, M, Mpl, k, lam3, phi, s
from wtsearch.stage1_symbolic import field_equations
from wtsearch.stage2_background import (attracts, lambda_step, matter_era, reaches, run_background,
                                        survives_lambda_step)

HC = 1e-5
PARAMS = {Hc: HC, Mpl: 1e2, M: 1.0, lam3: -1.0, s: -0.1}  # Sec. 5.2
# arXiv:1805.00470 Eqs. 32-34 (c_1 = kappa = 1, M_pl^2 = 1e6 in units M = 1) is the Sec. 5 model with M = 0
PARAMS_1805 = {Hc: 1.0, Mpl: 1e3, M: 0.0, lam3: -1.0, s: -1 / (18 * np.sqrt(2))}
# App. A: ghost free needs k > 2A; Eq. C.8 then needs k > 2 Lambda / (9 H_c^2) ~ 2.2e9
LIN_PARAMS = {Hc: HC, Mpl: 1e2, M: 1.0, k: 3e9}


reaches_hc = reaches(HC)


def test_de_sitter_is_exact():
    """Fig. 1: from H_i = H_c the expansion stays at H_c and phidot grows as exp(3 H_c t), Eq. 5.8."""
    sol = run_background(SEC5, PARAMS, 1.0, HC, 3e-5 * HC, (0, 10 / HC))
    assert np.allclose(sol.y[1], HC, rtol=1e-9)
    assert np.allclose(sol.y[3], 3e-5 * HC * np.exp(3 * HC * sol.t), rtol=1e-9)


def test_matter_era_then_de_sitter():
    """Fig. 3: dust era with H = 2/(3t), loitering, then H -> H_c near H_c t ~ 1.2e3."""
    t_i = 5.0
    H_i = 2 / (3 * t_i)
    sol = run_background(SEC5, PARAMS, 1.0, H_i, 3e-5 * HC, (t_i, 2e3 / HC), rho_m_i=3e4 * H_i**2, events=reaches_hc)
    early = sol.t < 4 * t_i
    assert np.allclose(sol.y[1][early] * sol.t[early], 2 / 3, rtol=1e-3)
    assert sol.status == 1 and 1e3 < HC * sol.t[-1] < 1.5e3
    assert np.abs(sol.friedmann).max() < 1e-8


def test_radiation_era():
    """GR limit, not in the paper: radiation domination gives H = 1/(2t)."""
    t_i = 5.0
    H_i = 1 / (2 * t_i)
    sol = run_background(SEC5, PARAMS, 1.0, H_i, 3e-5 * HC, (t_i, 4 * t_i), rho_r_i=3e4 * H_i**2)
    assert np.allclose(sol.y[1] * sol.t, 1 / 2, rtol=1e-3)


def test_de_sitter_attracts():
    """Fig. 2: 30 random H_c < H_i < 100 H_c, phidot_i = 3 c_i H_c with 1e-6 < c_i < 1e-2, all reach H_c."""
    rng = np.random.default_rng(0)
    assert attracts(SEC5, PARAMS, 1.0, zip(HC * rng.uniform(1, 100, 30), 3 * HC * 10 ** rng.uniform(-6, -2, 30)), 1e4 / HC)


def test_matter_era_check():
    """Sec. 5 keeps H t = 2/3 to 1% over a factor 10 in t; the Eq. 3.8 model drifts to 0.51 (PROGRESS.md, 2026-11-28)."""
    assert matter_era(SEC5, PARAMS, 3e-5 * HC)
    assert not matter_era(LIN, LIN_PARAMS, 1e2, phi_guess=1e6)


@pytest.mark.parametrize("model, shift, constants", [
    (SEC5, -Lam / lam3, {Mpl: sp.sqrt(Mpl**2 - M * Lam / lam3)}),
    (LIN, Lam / (6 * Hc**2 * M), {Mpl: sp.sqrt(Mpl**2 + Lam / (6 * Hc**2)), k: k - Lam / (3 * Hc**2)}),
], ids=["Sec. 5", "Eq. 3.8"])
def test_lambda_only_shifts_constants(model, shift, constants):
    """phi -> phi + shift turns the equations with Lambda into those at Lambda = 0 with shifted constants."""
    shifted = [e.subs(phi, phi + shift) for e in field_equations(model)]
    renormalized = [e.subs({Lam: 0, **constants}, simultaneous=True) for e in field_equations(model)]
    assert all(sp.simplify(a - b) == 0 for a, b in zip(shifted, renormalized))


def test_lambda_scan():
    """With M = 0, H_c is reached at the same time for Lambda/H_c^2 = 1e8 to 1e22. With M = 1 the shifted Planck mass
    slows the approach once M Lambda/|lambda3| >~ M_pl^2."""
    start = [(10 * HC, 3e-3 * HC)]
    assert all(attracts(SEC5, {**PARAMS, M: 0.0}, lam, start, 10 / HC) for lam in 10.0 ** np.arange(-2, 13))
    assert attracts(SEC5, PARAMS, 1e4, start, 10 / HC) and not attracts(SEC5, PARAMS, 1e6, start, 10 / HC)


def test_linear_g4_k_on_shell():
    """App. C: 3 H_c sqrt(k - 2A) relaxes to |c| as exp(-3 H_c t) (Eq. C.7), c^2 from Eq. C.8,
    so M_pl^2 + A -> 2 M_pl^2/3 + Lambda/(9 H_c^2) (Eq. C.9)."""
    sol = run_background(LIN, LIN_PARAMS, 1.0, HC, 1e4, (0, 4 / HC), phi_guess=1e9)
    w, c = 3 * HC * np.sqrt(3e9 - 2 * sol.y[2]), np.sqrt(3 * HC**2 * (2e4 + 9e9) - 2)
    assert np.allclose(w, c + (w[0] - c) * np.exp(-3 * HC * sol.t), rtol=1e-9)
    assert np.isclose(1e4 + sol.y[2][-1], 2e4 / 3 + 1 / (9 * HC**2), rtol=1e-5)


def test_lambda_step_reproduces_1805_fig4():
    """arXiv:1805.00470 Fig. 4: Lambda 1e6 -> 1e4 at tau = 4 kicks h - kappa to about -0.8e-5, then h returns."""
    sol = run_background(SEC5, PARAMS_1805, lambda_step(1e6, 1e4, 4.0, 0.2), 1.0, 1.0, (0, 10.0))
    Lambda = 1e6 - (1e6 - 1e4) / 2 * (1 + np.tanh((sol.t - 4) / 0.2))
    dip = np.argmin(sol.y[1])
    assert -1e-5 < sol.y[1][dip] - 1 < -0.6e-5 and 3 < sol.t[dip] < 4.5
    assert abs(sol.y[1][-1] - 1) < 1e-9
    assert np.all(np.abs(sol.friedmann) < 1e-8 * np.maximum(np.abs(sol.y[2]), Lambda))


def test_survives_lambda_step():
    assert survives_lambda_step(SEC5, PARAMS_1805, 1.0, 1e6, 1e4)
    assert survives_lambda_step(SEC5, PARAMS, 3e-10, 1.0, 1e-2)
    # controls, not from the papers: flipping s strands H 18% below H_c; flipping both makes the 2x2 system singular
    assert not survives_lambda_step(SEC5, {**PARAMS_1805, s: -PARAMS_1805[s]}, 1.0, 1e6, 1e4)
    assert not survives_lambda_step(SEC5, {**PARAMS_1805, s: -PARAMS_1805[s], lam3: 1.0}, 1.0, 1e6, 1e4)
