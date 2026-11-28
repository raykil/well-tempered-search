"""Stage 3 closure: property functions and stability statements of arXiv:2009.01720 Sec. 5.4 and App. A."""
import sympy as sp

from wtsearch.models import (G_EQUALS_RM, LINEAR_G4_K, SHIFT_SYMMETRIC_G3_G4_K as SEC5, H, Hc, M, Mpl, Theory, X, k, lam3,
                             phi, phidot, phiddot, r, s)
from wtsearch.stage2_background import run_background
from wtsearch.stage3_stability import alphas, gdot_today_ok, laplace, no_ghost, stability
from wtsearch.stage4_data import expansion
from test_background import HC, LIN_PARAMS, PARAMS, reaches_hc

M_star2 = Mpl**2 + M * phi


def test_property_functions():
    """Eqs. 5.11, 5.12, 5.14 for the Sec. 5 model and Eq. A.8 for g = rM."""
    aM, aB, aK = alphas(SEC5)
    assert sp.simplify(aM - M * phidot / (H * M_star2)) == 0
    assert sp.simplify(aB - (2 * sp.sqrt(2) * s + M * phidot / 3 * (1 - lam3 / (3 * Hc**2 * M))) / (H * M_star2)) == 0
    assert sp.simplify(aK + 6 * sp.sqrt(2) * s / (H * M_star2)) == 0
    assert sp.simplify(alphas(G_EQUALS_RM)[2] - 3 * Hc * M * phidot * (1 - 2 * r) / (H**2 * M_star2)) == 0


def test_no_ghost_linear_g4_k():
    """Eq. A.9 with r = 0 (no G3) and beta = 0 is the no-ghost expression for the Eq. 3.8 model."""
    eq_A9 = (3 * M**2 / M_star2 + 2 * M**2 / (k - 2 * M * phi)) * phidot**2 / (2 * H**2 * M_star2)
    assert sp.simplify(no_ghost(LINEAR_G4_K) - eq_A9) == 0


def test_late_time_laplace_window():
    """Sec. 5.4: on shell (phiddot = 3 H_c phidot) and phi -> oo, Laplace stability needs -3 <= lambda3/(H_c^2 M) <= 21."""
    late = laplace(SEC5).subs({H: Hc, phiddot: 3 * Hc * phidot}).subs(phidot, 3 * Hc * phi)
    window = sp.solve_univariate_inequality(sp.limit(late, phi, sp.oo).subs({Hc: 1, M: 1}) >= 0, lam3, relational=False)
    assert window == sp.Interval(-3, 21)


def test_k_essence_sound_speed():
    """Control, not in the paper: K = X + c X^2 in GR has c_s^2 = (1 + 2cX)/(1 + 6cX); Eq. A.10 alone gives 0."""
    c = sp.Symbol("c", positive=True)
    kess = Theory("k-essence", X + c * X**2, sp.Integer(0), Mpl**2 / 2, False, "control")
    cs2 = (1 + 2 * c * X) / (1 + 6 * c * X)
    assert sp.simplify(laplace(kess) / no_ghost(kess) - cs2.subs(X, phidot**2 / 2)) == 0


def test_fig1_run_stable_then_unstable():
    """Sec. 5.2: small phidot_i makes the run start Laplace stable; Sec. 5.1: lambda3 >> H_c^2 M ends unstable.
    Sec. 5.4: s < 0 keeps it ghost free."""
    sol = run_background(SEC5, PARAMS, 1.0, HC, 3e-5 * HC, (0, 10 / HC))
    ghost, grad = stability(SEC5, PARAMS, sol)
    assert ghost.min() > 0 and grad[0] > 0 and grad[-1] < 0


def test_linear_g4_k_stable_attractor():
    """App. C: with k > 2A the model reaches H_c from H_i = 3 and 30 H_c, ghost free and Laplace stable throughout."""
    for H_i in (3 * HC, 30 * HC):
        sol = run_background(LINEAR_G4_K, LIN_PARAMS, 1.0, H_i, 1e2, (0, 1e3 / HC), phi_guess=1e6, events=reaches_hc)
        assert sol.status == 1 and min(c.min() for c in stability(LINEAR_G4_K, LIN_PARAMS, sol)) > 0


def test_gdot_today():
    """Condition 4: the Fig. 3 run ends with alpha_M ~ 2e-11, inside the lunar laser ranging bound; the Eq. 3.8 matter run,
    whose Planck mass doubles, ends with alpha_M ~ 1 and fails."""
    fig3 = expansion(SEC5, PARAMS, 1.0, 2 / 15, 3e-5 * HC, 0.3, 2e3 / HC).sol
    lin = run_background(LINEAR_G4_K, LIN_PARAMS, 1.0, 2 / 15, 1e2, (5, 50), rho_m_i=3e4 * (2 / 15)**2, phi_guess=1e6)
    assert gdot_today_ok(SEC5, PARAMS, fig3) and not gdot_today_ok(LINEAR_G4_K, LIN_PARAMS, lin)
