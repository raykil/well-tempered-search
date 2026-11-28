"""Stage 3: stability along the stage-2 trajectory (alpha basis; alpha_T = 0 by construction).

Property functions: arXiv:2009.01720 Eqs. A.1-A.4. No ghost: Eq. A.7.
Laplace: Eq. A.10 is Bellini & Sawicki (arXiv:1404.3713) Eq. 3.13 at Hdot = 0 without matter; off de Sitter it gains
-(2 Hdot + (rho + P)/M_*^2)/H^2, which the Hdot field equation turns into scalar terms only.
Condition 4 today: Gdot/G = -alpha_M H0 within lunar laser ranging bounds, assuming local G ~ 1/M_*^2 (screened scalar).
"""
import numpy as np
import sympy as sp

from .models import H, Hdot, X, phi, phidot, phiddot
from .stage1_symbolic import field_equations

GDOT_LLR, H0_PER_YR = (-5.0e-15, 9.6e-15), 0.68 * 1.0227e-10  # arXiv:2012.12032 Table 1; H0 = 68 km/s/Mpc


def alphas(t):
    """(alpha_M, alpha_B, alpha_K), Eqs. A.2-A.4 with M_*^2 = 2 G4."""
    A_phi, g, K_X = sp.diff(2 * t.G4, phi), X * sp.diff(t.G3, X), sp.diff(t.K, X)
    kinetic = (2 * X * (K_X + 2 * X * sp.diff(K_X, X) - 2 * sp.diff(t.G3, phi) - 2 * sp.diff(g, phi))
               + 12 * H * phidot * X * sp.diff(g, X))
    return [(e / (2 * H * t.G4)).subs(X, phidot**2 / 2) for e in (phidot * A_phi, phidot * (2 * g - A_phi), kinetic / H)]


def no_ghost(t):
    _, aB, aK = alphas(t)
    return aK + 3 * aB**2 / 2


def laplace(t):
    """c_s^2 times no_ghost(t); Eq. A.10 plus the off-de-Sitter term."""
    aM, aB, _ = alphas(t)
    HaB_dot = sp.diff(H * aB, phi) * phidot + sp.diff(H * aB, phidot) * phiddot
    off_de_sitter = field_equations(t)[1].subs(Hdot, 0) / (2 * t.G4)
    return (1 - aB / 2) * (aB + 2 * aM) + (HaB_dot + off_de_sitter) / H**2


def stability(theory, params, sol):
    """(no_ghost, laplace) at every point of a stage-2 solution; the stage passes where both are >= 0."""
    checks = sp.lambdify((H, phi, phidot, phiddot), [no_ghost(theory).subs(params), laplace(theory).subs(params)])
    return [np.broadcast_to(c, sol.t.shape) for c in checks(*sol.y[1:], sol.ydot[3])]


def gdot_today_ok(theory, params, sol, n_sigma=2):
    aM = sp.lambdify((H, phi, phidot), alphas(theory)[0].subs(params))(*sol.y[1:, -1])
    return abs(-aM * H0_PER_YR - GDOT_LLR[0]) <= n_sigma * GDOT_LLR[1]
