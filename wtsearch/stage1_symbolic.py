"""Stage 1: symbolic self-tuning checks on de Sitter, H = H_c.

1a lambda_cancels   - Friedmann constraint F(phi, phidot) depends explicitly on phi or phidot
1b degeneracy       - phi'' from the Hdot equation equals phi'' from the scalar equation (Z/Y = D/C)
1c nondegenerate    - both phi'' coefficients non-zero (incl. G4_phi - X G3_X != 0)
1d canonicalize     - strip total derivatives / field redefinitions, hash for novelty

Field equations: arXiv:2009.01720 Eqs. 2.2-2.4, derived from the action in tests/test_field_equations.py.
Conditions: Eqs. 2.11-2.14.
"""
import sympy as sp

from .models import H, Hc, Hdot, Lam, Mpl, Theory, X, phi, phidot, phiddot


def field_equations(t: Theory) -> list:
    """Eqs. 2.2-2.4 on FLRW as residuals that vanish on solutions: [Friedmann, Hdot equation, scalar equation]."""
    A = 2 * t.G4 - Mpl**2
    A_phi, g = sp.diff(A, phi), X * sp.diff(t.G3, X)
    K_X, G3_phi, g_phi = sp.diff(t.K, X), sp.diff(t.G3, phi), sp.diff(g, phi)
    friedmann = 3 * H**2 * (Mpl**2 + A) - Lam - (
        2 * X * K_X - t.K + 6 * H * phidot * g - 2 * X * G3_phi - 3 * H * phidot * A_phi)
    hdot_eq = (2 * Hdot * (Mpl**2 + A) + phiddot * (A_phi - 2 * g) - H * phidot * (A_phi - 6 * g)
               + 2 * X * (sp.diff(A_phi, phi) - 2 * G3_phi + K_X))
    scalar_eq = (phiddot * (K_X + 2 * X * sp.diff(K_X, X) - 2 * G3_phi - 2 * g_phi + 6 * H * phidot * sp.diff(g, X))
                 + 3 * H * phidot * (K_X - 2 * G3_phi + 2 * g_phi) - sp.diff(t.K, phi)
                 + 2 * X * (sp.diff(K_X, phi) - sp.diff(G3_phi, phi)) + 6 * g * (Hdot + 3 * H**2)
                 - 3 * A_phi * (Hdot + 2 * H**2))
    return [e.subs(X, phidot**2 / 2) for e in (friedmann, hdot_eq, scalar_eq)]


def friedmann_F(t: Theory) -> sp.Expr:
    """F(phi, phidot) of Eq. 2.12, so that on shell Lambda = 3 H_c^2 M_pl^2 - F."""
    return sp.simplify(3 * Hc**2 * Mpl**2 - field_equations(t)[0].subs({H: Hc, Lam: 0}))


def lambda_cancels(t: Theory) -> bool:
    """1a: F must depend explicitly on phi or phidot."""
    F = friedmann_F(t)
    return F.has(phi) or F.has(phidot)


def _phiddot_terms(t: Theory):
    """(Y, Z, C, D) of Eqs. 2.3-2.4 at H = H_c, Hdot = 0, written as phi'' Y + Z = 0 and phi'' C + D = 0."""
    hdot_eq, scalar_eq = (e.subs({H: Hc, Hdot: 0}) for e in field_equations(t)[1:])
    return [sp.simplify(e) for e in (sp.diff(hdot_eq, phiddot), hdot_eq.subs(phiddot, 0),
                                     sp.diff(scalar_eq, phiddot), scalar_eq.subs(phiddot, 0))]


def degeneracy_residual(t: Theory) -> sp.Expr:
    """1b: Eq. 2.11 as Y D - C Z on H = H_c; degenerate iff it vanishes identically."""
    Y, Z, C, D = _phiddot_terms(t)
    return sp.simplify(Y * D - C * Z)


def nondegenerate(t: Theory) -> bool:
    """1c: Eqs. 2.13-2.14, both phi'' coefficients non-zero."""
    Y, _, C, _ = _phiddot_terms(t)
    return Y != 0 and C != 0


def canonicalize(t: Theory) -> str:
    """1d: canonical hash for novelty checks. TODO(M2)."""
    raise NotImplementedError
