"""Stage 1: symbolic self-tuning checks on de Sitter, H = H_c.

1a lambda_cancels   - Friedmann constraint F(phi, phidot) depends explicitly on phi or phidot
1b degeneracy       - phi'' from the Hdot equation equals phi'' from the scalar equation (Z/Y = D/C)
1c nondegenerate    - both phi'' coefficients non-zero (incl. G4_phi - X G3_X != 0)
1d canonicalize     - strip total derivatives / field redefinitions, hash for novelty

Field equations: arXiv:2009.01720 Eqs. 2.3-2.4; conditions: Eqs. 2.11-2.14.
"""
import sympy as sp

from .models import Hc, Mpl, Theory, X, phi, phidot


def _on_flrw(expr):
    return sp.simplify(expr.subs(X, phidot**2 / 2))


def friedmann_F(t: Theory) -> sp.Expr:
    """F(phi, phidot) of Eq. 2.12, with A = 2 G4 - M_pl^2."""
    A = 2 * t.G4 - Mpl**2
    F = (
        2 * X * sp.diff(t.K, X)
        - t.K
        + 6 * Hc * phidot * X * sp.diff(t.G3, X)
        - 2 * X * sp.diff(t.G3, phi)
        - 3 * Hc * phidot * sp.diff(A, phi)
        - 3 * Hc**2 * A
    )
    return _on_flrw(F)


def lambda_cancels(t: Theory) -> bool:
    """1a: F must depend explicitly on phi or phidot."""
    F = friedmann_F(t)
    return F.has(phi) or F.has(phidot)


def _phiddot_terms(t: Theory):
    """(Y, Z, C, D) of Eqs. 2.3-2.4 at H = H_c, Hdot = 0, written as phi'' Y + Z = 0 and phi'' C + D = 0."""
    A_phi, g = 2 * sp.diff(t.G4, phi), X * sp.diff(t.G3, X)
    K_X, G3_phi, g_phi = sp.diff(t.K, X), sp.diff(t.G3, phi), sp.diff(g, phi)
    Y = A_phi - 2 * g
    Z = -Hc * phidot * (A_phi - 6 * g) + 2 * X * (sp.diff(A_phi, phi) - 2 * G3_phi + K_X)
    C = K_X + 2 * X * sp.diff(K_X, X) - 2 * G3_phi - 2 * g_phi + 6 * Hc * phidot * sp.diff(g, X)
    D = (3 * Hc * phidot * (K_X - 2 * G3_phi + 2 * g_phi) - sp.diff(t.K, phi) - 6 * Hc**2 * A_phi
         + 2 * X * (sp.diff(K_X, phi) - sp.diff(G3_phi, phi) + 9 * Hc**2 * sp.diff(t.G3, X)))
    return [_on_flrw(e) for e in (Y, Z, C, D)]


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
