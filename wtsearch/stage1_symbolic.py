"""Stage 1: symbolic self-tuning checks on de Sitter, H = H_c.

1a lambda_cancels   - Friedmann constraint F(phi, phidot) depends explicitly on phi or phidot
1b degeneracy       - phi'' from the Hdot equation equals phi'' from the scalar equation (Z/Y = D/C)
1c nondegenerate    - both phi'' coefficients non-zero (incl. G4_phi - X G3_X != 0)
1d canonicalize     - strip total derivatives / field redefinitions, hash for novelty

VERIFY all formulas against arXiv:2009.01720 Eqs. 2.10-2.14.
"""
import sympy as sp

from .models import Hc, Mpl, Theory, X, phi, phidot


def _on_flrw(expr):
    return sp.simplify(expr.subs(X, phidot**2 / 2))


def friedmann_F(t: Theory) -> sp.Expr:
    """F(phi, phidot) of Eq. 2.12 (VERIFY), with A = 2 G4 - M_pl^2."""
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


def degeneracy_residual(t: Theory) -> sp.Expr:
    """1b: return Z/Y - D/C on H = H_c; well tempered iff it vanishes identically on shell.

    TODO(M0): implement Y, Z (Hdot equation) and C, D (scalar equation) from Eqs. 2.10-2.11.
    Fast pre-filter: evaluate at random points with mpmath (50 digits) before simplifying.
    """
    raise NotImplementedError("degeneracy check not implemented yet (milestone M0)")


def nondegenerate(t: Theory) -> bool:
    """1c: both phi'' coefficients non-zero. TODO(M0): add the scalar-equation coefficient."""
    braiding = sp.diff(t.G4, phi) - X * sp.diff(t.G3, X)
    if sp.simplify(braiding) == 0:
        return False
    raise NotImplementedError("scalar-equation phi'' coefficient not implemented yet (M0)")


def canonicalize(t: Theory) -> str:
    """1d: canonical hash for novelty checks. TODO(M2)."""
    raise NotImplementedError
