"""Theory container and the published models used for the M0 closure test.

VERIFY: every expression below was transcribed from a summary of Appleby & Linder,
arXiv:2009.01720. Check each against the paper (Eqs. 3.8, 3.17, 3.45, Sec. 5) before use.
"""
from dataclasses import dataclass

import sympy as sp

# FLRW background: X = phidot**2 / 2  (VERIFY sign/normalisation convention of X)
phi, phidot = sp.symbols("phi phidot", real=True)
X = sp.Symbol("X", positive=True)
Hc, M, Mpl, lam3, s, k, r, p = sp.symbols("H_c M M_pl lambda3 s k r p", real=True)


@dataclass(frozen=True)
class Theory:
    name: str
    K: sp.Expr   # K(phi, X)
    G3: sp.Expr  # G3(phi, X)
    G4: sp.Expr  # G4(phi) only, so c_T = 1; G5 = 0
    expect_well_tempered: bool
    source: str


def _A(G4):
    return 2 * G4 - Mpl**2


# --- Positive examples (should pass stages 1-3) -------------------------------

_G4_lin = M * phi / 2  # VERIFY: paper's normalisation of the linear coupling
LINEAR_G4_K = Theory(
    name="linear G4 + K (Eq. 3.8)",
    K=(sp.diff(_A(_G4_lin), phi) ** 2 / (k - 2 * _A(_G4_lin))) * X
    + 4 * sp.sqrt(2) * Hc * sp.diff(_A(_G4_lin), phi) * sp.sqrt(X)
    + 6 * Hc**2 * _A(_G4_lin),
    G3=sp.Integer(0),
    G4=_G4_lin,
    expect_well_tempered=True,
    source="arXiv:2009.01720 Eq. 3.8",
)

SHIFT_SYMMETRIC_G3_G4_K = Theory(
    name="shift-symmetric G3(X) + G4 + K (Sec. 5 example)",
    K=-2 * sp.sqrt(2) * Hc * M * sp.sqrt(X) - lam3 * phi,
    G3=-2 * s / sp.sqrt(X) + (sp.Rational(2, 3) * M - lam3 / (18 * Hc**2)) * sp.log(X),
    G4=M * phi / 2,
    expect_well_tempered=True,
    source="arXiv:2009.01720 Sec. 5",
)

G_EQUALS_RM = Theory(
    name="g = rM restricted solution",
    K=p * sp.sqrt(X) + (3 * Hc * M * (1 - 2 * r) / sp.sqrt(2)) * sp.sqrt(X) * sp.log(X)
    - 3 * Hc**2 * M * phi,  # lambda^3 = 3 H_c^2 M
    G3=r * M * sp.log(X),
    G4=M * phi / 2,
    expect_well_tempered=True,
    source="arXiv:2009.01720 Sec. 3 (g = rM)",
)

# --- Negative examples (must fail) -------------------------------------------

G4_ALONE = Theory(
    name="G4(phi) alone",
    K=-lam3 * phi,
    G3=sp.Integer(0),
    G4=M * phi / 2,
    expect_well_tempered=False,
    source="arXiv:2009.01720 Sec. 3.1: G4(phi) alone cannot well temper",
)

NO_G4PHI_NO_G3X = Theory(
    name="no G4(phi) and no G3(X)",
    K=X - lam3 * phi,
    G3=sp.Integer(0),
    G4=Mpl**2 / 2,
    expect_well_tempered=False,
    source="arXiv:2009.01720: braiding requirement G4_phi - X G3_X != 0",
)

KNOWN_MODELS = [LINEAR_G4_K, SHIFT_SYMMETRIC_G3_G4_K, G_EQUALS_RM, G4_ALONE, NO_G4PHI_NO_G3X]
