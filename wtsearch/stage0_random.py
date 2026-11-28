"""Stage 0 control: random models from the search grammar, with no well-tempering imposed (random-search control).

Same family as the Sec. 5 model at M = 0: G4 = M_pl^2/2, a tadpole -lam3 phi in K (so Lambda drops out under a shift of
phi) and the fitted term -2 s/sqrt(X) in G3. Random parts: with probability 1/2 one power X^p in K, and one term in G3
(ln X or a power) in place of the well-tempered ln X. Random coefficients are +-10^U(-2, 2) in units set by the Sec. 5
M = 0 best fit, so every term matters at late times; that model is the member with no K power and G3 term ln X.
"""
import numpy as np
import sympy as sp

from .models import Mpl, Theory, X, lam3, phi, s

X_TODAY, RHO_DE, LN_X_COEF = 2e-20, 1.7e-5, 1 / 18e-10  # phidot^2/2, rho_DE and the ln X coefficient at that best fit
K_POWERS = [sp.Rational(n, 2) for n in (1, 2, 3, 4)]
G3_TERMS = [sp.log(X / X_TODAY)] + [(X / X_TODAY)**sp.Rational(n, 2) for n in (1, 2, 3)]


def random_theory(rng):
    coef = lambda: rng.choice([-1, 1]) * 10 ** rng.uniform(-2, 2)
    K = -lam3 * phi + (rng.random() < 0.5) * coef() * RHO_DE * (X / X_TODAY)**K_POWERS[rng.integers(4)]
    G3 = -2 * s / sp.sqrt(X) + coef() * LN_X_COEF * G3_TERMS[rng.integers(4)]
    return Theory("random", K, G3, Mpl**2 / 2, False, "stage 0 random control")
