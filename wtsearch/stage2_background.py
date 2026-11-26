"""Stage 2: background dynamics with radiation + matter + large Lambda.

run_background reproduces Figs. 1-3 of arXiv:2009.01720 (tests/test_background.py).
TODO pass/fail checks for candidates: matter era H ~ 2/(3t), attractor to H_c, step change in Lambda,
H_c unchanged as Lambda/H_c^2 is scanned over many decades.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import newton

from .models import H, Hdot, Lam, phi, phidot, phiddot
from .stage1_symbolic import field_equations

rho_m, rho_r = sp.symbols("rho_m rho_r", nonnegative=True)


def equations(theory, params):
    """Numeric Friedmann residual and (Hdot, phiddot): Eqs. 2.2-2.4 plus dust and radiation as in Eqs. 5.15-5.16."""
    friedmann, hdot_eq, scalar_eq = (e.subs(params) for e in field_equations(theory))
    system = sp.lambdify(args := (H, phi, phidot, Lam, rho_m, rho_r),
                         sp.linear_eq_to_matrix([hdot_eq + rho_m + 4 * rho_r / 3, scalar_eq], [Hdot, phiddot]))
    accel = lambda *y: np.linalg.solve(*(np.array(m, dtype=float) for m in system(*y))).ravel()
    return sp.lambdify(args, friedmann - rho_m - rho_r), accel


def run_background(theory, params, Lambda, H_i, phidot_i, t_span, rho_m_i=0.0, rho_r_i=0.0, phi_guess=0.0, **kw):
    """Integrate y = (ln a, H, phi, phidot) with phi_i fixed by the Friedmann constraint; sol.friedmann is its residual."""
    friedmann, accel = equations(theory, params)
    rho = lambda lna: (rho_m_i * np.exp(-3 * lna), rho_r_i * np.exp(-4 * lna))
    phi_i = newton(lambda f: friedmann(H_i, f, phidot_i, Lambda, *rho(0.0)), phi_guess)

    def rhs(t, y):
        Hdot_, phiddot_ = accel(*y[1:], Lambda, *rho(y[0]))
        return [y[1], Hdot_, y[3], phiddot_]

    sol = solve_ivp(rhs, t_span, [0.0, H_i, phi_i, phidot_i], **{"method": "Radau", "rtol": 1e-10, "atol": 1e-30, **kw})
    sol.friedmann = friedmann(*sol.y[1:], Lambda, *rho(sol.y[0]))
    return sol
