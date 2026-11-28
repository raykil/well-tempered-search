"""Stage 2: background dynamics with radiation + matter + large Lambda.

run_background reproduces Figs. 1-3 of arXiv:2009.01720 (tests/test_background.py).
Pass/fail checks for candidates: matter_era, attracts (scanned over decades of Lambda) and survives_lambda_step.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import newton

from .models import H, Hc, Hdot, Lam, Mpl, phi, phidot, phiddot
from .stage1_symbolic import field_equations

rho_m, rho_r, Lamdot, time = sp.symbols("rho_m rho_r Lambdadot t", real=True)


def lambda_step(Lam_1, Lam_2, t_pt, width):
    """Vacuum-energy phase transition as a smooth tanh step in time, arXiv:1805.00470 Sec. VI B."""
    return Lam_1 - (Lam_1 - Lam_2) / 2 * (1 + sp.tanh((time - t_pt) / width))


def equations(theory, params):
    """Numeric Friedmann residual and (Hdot, phiddot): Eqs. 2.2-2.4 plus dust and radiation (Eqs. 5.15-5.16)
    and a time-dependent vacuum with rho + P = -Lambdadot / (3 H) (arXiv:1805.00470 Eqs. 75-78)."""
    friedmann, hdot_eq, scalar_eq = (e.subs(params) for e in field_equations(theory))
    sources = rho_m + 4 * rho_r / 3 - Lamdot / (3 * H)
    system = sp.lambdify(args := (H, phi, phidot, Lam, Lamdot, rho_m, rho_r),
                         sp.linear_eq_to_matrix([hdot_eq + sources, scalar_eq], [Hdot, phiddot]))
    accel = lambda *y: np.linalg.solve(*(np.array(m, dtype=float) for m in system(*y))).ravel()
    return sp.lambdify(args, friedmann - rho_m - rho_r), accel


def run_background(theory, params, Lambda, H_i, phidot_i, t_span, rho_m_i=0.0, rho_r_i=0.0, phi_guess=0.0, **kw):
    """Integrate y = (ln a, H, phi, phidot) with phi_i fixed by the Friedmann constraint; sol.friedmann is its residual, sol.ydot is dy/dt.

    Lambda is a number or a SymPy expression in `time`, e.g. lambda_step(...)."""
    friedmann, accel = equations(theory, params)
    vacuum = sp.lambdify(time, [Lambda, sp.diff(Lambda, time)])
    rho = lambda lna: (rho_m_i * np.exp(-3 * lna), rho_r_i * np.exp(-4 * lna))
    phi_i = newton(lambda f: friedmann(H_i, f, phidot_i, *vacuum(t_span[0]), *rho(0.0)), phi_guess)

    def rhs(t, y):
        Hdot_, phiddot_ = accel(*y[1:], *vacuum(t), *rho(y[0]))
        return [y[1], Hdot_, y[3], phiddot_]

    sol = solve_ivp(rhs, t_span, [0.0, H_i, phi_i, phidot_i], **{"method": "Radau", "rtol": 1e-8, "atol": 1e-30, **kw})
    sol.friedmann = friedmann(*sol.y[1:], *vacuum(sol.t), *rho(sol.y[0]))
    sol.ydot = np.array([rhs(t, y) for t, y in zip(sol.t, sol.y.T)]).T
    return sol


def reaches(hc):
    event = lambda t, y: y[1] - 1.001 * hc
    event.terminal = True
    return event


def matter_era(theory, params, phidot_i, t_i=5.0, span=10.0, tol=1e-2, **kw):
    """Fig. 3 setup: dust dominated at H_i = 2/(3 t_i); pass if H t stays within tol of 2/3 until span * t_i."""
    H_i = 2 / (3 * t_i)
    sol = run_background(theory, params, 1.0, H_i, phidot_i, (t_i, span * t_i), rho_m_i=3 * params[Mpl]**2 * H_i**2, **kw)
    return sol.success and np.allclose(sol.y[1] * sol.t, 2 / 3, rtol=tol)


def attracts(theory, params, Lambda, starts, t_max, **kw):
    """Pass if every start (H_i, phidot_i) reaches H_c by t_max with the Friedmann constraint held to 1e-8 Lambda."""
    runs = (run_background(theory, params, Lambda, *start, (0, t_max), events=reaches(params[Hc]), **kw) for start in starts)
    return all(sol.status == 1 and np.abs(sol.friedmann).max() < 1e-8 * Lambda for sol in runs)


def survives_lambda_step(theory, params, phidot_i, Lam_1, Lam_2, tol=1e-6):
    """Start on shell at H_c, step Lambda from Lam_1 to Lam_2 at H_c t = 4 (as in arXiv:1805.00470 Fig. 4);
    pass if H is back at H_c by H_c t = 10."""
    hc = params[Hc]
    sol = run_background(theory, params, lambda_step(Lam_1, Lam_2, 4 / hc, 0.2 / hc), hc, phidot_i, (0, 10 / hc))
    return sol.success and abs(sol.y[1][-1] / hc - 1) < tol
