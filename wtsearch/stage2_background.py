"""Stage 2: background dynamics with radiation + matter + large Lambda.

Checks (TODO, M0):
- matter era with H ~ 2/(3t) before approach to H_c
- attractor to H_c from random initial conditions
- survives a step change in Lambda (phase transition)
- H_c unchanged as Lambda/H_c^2 is scanned over many decades
Use a stiff solver (scipy.integrate.solve_ivp, method='Radau' or 'LSODA').
"""


def run_background(theory, Lambda, initial_conditions):
    raise NotImplementedError
