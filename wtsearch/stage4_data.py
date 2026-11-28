"""Stage 4: background likelihood vs DESI DR2 BAO + supernovae; AIC/BIC against LCDM.

Data from data/fetch.sh. The likelihoods follow Cobaya's bao and sn classes (PantheonPlus, DESDovekie): BAO distances in
units of r_d with h r_d free, and SN magnitudes with the offset (absolute magnitude and H0) projected out of the
inverse covariance. A model enters only through E(z) = H(z)/H0.
TODO(M1): mock LCDM null test, random-search control.
"""
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import minimize

from .models import Mpl, phi
from .stage2_background import run_background

RAW = Path(__file__).parents[1] / "data" / "raw"
C_KMS = 299792.458


def comoving(E, z):
    """D_M H0 / c = int_0^z dz' / E(z')."""
    grid = np.linspace(0, z.max(), 4000)
    return np.interp(z, grid, cumulative_trapezoid(1 / E(grid), grid, initial=0))


def load_bao():
    z, value, kind = np.loadtxt(RAW / "desi_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt", dtype=str, unpack=True)
    return z.astype(float), value.astype(float), kind, np.linalg.inv(np.loadtxt(RAW / "desi_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt"))


def bao_chi2(E, data, hrd=None):
    """chi2 at the given h r_d in Mpc, or minimised over it analytically."""
    z, value, kind, icov = data
    DM, DH = comoving(E, z), 1 / E(z)
    t = np.select([kind == "DM_over_rs", kind == "DH_over_rs"], [DM, DH], np.cbrt(z * DM**2 * DH)) * C_KMS / 100
    r = value - t * (t @ icov @ value / (t @ icov @ t) if hrd is None else 1 / hrd)
    return r @ icov @ r


def _without_offset(icov):
    w = icov.sum(axis=1)
    return icov - np.outer(w, w) / w.sum()


def load_dovekie():
    d = np.genfromtxt(RAW / "des_dovekie/DES-Dovekie_HD.csv", delimiter=",", names=True)
    npz = np.load(RAW / "des_dovekie/covtot_inv_000.npz")
    icov = np.zeros((len(d), len(d)))
    icov[np.triu_indices(len(d))] = npz["cov"]
    return d["zHD"], d["zHEL"], d["MU"], _without_offset(icov + np.triu(icov, 1).T)


def load_pantheonplus():
    d = np.genfromtxt(RAW / "pantheonplus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)
    cov = np.loadtxt(RAW / "pantheonplus/Pantheon+SH0ES_STAT+SYS.cov")[1:].reshape(len(d), len(d))
    keep = d["zHD"] > 0.01
    return d["zHD"][keep], d["zHEL"][keep], d["m_b_corr"][keep], _without_offset(np.linalg.inv(cov[np.ix_(keep, keep)]))


def sn_chi2(E, data):
    z, zhel, mag, icov = data
    r = mag - 5 * np.log10((1 + zhel) * comoving(E, z))
    return r @ icov @ r


def expansion(theory, params, Lambda, H_i, phidot_i, om0, t_max):
    """E(z) of a stage-2 run that starts matter dominated at H_i and stops today, when rho_m / (3 M_*^2 H^2) = om0."""
    Mstar2, rho_m_i = sp.lambdify(phi, 2 * theory.G4.subs(params)), 3 * params[Mpl]**2 * H_i**2
    today = lambda t, y: rho_m_i * np.exp(-3 * y[0]) - 3 * om0 * Mstar2(y[2]) * y[1]**2
    today.terminal = True
    sol = run_background(theory, params, Lambda, H_i, phidot_i, (2 / (3 * H_i), t_max), rho_m_i=rho_m_i, events=today,
                         dense_output=True)
    if sol.status != 1:
        return None
    lna, H = sol.sol(np.geomspace(*sol.t[[0, -1]], 4000))[:2]
    return lambda z: np.interp(z, (np.exp(lna[-1] - lna) - 1)[::-1], H[::-1] / H[-1])


def fit(model_E, x0, sn):
    """Best fit to DESI BAO + one SN sample over x; returns chi2_min, AIC, BIC and x, counting h r_d and the SN offset."""
    bao = load_bao()
    chi2 = lambda x: np.inf if (E := model_E(x)) is None else bao_chi2(E, bao) + sn_chi2(E, sn)
    res = minimize(chi2, x0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-3})
    k, n = len(x0) + 2, len(bao[0]) + len(sn[0])
    return res.fun, res.fun + 2 * k, res.fun + k * np.log(n), res.x
