"""M1 null test: refit 200 DES-Dovekie and 100 Pantheon+ LCDM mocks (plus DESI BAO) with the Sec. 5 model at M = 0 and with
w0wa; prints "sample seed dchi2_wt dchi2_w0wa" per mock. About 10 minutes on 11 cores."""
import warnings
from multiprocessing import Pool
import numpy as np
from wtsearch import stage4_data as s4
from wtsearch.models import SHIFT_SYMMETRIC_G3_G4_K as SEC5, Hc, M, Mpl, lam3, s

HC = 1e-5
PARAMS = {Hc: HC, Mpl: 1e2, M: 0.0, lam3: -1.0}
DATA = {}


def sec5_m0(x):
    return s4.expansion(SEC5, {**PARAMS, s: -10**x[1]}, 0.0, 2 / 15, 10**x[2] * HC, x[0], 1e4 / HC)


def cpl(x):
    return lambda z: np.sqrt(x[0] * (1 + z)**3 + (1 - x[0]) * (1 + z)**(3 * (1 + x[1] + x[2])) * np.exp(-3 * x[2] * z / (1 + z)))


def one(task):
    warnings.filterwarnings("ignore")
    name, seed = task
    if name not in DATA:
        DATA[name] = s4.load_bao(), {"dovekie": s4.load_dovekie, "pantheon": s4.load_pantheonplus}[name]()
    bao, sn = DATA[name]
    return (name, seed, s4.null_delta_chi2(sec5_m0, [0.3, -1.0, -6.0], bao, sn, seed),
            s4.null_delta_chi2(cpl, [0.3, -0.9, -0.3], bao, sn, seed))


if __name__ == "__main__":
    tasks = [("dovekie", i) for i in range(200)] + [("pantheon", i) for i in range(100)]
    with Pool(11) as pool:
        for r in pool.imap_unordered(one, tasks):
            print(*r, flush=True)
