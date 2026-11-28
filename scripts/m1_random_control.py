"""M1 random-search control: fit random grammar models (wtsearch/stage0_random.py) to DESI BAO + DES-Dovekie exactly as the
Sec. 5 model at M = 0 was fitted; prints "seed | dchi2 | [stable always, stable at z <= 3] | K | G3" per model, with dchi2
relative to LCDM. Usage: python scripts/m1_random_control.py N_MODELS (110 take about 35 minutes on 11 cores)."""
import signal
import sys
import warnings
from multiprocessing import Pool

import numpy as np

from wtsearch import stage4_data as s4
from wtsearch.models import Hc, Mpl, lam3, s
from wtsearch.stage0_random import random_theory
from wtsearch.stage3_stability import stability

HC = 1e-5
PARAMS = {Hc: HC, Mpl: 1e2, lam3: -1.0}


def expansion(theory, x):
    try:
        return s4.expansion(theory, {**PARAMS, s: -10**x[1]}, 0.0, 2 / 15, 10**x[2] * HC, x[0], 1e4 / HC)
    except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError):
        return None


def one(seed):
    warnings.filterwarnings("ignore")
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError))
    signal.alarm(600)
    theory = random_theory(np.random.default_rng(seed))
    bao, sn = s4.load_bao(), s4.load_dovekie()
    try:
        chi2, _, _, x = s4.fit(lambda x: expansion(theory, x), [0.3, -1.0, -6.0], sn, bao)
        E = expansion(theory, x)
        z = np.exp(E.sol.y[0][-1] - E.sol.y[0]) - 1
        checks = stability(theory, {**PARAMS, s: -10**x[1]}, E.sol)
        stable = [min(c[mask].min() for c in checks) >= 0 for mask in (z >= 0, z <= 3)]
    except (TimeoutError, AttributeError):
        chi2, stable = np.inf, [False, False]
    signal.alarm(0)
    lcdm = s4.fit(lambda x: s4.lcdm(x[0]), [0.3], sn, bao)[0]
    return seed, chi2 - lcdm, stable, theory.K, theory.G3


if __name__ == "__main__":
    with Pool(11) as pool:
        for r in pool.imap_unordered(one, range(int(sys.argv[1]))):
            print(*r, sep=" | ", flush=True)
