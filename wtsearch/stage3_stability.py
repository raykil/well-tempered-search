"""Stage 3: stability along the stage-2 trajectory (alpha basis; alpha_T = 0 by construction).

Conditions from arXiv:2009.01720 Appendix A (VERIFY Eqs. A.7, A.10):
  no ghost : alpha_K + 1.5 * alpha_B**2 >= 0
  Laplace  : (1 - alpha_B/2) * (alpha_B + 2*alpha_M) + d(H alpha_B)/dt / H**2 >= 0
TODO(M0): alpha_K, alpha_B, alpha_M from K, G3, G4 along the trajectory; bound on alpha_M today.
"""


def no_ghost(alpha_K, alpha_B):
    return alpha_K + 1.5 * alpha_B**2 >= 0


def laplace_stable(alpha_B, alpha_M, dHalphaB_dt, H):
    return (1 - alpha_B / 2) * (alpha_B + 2 * alpha_M) + dHalphaB_dt / H**2 >= 0
