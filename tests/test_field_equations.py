"""field_equations reproduce Eqs. 2.2-2.4 of arXiv:2009.01720 from its action, Eq. 2.1, in minisuperspace."""
import sympy as sp
from sympy.calculus.euler import euler_equations

from wtsearch.models import H, Hdot, Lam, Theory, X, phi, phidot, phiddot
from wtsearch.stage1_symbolic import field_equations

c = sp.symbols("c0:12", real=True)
GENERIC = Theory(
    name="generic K(phi,X), G3(phi,X), G4(phi)",
    K=c[3] * phi * X**2 + c[4] * phi**2 * X + c[5] * sp.sqrt(X) + c[6] * phi**3,
    G3=c[7] * phi * X**2 + c[8] * phi**2 * X + c[9] * sp.log(X) + c[10] * phi**3 + c[11] * sp.exp(phi) * sp.sqrt(X),
    G4=c[0] + c[1] * phi + c[2] * phi**2,
    expect_well_tempered=False,
    source="test only",
)


def test_field_equations_follow_from_action():
    t = sp.Symbol("t")
    N, a, f = (sp.Function(n)(t) for n in "Naf")
    on_metric = lambda F: F.subs({phi: f, X: f.diff(t) ** 2 / (2 * N**2)})  # X = -g^{mu nu} phi_mu phi_nu / 2
    R = 6 * (a.diff(t, 2) / (a * N**2) + (a.diff(t) / (a * N)) ** 2 - a.diff(t) * N.diff(t) / (a * N**3))
    box_phi = -(a**3 * f.diff(t) / N).diff(t) / (N * a**3)
    L = N * a**3 * (on_metric(GENERIC.G4) * R + on_metric(GENERIC.K) - on_metric(GENERIC.G3) * box_phi - Lam)

    flrw = [(f.diff(t, 3), sp.Symbol("phidddot")), (f.diff(t, 2), phiddot), (f.diff(t), phidot), (f, phi),
            (a.diff(t, 2), a * (Hdot + H**2)), (a.diff(t), a * H)]
    E_N, E_a, E_phi = (e.lhs.subs(N, 1).doit().subs(flrw).subs(a, 1) for e in euler_equations(L, [N, a, f], t))
    friedmann, hdot_eq, scalar_eq = field_equations(GENERIC)

    assert sp.simplify(E_N - friedmann) == 0
    assert sp.simplify(E_a - 3 * E_N - 3 * hdot_eq) == 0
    assert sp.simplify(E_phi + scalar_eq) == 0
