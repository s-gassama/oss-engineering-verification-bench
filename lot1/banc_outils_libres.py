#!/usr/bin/env python3
"""Banc d'essai des outils libres, v01 (2026-12-07).

Chaque cas confronte un outil libre a une solution de reference analytique
ou tabulee et rend PASS ou FAIL avec l'ecart mesure. Code retour 0 si tous
les cas passent. Usage : python3 banc_outils_libres.py
"""
import math
import sys

RESULTS = []


def check(case, tool, value, reference, tol_rel, note=""):
    err = abs(value - reference) / abs(reference)
    ok = err <= tol_rel
    RESULTS.append((case, tool, value, reference, err, tol_rel, ok, note))


# ---------------------------------------------------------------- CAE (scikit-fem)
def cae_cases():
    import numpy as np
    from skfem import (MeshTri, Basis, FacetBasis, ElementTriP2, ElementVector,
                       BilinearForm, LinearForm, asm, condense, solve)
    from skfem.helpers import dot, grad, sym_grad, ddot, trace, eye, div

    # A1. Conduction stationnaire 1D dans un domaine 2D : -k lap T = q, T=0 en x=0 et x=1.
    # Reference : T(x) = q x (1 - x) / (2 k), maximum q / (8 k) en x = 0.5.
    k, q = 2.0, 10.0
    m = MeshTri.init_tensor(np.linspace(0, 1, 21), np.linspace(0, 0.2, 5))
    b = Basis(m, ElementTriP2())

    @BilinearForm
    def a(u, v, w):
        return k * dot(grad(u), grad(v))

    @LinearForm
    def l(v, w):
        return q * v

    A, F = asm(a, b), asm(l, b)
    D = b.get_dofs(lambda x: np.isclose(x[0], 0) | np.isclose(x[0], 1))
    T = solve(*condense(A, F, D=D))
    check("A1 conduction, T max", "scikit-fem", T.max(), q / (8 * k), 1e-6,
          "P2 exacte pour une solution parabolique")

    # Elasticite plane (contraintes planes), epaisseur unite.
    E, nu = 200e9, 0.3
    lam_s = E * nu / (1 - nu**2)          # lambda en contraintes planes
    mu = E / (2 * (1 + nu))

    def C(eps):
        return 2 * mu * eps + lam_s * eye(trace(eps), 2)

    # A2. Barre thermo-elastique bridee axialement, chauffee de dT, libre en y.
    # Reference : sigma_xx = -E alpha dT, uy(y=h) = (1 + nu) alpha dT h.
    L, h, alpha, dT = 1.0, 0.1, 12e-6, 100.0
    m2 = MeshTri.init_tensor(np.linspace(0, L, 21), np.linspace(0, h, 5))
    e2 = ElementVector(ElementTriP2())
    b2 = Basis(m2, e2)

    @BilinearForm
    def kel(u, v, w):
        return ddot(C(sym_grad(u)), sym_grad(v))

    s_th = E * alpha * dT / (1 - nu)      # C : (alpha dT I) en contraintes planes

    @LinearForm
    def fth(v, w):
        return s_th * div(v)

    K2, F2 = asm(kel, b2), asm(fth, b2)
    # .all(["u^1"]) prend aussi les ddl de milieu d'arete de l'element P2
    dx_ends = b2.get_dofs(lambda x: np.isclose(x[0], 0) | np.isclose(x[0], L)).all(["u^1"])
    # get_dofs(fonction) choisit des facettes par leur milieu : aucun milieu n'est au coin,
    # d'ou un blocage vide. On prend donc le ddl uy du sommet (0, 0) directement.
    i0 = np.where(np.isclose(m2.p[0], 0) & np.isclose(m2.p[1], 0))[0]
    corner = b2.nodal_dofs[1, i0]
    D2 = np.concatenate([dx_ends, corner])
    u2 = solve(*condense(K2, F2, D=D2))
    uy = u2[b2.nodal_dofs[1]]
    ytop = np.isclose(m2.p[1], h)
    check("A2 thermo-elastique, uy au sommet", "scikit-fem", uy[ytop].mean(),
          (1 + nu) * alpha * dT * h, 1e-6, "champ lineaire, exact")
    # contrainte axiale tiree du champ calcule, aux points de quadrature
    gu = b2.interpolate(u2).grad            # forme (2, 2, nelem, nqp)
    exx, eyy = gu[0, 0], gu[1, 1]
    sxx = E / (1 - nu**2) * ((exx - alpha * dT) + nu * (eyy - alpha * dT))
    check("A2 thermo-elastique, sigma_xx moyen", "scikit-fem", sxx.mean(),
          -E * alpha * dT, 1e-6, "dispersion relative %.1e" % (sxx.std() / abs(sxx.mean())))

    # A3. Poutre console, effort tranchant P reparti sur l'extremite.
    # Reference : Timoshenko, delta = P L^3 / (3 E I) + P L / (kappa G A).
    L3, h3, P = 10.0, 1.0, 1e3
    m3 = MeshTri.init_tensor(np.linspace(0, L3, 81), np.linspace(0, h3, 9))
    b3 = Basis(m3, e2)
    K3 = asm(kel, b3)
    fb = FacetBasis(m3, e2, facets=m3.facets_satisfying(lambda x: np.isclose(x[0], L3)))

    @LinearForm
    def traction(v, w):
        return -P / h3 * v[1]

    F3 = asm(traction, fb)
    D3 = b3.get_dofs(lambda x: np.isclose(x[0], 0)).all()
    u3 = solve(*condense(K3, F3, D=D3))
    tip = np.isclose(m3.p[0], L3)
    delta_fe = -u3[b3.nodal_dofs[1]][tip].mean()
    I = h3**3 / 12
    delta_ref = P * L3**3 / (3 * E * I) + P * L3 / (5 / 6 * mu * h3)
    check("A3 console, fleche en bout", "scikit-fem", delta_fe, delta_ref, 0.02,
          "encastrement complet : ecart attendu de l'ordre du pourcent")


# ---------------------------------------------------------------- Electronique (scikit-rf)
def rf_case():
    import numpy as np
    import skrf as rf
    R, Cap, Z0 = 50.0, 1e-9, 50.0
    freq = rf.Frequency(1, 1000, 201, unit="MHz")
    media = rf.media.DefinedGammaZ0(frequency=freq, z0=Z0)
    ntw = media.resistor(R) ** media.shunt_capacitor(Cap)
    w = 2 * np.pi * freq.f
    Y = 1j * w * Cap
    A, B, Cc, D = 1 + R * Y, R, Y, 1.0
    s21_ref = 2 / (A + B / Z0 + Cc * Z0 + D)
    err = np.max(np.abs(ntw.s[:, 1, 0] - s21_ref))
    RESULTS.append(("B1 filtre RC, S21 sur 1 MHz a 1 GHz", "scikit-rf", err, 0.0, err, 1e-12,
                    err <= 1e-12, "ecart absolu max sur 201 points (reference : matrice ABCD)"))


# ---------------------------------------------------------------- Methodes formelles (Z3)
def fsm_case():
    from z3 import Int, Bool, Bools, Ints, Solver, And, Or, Not, Implies, If, unsat, sat

    DISARMED, PREFLIGHT, ARMED = 0, 1, 2

    def init(s, c):
        return And(s == DISARMED, Not(c))

    def inv(s, c):
        # invariant renforce : l'invariant de surete seul (ARMED => c) n'est pas inductif,
        # car PREFLIGHT sans controle reussi y serait permis puis menerait a ARMED.
        return And(s >= DISARMED, s <= ARMED, Implies(Or(s == PREFLIGHT, s == ARMED), c))

    def trans(s, c, s2, c2, buggy):
        steps = [
            And(s == DISARMED, s2 == PREFLIGHT, c2),          # controle preflight reussi
            And(s == PREFLIGHT, s2 == ARMED, c2 == c),        # armement
            And(s2 == DISARMED, Not(c2)),                     # desarmement depuis tout etat
            And(s == ARMED, s2 == ARMED, c2 == c),            # maintien
        ]
        if buggy:
            steps.append(And(s == DISARMED, s2 == ARMED, c2 == c))  # raccourci fautif
        return Or(*steps)

    s, s2 = Ints("s s2")
    c, c2 = Bools("c c2")
    for buggy, label in ((False, "C1 automate d'armement, surete prouvee"),
                         (True, "C2 temoin negatif : raccourci fautif detecte")):
        base = Solver(); base.add(init(s, c), Not(inv(s, c)))
        step = Solver(); step.add(inv(s, c), trans(s, c, s2, c2, buggy), Not(inv(s2, c2)))
        proved = base.check() == unsat and step.check() == unsat
        expected = not buggy
        RESULTS.append((label, "Z3", float(proved), float(expected), 0.0 if proved == expected else 1.0,
                        0.0, proved == expected, "induction : base et pas inductif"))


# ---------------------------------------------------------------- Automatique (python-control)
def control_case():
    import control
    zeta, wn = 0.3, 2.0
    sys2 = control.tf([wn**2], [1, 2 * zeta * wn, wn**2])
    info = control.step_info(sys2)
    ref = 100 * math.exp(-zeta * math.pi / math.sqrt(1 - zeta**2))
    check("D1 second ordre, depassement (%)", "python-control", info["Overshoot"], ref, 0.005,
          "reference : formule du second ordre sous-amorti")


# ---------------------------------------------------------------- Thermophysique (CoolProp)
def coolprop_case():
    from CoolProp.CoolProp import PropsSI
    Tsat = PropsSI("T", "P", 101325.0, "Q", 0, "Water")
    check("E1 eau, temperature de saturation a 1 atm (K)", "CoolProp", Tsat, 373.124, 3e-5,
          "reference IAPWS-95 : 373.124 K")


def main():
    for fn in (cae_cases, rf_case, fsm_case, control_case, coolprop_case):
        try:
            fn()
        except Exception as exc:  # un cas casse ne masque pas les autres
            RESULTS.append((fn.__name__, "?", float("nan"), float("nan"), float("inf"), 0, False,
                            "EXCEPTION : %r" % exc))
    n_ok = 0
    for case, tool, val, ref, err, tol, ok, note in RESULTS:
        n_ok += ok
        print("%s | %-42s | %-28s | valeur %.6g | ref %.6g | ecart %.2e | tol %.0e | %s"
              % ("PASS" if ok else "FAIL", case, tool, val, ref, err, tol, note))
    print("BILAN : %d/%d PASS" % (n_ok, len(RESULTS)))
    return 0 if n_ok == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
