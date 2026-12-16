#!/usr/bin/env python3
"""Banc d'essai des outils libres, lot 3 (orientation fusion), 2026-12-16.

Environnement conda-forge : python 3.12, openmc 0.16.0, calculix, plasmapy 2026.2.0, magpylib 6.3.0.
Chaque cas confronte l'outil a une reponse exacte et ecrit PASS ou FAIL ; code retour 0 si tout passe.
Aucun cas ne demande de donnees nucleaires : OpenMC tourne en mode multigroupe sur un milieu infini.
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np

RES = []


def check(case, tool, val, ref, tol, note=""):
    err = abs(val - ref) / abs(ref)
    RES.append((case, tool, val, ref, err, tol, err <= tol, note))


# ------------------------------------------------------------------ OpenMC, multigroupe
def openmc_kinf(groups_edges, xs_def, work, batches=110, inactive=10, particles=20000):
    import openmc
    groups = openmc.mgxs.EnergyGroups(np.array(groups_edges))
    G = len(groups_edges) - 1
    xs = openmc.XSdata("milieu", groups)
    xs.order = 0
    scat = np.array(xs_def["scatter"], dtype=float)           # scat[g_in][g_out]
    absor = np.array(xs_def["absorption"], dtype=float)
    xs.set_total(absor + scat.sum(axis=1))
    xs.set_absorption(absor)
    xs.set_scatter_matrix(scat.reshape(G, G, 1))
    xs.set_fission(np.array(xs_def["fission"], dtype=float))
    xs.set_nu_fission(np.array(xs_def["nu_fission"], dtype=float))
    xs.set_chi(np.array(xs_def["chi"], dtype=float))
    lib = openmc.MGXSLibrary(groups)
    lib.add_xsdata(xs)
    h5 = os.path.join(work, "mgxs.h5")
    lib.export_to_hdf5(h5)

    mat = openmc.Material(name="milieu")
    mat.set_density("macro", 1.0)
    mat.add_macroscopic("milieu")
    mats = openmc.Materials([mat])
    mats.cross_sections = h5
    box = openmc.model.RectangularParallelepiped(-1, 1, -1, 1, -1, 1, boundary_type="reflective")
    geom = openmc.Geometry([openmc.Cell(fill=mat, region=-box)])
    st = openmc.Settings()
    st.energy_mode = "multi-group"
    st.batches, st.inactive, st.particles = batches, inactive, particles
    st.seed = 20261216
    st.source = openmc.IndependentSource(space=openmc.stats.Point(),
                                         energy=openmc.stats.Discrete([groups_edges[-1] * 0.5], [1.0]))
    model = openmc.Model(geometry=geom, materials=mats, settings=st)
    sp_path = model.run(cwd=work, output=False)
    with openmc.StatePoint(sp_path) as sp:
        return sp.keff.nominal_value, sp.keff.std_dev


def cases_openmc():
    """N1 un groupe : k_inf = nu.Sigma_f / Sigma_a.
    N2 deux groupes, fission nee en groupe rapide, pas de remontee :
       k_inf = (nuSf1 + nuSf2 * Ss12 / Sa2) / (Sa1 + Ss12)."""
    work = tempfile.mkdtemp(prefix="lot3_openmc1_")
    one = dict(absorption=[0.4], scatter=[[0.6]], fission=[0.2], nu_fission=[0.5], chi=[1.0])
    k, s = openmc_kinf([0.0, 20.0e6], one, work)
    ref = 0.5 / 0.4
    # A un groupe en milieu infini, chaque histoire rend exactement nu.Sigma_f/Sigma_a : variance nulle,
    # OpenMC rend alors un ecart-type indefini (nan). Le controle devient exact.
    if not (s > 0):
        check("N1 OpenMC MG, milieu infini a 1 groupe, k_inf", "OpenMC 0.16.0", k, ref, 1e-12,
              "variance nulle attendue : ecart-type rendu %s" % s)
    else:
        RES.append(("N1 OpenMC MG, milieu infini a 1 groupe, k_inf", "OpenMC 0.16.0", k, ref, abs(k - ref) / ref,
                    4 * s / ref, abs(k - ref) <= 4 * s, "tolerance 4 ecarts-types (sigma = %.1e)" % s))
    work = tempfile.mkdtemp(prefix="lot3_openmc2_")
    sa1, ss11, ss12, nsf1, sf1 = 0.01, 0.5, 0.02, 0.005, 0.002
    sa2, ss22, nsf2, sf2 = 0.1, 1.2, 0.15, 0.06
    two = dict(absorption=[sa1, sa2], scatter=[[ss11, ss12], [0.0, ss22]], fission=[sf1, sf2],
               nu_fission=[nsf1, nsf2], chi=[1.0, 0.0])
    k, s = openmc_kinf([0.0, 0.625, 20.0e6], two, work)
    ref = (nsf1 + nsf2 * ss12 / sa2) / (sa1 + ss12)
    RES.append(("N2 OpenMC MG, milieu infini a 2 groupes, k_inf", "OpenMC 0.16.0", k, ref, abs(k - ref) / ref,
                4 * s / ref, abs(k - ref) <= 4 * s, "tolerance 4 ecarts-types (sigma = %.1e)" % s))


# ------------------------------------------------------------------ CalculiX
def case_calculix():
    """C1 : barre thermo-elastique bridee axialement, chauffee de 100 K, libre en y, contraintes planes.
    Meme cas que A2 (scikit-fem), F1 (FEniCSx), A4 (code_aster)."""
    E, nu, alpha, T0, T1, L, h, nx, ny = 200e9, 0.3, 12e-6, 20.0, 120.0, 1.0, 0.1, 20, 4
    work = tempfile.mkdtemp(prefix="lot3_ccx_")
    nid = lambda i, j: j * (nx + 1) + i + 1
    lines = ["*NODE"]
    for j in range(ny + 1):
        for i in range(nx + 1):
            lines.append("%d, %.10g, %.10g, 0" % (nid(i, j), L * i / nx, h * j / ny))
    lines.append("*ELEMENT, TYPE=CPS4, ELSET=EALL")
    e = 1
    for j in range(ny):
        for i in range(nx):
            lines.append("%d, %d, %d, %d, %d" % (e, nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)))
            e += 1
    ends = [nid(i, j) for j in range(ny + 1) for i in (0, nx)]
    top = [nid(i, ny) for i in range(nx + 1)]
    lines += ["*NSET, NSET=NALL, GENERATE", "1, %d, 1" % ((nx + 1) * (ny + 1)),
              "*NSET, NSET=ENDS"] + [", ".join(str(n) for n in ends[k:k + 10]) for k in range(0, len(ends), 10)]
    lines += ["*NSET, NSET=TOP"] + [", ".join(str(n) for n in top[k:k + 10]) for k in range(0, len(top), 10)]
    lines += ["*MATERIAL, NAME=STEEL", "*ELASTIC", "%g, %g" % (E, nu), "*EXPANSION, ZERO=%g" % T0, "%g" % alpha,
              "*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL", "1.0",
              "*BOUNDARY", "ENDS, 1, 1, 0.0", "%d, 2, 2, 0.0" % nid(0, 0),
              "*INITIAL CONDITIONS, TYPE=TEMPERATURE", "NALL, %g" % T0,
              "*STEP", "*STATIC", "*TEMPERATURE", "NALL, %g" % T1,
              "*NODE PRINT, NSET=TOP", "U", "*EL PRINT, ELSET=EALL", "S", "*END STEP"]
    open(os.path.join(work, "bar.inp"), "w").write("\n".join(lines) + "\n")
    exe = shutil.which("ccx") or shutil.which("ccx_2.24") or os.path.join(os.path.dirname(sys.executable), "ccx")
    subprocess.run([exe, "bar"], cwd=work, check=True, capture_output=True, timeout=300)
    dat = open(os.path.join(work, "bar.dat")).read()
    disp, stress = dat.split("stresses")[0], dat.split("stresses")[1]
    num = r"[-+]?\d\.\d+E[-+]\d+"
    uy = [float(m.group(2)) for m in re.finditer(r"^\s*\d+\s+(%s)\s+(%s)" % (num, num), disp, re.M)]
    sxx = [float(m.group(1)) for m in re.finditer(r"^\s*\d+\s+\d+\s+(%s)" % num, stress, re.M)]
    check("C1 barre thermo-elastique, uy au sommet", "CalculiX", sum(uy) / len(uy),
          (1 + nu) * alpha * (T1 - T0) * h, 1e-6, "%d noeuds, min %.6e max %.6e" % (len(uy), min(uy), max(uy)))
    check("C1 barre thermo-elastique, sigma_xx moyen", "CalculiX", sum(sxx) / len(sxx), -E * alpha * (T1 - T0), 1e-6,
          "%d points d'integration" % len(sxx))


# ------------------------------------------------------------------ PlasmaPy, plasma froid
def cases_plasmapy():
    """P1 a P4 : plasma froid electrons et deuterons, B = 1 T, n = 1e19 m^-3 (ordres de grandeur d'un tokamak compact).
    Les fonctions de Stix de PlasmaPy doivent s'annuler aux frequences analytiques :
    P(omega_pe) = 0 (coupure du mode O), R(omega_R) = 0 et L(omega_L) = 0 (coupures du mode X),
    S(omega_UH) = 0 (resonance hybride haute ; ions negliges a cette frequence, d'ou une tolerance relative)."""
    import astropy.units as u
    from scipy import constants as c
    from plasmapy.formulary import dielectric
    from plasmapy.particles import Particle
    B, n = 1.0, 1.0e19
    wpe = math.sqrt(n * c.e**2 / (c.epsilon_0 * c.m_e))
    wce = c.e * B / c.m_e
    wR = 0.5 * (wce + math.sqrt(wce**2 + 4 * wpe**2))
    wL = 0.5 * (-wce + math.sqrt(wce**2 + 4 * wpe**2))
    wUH = math.sqrt(wpe**2 + wce**2)
    species = [Particle("e-"), Particle("D+")]
    dens = [n, n] * u.m**-3

    def sdp(w):
        S, D, P = dielectric.cold_plasma_permittivity_SDP(B * u.T, species, dens, w * u.rad / u.s)
        return float(S), float(D), float(P)

    # Coupure exacte du mode O avec les ions : omega^2 = omega_pe^2 + omega_pi^2
    m_d = c.physical_constants["deuteron mass"][0]
    wO = math.sqrt(wpe**2 + n * c.e**2 / (c.epsilon_0 * m_d))
    S, D, P = sdp(wO)
    RES.append(("P1 coupure du mode O : |P(omega_O)|, ions inclus", "PlasmaPy 2026.2.0", abs(P), 0.0, abs(P), 1e-9,
                abs(P) <= 1e-9, "f_O = %.3f GHz ; sans les ions, residu m_e/m_D = %.2e" % (wO / 2 / math.pi / 1e9, c.m_e / m_d)))
    S, D, P = sdp(wR)
    RES.append(("P2 coupure droite du mode X : |R(omega_R)|", "PlasmaPy 2026.2.0", abs(S + D), 0.0, abs(S + D), 1e-3,
                abs(S + D) <= 1e-3, "f_R = %.2f GHz ; ions inclus, d'ou un residu de l'ordre de m_e/m_D" % (wR / 2 / math.pi / 1e9)))
    S, D, P = sdp(wL)
    RES.append(("P3 coupure gauche du mode X : |L(omega_L)|", "PlasmaPy 2026.2.0", abs(S - D), 0.0, abs(S - D), 1e-3,
                abs(S - D) <= 1e-3, "f_L = %.2f GHz" % (wL / 2 / math.pi / 1e9)))
    S, D, P = sdp(wUH)
    RES.append(("P4 resonance hybride haute : |S(omega_UH)|", "PlasmaPy 2026.2.0", abs(S), 0.0, abs(S), 1e-3,
                abs(S) <= 1e-3, "f_UH = %.2f GHz" % (wUH / 2 / math.pi / 1e9)))


# ------------------------------------------------------------------ Magpylib
def case_magpylib():
    """M1 : champ sur l'axe d'un empilement de N spires coaxiales.
    Reference exacte : somme des champs de spire, B_z = mu0 I R^2 / (2 (R^2 + dz^2)^(3/2))."""
    import magpylib as magpy
    from scipy import constants as c
    R, I, N, Lsol = 0.05, 100.0, 50, 0.3
    zs = np.linspace(-Lsol / 2, Lsol / 2, N)
    coll = magpy.Collection([magpy.current.Circle(current=I, diameter=2 * R, position=(0, 0, z)) for z in zs])
    pts = np.array([[0, 0, z] for z in (0.0, 0.1, 0.2, 0.4)])
    Bm = coll.getB(pts)[:, 2]
    Bref = np.array([sum(c.mu_0 * I * R**2 / (2 * (R**2 + (p[2] - z) ** 2) ** 1.5) for z in zs) for p in pts])
    err = float(np.max(np.abs(Bm - Bref) / np.abs(Bref)))
    RES.append(("M1 champ axial de 50 spires, 4 points", "Magpylib 6.3.0", err, 0.0, err, 1e-9, err <= 1e-9,
                "B(0) = %.4f mT" % (Bm[0] * 1e3)))


def main():
    for fn in (cases_openmc, case_calculix, cases_plasmapy, case_magpylib):
        try:
            fn()
        except Exception as exc:
            RES.append((fn.__name__, "?", float("nan"), float("nan"), float("inf"), 0, False, "EXCEPTION %r" % exc))
    ok = 0
    for case, tool, val, ref, err, tol, good, note in RES:
        ok += good
        print("%s | %-48s | %-18s | valeur %.6g | ref %.6g | ecart %.2e | tol %.1e | %s"
              % ("PASS" if good else "FAIL", case, tool, val, ref, err, tol, note))
    print("BILAN : %d/%d PASS" % (ok, len(RES)))
    return 0 if ok == len(RES) else 1


if __name__ == "__main__":
    sys.exit(main())
