#!/usr/bin/env python3
"""Banc d'essai des outils libres, lot 2, partie OpenModelica, FMPy, code_aster et MOOSE (2026-12-07).

Prerequis (conda-forge) : un environnement avec openmodelica (omc), un environnement avec code-aster
(run_aster), un environnement avec gmsh et python-gmsh ; et fmpy dans l'interpreteur qui lance ce script.
Les chemins des executables se passent par variables d'environnement :
  OMC=/chemin/vers/omc   RUN_ASTER=/chemin/vers/run_aster   GMSH_PY=/chemin/vers/python_avec_gmsh
  MOOSE_EXE=/chemin/vers/combined-opt (canal conda https://conda.software.inl.gov/public, paquet moose)
Code retour 0 si tous les cas passent.
"""
import math
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
RES = []


def check(case, tool, val, ref, tol, note=""):
    err = abs(val - ref) / abs(ref)
    RES.append((case, tool, val, ref, err, tol, err <= tol, note))


def build_fmu(kind, work):
    mos = os.path.join(work, "build_%s.mos" % kind)
    with open(mos, "w") as f:
        f.write('loadFile("%s"); getErrorString();\n' % os.path.join(HERE, "ThermalRC.mo").replace("\\", "/"))
        f.write('buildModelFMU(ThermalRC, version="2.0", fmuType="%s", platforms={"static"}); getErrorString();\n' % kind)
    sub = os.path.join(work, kind)
    os.makedirs(sub, exist_ok=True)
    subprocess.run([os.environ.get("OMC", "omc"), mos], cwd=sub, check=True, capture_output=True, timeout=600)
    return os.path.join(sub, "ThermalRC.fmu")


def cases_modelica(work):
    """M1 a M3 : masse thermique chauffee, C dT/dt = P - (T - Ta)/R.
    Reference : T(t) = Ta + P R (1 - exp(-t / (R C)))."""
    import fmpy
    C, R, P, Ta = 500.0, 0.2, 50.0, 293.15
    ref = lambda t: Ta + P * R * (1 - math.exp(-t / (R * C)))
    me = build_fmu("me", work)
    cs = build_fmu("cs", work)

    def rel_err(fmu, h, **kw):
        r = fmpy.simulate_fmu(fmu, stop_time=100.0, output_interval=h, output=["T"], **kw)
        return abs(r["T"][-1] - ref(100.0)) / (ref(100.0) - Ta)

    e_me = rel_err(me, 1.0, solver="CVode", relative_tolerance=1e-8)
    RES.append(("M1 FMU Model Exchange + CVODE, T(tau)", "OpenModelica + FMPy", e_me, 0.0, e_me, 1e-5,
                e_me <= 1e-5, "erreur relative sur l'echauffement a t = RC"))
    e1, e2 = rel_err(cs, 0.1), rel_err(cs, 0.05)
    order = math.log2(e1 / e2)
    check("M2 FMU Co-Simulation, ordre de convergence", "OpenModelica + FMPy", order, 1.0, 0.02,
          "ordre 1 : integrateur Euler explicite du FMU CS (erreurs %.2e et %.2e)" % (e1, e2))
    RES.append(("M3 FMU Co-Simulation, pas 0.05 s, T(tau)", "OpenModelica + FMPy", e2, 0.0, e2, 1e-3,
                e2 <= 1e-3, "erreur relative sur l'echauffement a t = RC"))


def mesh_bar(work):
    """Maillage de la barre, groupes physiques a numeros UNIQUES toutes dimensions confondues
    (sinon le lecteur GMSH de code_aster confond les groupes de meme numero)."""
    code = r'''
import gmsh, sys
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("bar")
L, h = 1.0, 0.1; g = gmsh.model.geo
p = [g.addPoint(0, 0, 0), g.addPoint(L, 0, 0), g.addPoint(L, h, 0), g.addPoint(0, h, 0)]
l = [g.addLine(p[0], p[1]), g.addLine(p[1], p[2]), g.addLine(p[2], p[3]), g.addLine(p[3], p[0])]
s = g.addPlaneSurface([g.addCurveLoop(l)])
for c, n in ((l[0], 21), (l[2], 21), (l[1], 5), (l[3], 5)): g.mesh.setTransfiniteCurve(c, n)
g.mesh.setTransfiniteSurface(s); g.synchronize()
for dim, tags, name, tag in ((2, [s], "BAR", 10), (1, [l[3]], "LEFT", 11), (1, [l[1]], "RIGHT", 12),
                             (1, [l[2]], "TOP", 13), (0, [p[0]], "P0", 14)):
    gmsh.model.addPhysicalGroup(dim, tags, tag); gmsh.model.setPhysicalName(dim, tag, name)
gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2)
gmsh.option.setNumber("Mesh.MshFileVersion", 2.2); gmsh.write(sys.argv[1]); gmsh.finalize()
'''
    out = os.path.join(work, "bar.msh")
    subprocess.run([os.environ.get("GMSH_PY", sys.executable), "-c", code, out], check=True, timeout=120)
    return out


def case_code_aster(work):
    """A4 : barre thermo-elastique (meme cas que A2 et F1), code_aster en contraintes planes."""
    msh = mesh_bar(work)
    out = os.path.join(work, "resultat_code_aster.txt")
    export = os.path.join(work, "bar.export")
    with open(export, "w") as f:
        f.write("P time_limit 300\nP memory_limit 2048\nP ncpus 1\nP mpi_nbcpu 1\n")
        f.write("F comm %s D 1\n" % os.path.join(HERE, "code_aster_bar_thermo.py"))
        f.write("F msh %s D 20\n" % msh)
        f.write("F mess %s R 6\n" % os.path.join(work, "message"))
    env = dict(os.environ, BANC_OUT=out)
    subprocess.run([os.environ.get("RUN_ASTER", "run_aster"), export], cwd=work, env=env,
                   capture_output=True, timeout=600)
    vals = {}
    for line in open(out):
        k, v, *rest = line.split()
        vals[k] = float(v)
        if rest and rest[0] == "ref":
            vals[k + "_ref"] = float(rest[1])
        elif rest:
            vals[rest[0]] = float(rest[1])
    check("A4 barre thermo-elastique, uy au sommet", "code_aster", vals["uy_top_mean"], vals["uy_top_mean_ref"],
          1e-6, "uniformite : min %.6e, max %.6e" % (vals["uy_top_min"], vals["uy_top_max"]))
    check("A4 barre thermo-elastique, sigma_xx moyen", "code_aster", vals["sxx_mean"], vals["sxx_mean_ref"], 1e-6)


def case_moose(work):
    """A5 : meme barre, MOOSE (module SolidMechanics), deformations planes.
    Reference : uy(h) = (1 + nu)/(1 - nu) alpha dT h ; sigma_xx = -E alpha dT / (1 - nu)."""
    import csv
    E, nu, alpha, dT, h = 200e9, 0.3, 12e-6, 100.0, 0.1
    subprocess.run([os.environ.get("MOOSE_EXE", "combined-opt"), "-i", os.path.join(HERE, "moose_bar_thermo.i"),
                    "Outputs/file_base=" + os.path.join(work, "moose_out")], cwd=work, check=True,
                   capture_output=True, timeout=600)
    row = list(csv.DictReader(open(os.path.join(work, "moose_out.csv"))))[-1]
    check("A5 barre thermo-elastique (def. planes), uy au sommet", "MOOSE", float(row["uy_top"]),
          (1 + nu) / (1 - nu) * alpha * dT * h, 1e-6)
    check("A5 barre thermo-elastique (def. planes), sigma_xx", "MOOSE", float(row["sxx"]),
          -E * alpha * dT / (1 - nu), 1e-6)


def main():
    work = tempfile.mkdtemp(prefix="banc_lot2_")
    for fn in (cases_modelica, case_code_aster, case_moose):
        try:
            fn(work)
        except Exception as exc:
            RES.append((fn.__name__, "?", float("nan"), float("nan"), float("inf"), 0, False, "EXCEPTION %r" % exc))
    ok = 0
    for case, tool, val, ref, err, tol, good, note in RES:
        ok += good
        print("%s | %-46s | %-20s | valeur %.6g | ref %.6g | ecart %.2e | tol %.0e | %s"
              % ("PASS" if good else "FAIL", case, tool, val, ref, err, tol, note))
    print("BILAN : %d/%d PASS" % (ok, len(RES)))
    return 0 if ok == len(RES) else 1


if __name__ == "__main__":
    sys.exit(main())
