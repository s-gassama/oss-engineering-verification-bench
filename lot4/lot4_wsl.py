#!/usr/bin/env python3
"""Banc d'essai des outils libres, lot 4 (2026-12-17), a lancer dans WSL2 Ubuntu 24.04.

E1  Elmer 9.0 : conduction stationnaire, -k lap T = q, T = 0 en x = 0 et x = 1 (meme cas que A1).
    Reference : T_max = q / (8 k).
O1  OpenMC 0.16.0 + ENDF/B-VIII.0 : sphere nue Godiva, benchmark ICSBEP HEU-MET-FAST-001,
    k_eff de reference 1.0000 +/- 0.0010. Critere d'acceptation : |k - 1| <= 0.005 (500 pcm),
    marge usuelle de validation d'une bibliotheque evaluee sur un benchmark rapide, et prudente parce que
    les incertitudes de HMF-001 sont jugees peut-etre sous-estimees (rapport OSTI 1897676, 2022).
    Donnees d'entree : sphere nue de 8.7404 cm (IRDFF-II, arXiv:1909.03336, section 13) ; densites atomiques
    (atomes/b.cm) U234 4.9184e-4, U235 4.4994e-2, U238 2.4984e-3, coherentes avec le jeu Godiva du LANL
    (TRANSX, test 4 : .000492, .0450, .002498).

Usage, dans Ubuntu :
  conda activate fusion-nuc        # environnement OpenMC de la chaine fusion-CAE
  python3 lot4_wsl.py              # OPENMC_CROSS_SECTIONS doit pointer vers cross_sections.xml
Un cas dont l'outil manque est marque SKIP ; code retour 0 si tout passe, 1 si un cas echoue, 2 si un cas est saute.
Aucune dependance a gmsh : le maillage du cas Elmer est produit par ElmerGrid.
"""
import os
import shutil
import subprocess
import sys
import tempfile

RES = []


def add(case, tool, val, ref, err, tol, status, note=""):
    RES.append((case, tool, val, ref, err, tol, status, note))


def case_elmer():
    if not (shutil.which("ElmerSolver") and shutil.which("ElmerGrid")):
        add("E1 Elmer, conduction, T max", "Elmer", float("nan"), float("nan"), float("nan"), 0, "SKIP",
            "ElmerSolver ou ElmerGrid absent du PATH")
        return
    k, q = 2.0, 10.0
    work = tempfile.mkdtemp(prefix="lot4_elmer_")
    # Maillage par ElmerGrid lui-meme (aucune dependance a gmsh) : rectangle 1 x 0.2, 20 x 4 quadrangles
    # quadratiques. Numerotation des bords verifiee : 1 bas, 2 droite (x = 1), 3 haut, 4 gauche (x = 0).
    grd = """***** ElmerGrid input file for structured grid generation *****
Version = 210903
Coordinate System = Cartesian 2D
Subcell Divisions in 2D = 1 1
Subcell Sizes 1 = 1.0
Subcell Sizes 2 = 0.2
Material Structure in 2D
  1
End
Materials Interval = 1 1
Boundary Definitions
! type     out      int
  1        -1        1        1
  2        -2        1        1
  3        -3        1        1
  4        -4        1        1
End
Numbering = Horizontal
Element Degree = 2
Element Innernodes = False
Triangles = False
Element Divisions 1 = 20
Element Divisions 2 = 4
"""
    open(os.path.join(work, "plaque.grd"), "w").write(grd)
    subprocess.run(["ElmerGrid", "1", "2", "plaque.grd", "-out", "mesh"], cwd=work, check=True,
                   capture_output=True, timeout=120)
    sif = f"""Header
  Mesh DB "." "mesh"
End
Simulation
  Coordinate System = Cartesian 2D
  Simulation Type = Steady state
  Steady State Max Iterations = 1
  Output Intervals = 1
End
Body 1
  Equation = 1
  Material = 1
  Body Force = 1
End
Equation 1
  Active Solvers(1) = 1
End
Solver 1
  Equation = Heat Equation
  Procedure = "HeatSolve" "HeatSolver"
  Variable = Temperature
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Preconditioning = ILU1
  Linear System Max Iterations = 2000
  Linear System Convergence Tolerance = 1.0e-13
  Steady State Convergence Tolerance = 1.0e-10
End
Solver 2
  Exec Solver = After All
  Equation = SaveScalars
  Procedure = "SaveData" "SaveScalars"
  Filename = "scalars.dat"
  Variable 1 = Temperature
  Operator 1 = max
End
Material 1
  Heat Conductivity = {k}
  Density = 1.0
End
Body Force 1
  Heat Source = {q}
End
Boundary Condition 1
  Target Boundaries(2) = 2 4
  Temperature = 0.0
End
"""
    open(os.path.join(work, "case.sif"), "w").write(sif)
    open(os.path.join(work, "ELMERSOLVER_STARTINFO"), "w").write("case.sif\n1\n")
    subprocess.run(["ElmerSolver", "case.sif"], cwd=work, check=True, capture_output=True, timeout=300)
    tmax = float(open(os.path.join(work, "mesh", "scalars.dat") if os.path.exists(os.path.join(work, "mesh", "scalars.dat"))
                      else os.path.join(work, "scalars.dat")).read().split()[0])
    ref = q / (8 * k)
    err = abs(tmax - ref) / ref
    add("E1 Elmer, conduction stationnaire, T max", "Elmer", tmax, ref, err, 1e-6, "PASS" if err <= 1e-6 else "FAIL",
        "elements quadratiques : solution parabolique exacte")


def godiva_model():
    import openmc
    fuel = openmc.Material(name="HEU Godiva")
    fuel.add_nuclide("U234", 4.9184e-4)
    fuel.add_nuclide("U235", 4.4994e-2)
    fuel.add_nuclide("U238", 2.4984e-3)
    fuel.set_density("sum")
    sphere = openmc.Sphere(r=8.7404, boundary_type="vacuum")
    geom = openmc.Geometry([openmc.Cell(fill=fuel, region=-sphere)])
    st = openmc.Settings()
    st.batches, st.inactive, st.particles = 150, 30, 20000
    st.seed = 20261217
    st.source = openmc.IndependentSource(space=openmc.stats.Point())
    return openmc.Model(geometry=geom, materials=openmc.Materials([fuel]), settings=st)


def case_godiva():
    try:
        import openmc
    except ImportError:
        add("O1 Godiva HEU-MET-FAST-001, k_eff", "OpenMC", float("nan"), 1.0, float("nan"), 0.005, "SKIP",
            "module openmc absent : activer l'environnement fusion-nuc")
        return
    xs = os.environ.get("OPENMC_CROSS_SECTIONS", "")
    model = godiva_model()
    work = tempfile.mkdtemp(prefix="lot4_godiva_")
    if not (xs and os.path.exists(xs)):
        model.export_to_model_xml(os.path.join(work, "model.xml"))
        add("O1 Godiva HEU-MET-FAST-001, k_eff", "OpenMC %s" % openmc.__version__, float("nan"), 1.0, float("nan"),
            0.005, "SKIP", "modele construit, donnees nucleaires absentes (OPENMC_CROSS_SECTIONS)")
        return
    sp_path = model.run(cwd=work, output=False)
    with openmc.StatePoint(sp_path) as sp:
        k, s = sp.keff.nominal_value, sp.keff.std_dev
    err = abs(k - 1.0)
    add("O1 Godiva HEU-MET-FAST-001, k_eff", "OpenMC %s, ENDF/B-VIII.0" % openmc.__version__, k, 1.0, err, 0.005,
        "PASS" if err <= 0.005 else "FAIL", "sigma MC = %.0f pcm ; C/E - 1 = %+.0f pcm" % (s * 1e5, (k - 1) * 1e5))


def main():
    for fn in (case_elmer, case_godiva):
        try:
            fn()
        except Exception as exc:
            add(fn.__name__, "?", float("nan"), float("nan"), float("inf"), 0, "FAIL", "EXCEPTION %r" % exc)
    for case, tool, val, ref, err, tol, status, note in RES:
        print("%s | %-42s | %-26s | valeur %.6g | ref %.6g | ecart %.2e | tol %.1e | %s"
              % (status, case, tool, val, ref, err, tol, note))
    n = {s: sum(1 for r in RES if r[6] == s) for s in ("PASS", "FAIL", "SKIP")}
    print("BILAN : %d PASS, %d FAIL, %d SKIP" % (n["PASS"], n["FAIL"], n["SKIP"]))
    return 1 if n["FAIL"] else (2 if n["SKIP"] else 0)


if __name__ == "__main__":
    sys.exit(main())
