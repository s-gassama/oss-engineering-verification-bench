#!/usr/bin/env python3
"""Banc d'essai, lot 3 : OpenFOAM sur l'ecoulement de Poiseuille plan (2026-12-16).

Canal 2D de hauteur h = 0.1 m et de longueur 2 m, vitesse debitante U = 0.1 m/s, nu = 1e-3 m2/s (Re = 10),
solveur stationnaire simpleFoam en laminaire. Reference etablie :
  u_max / U = 3/2 sur l'axe ; gradient de pression cinematique dp/dx = -12 nu U / h^2.
Usage : FOAM_BASHRC=/chemin/vers/etc/bashrc python3 lot3_openfoam_poiseuille.py
"""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

H, LX, UMEAN, NU, NX, NY = 0.1, 2.0, 0.1, 1e-3, 200, 40

HEADER = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"

FILES = {
    "system/blockMeshDict": HEADER % ("dictionary", "blockMeshDict") + f"""
convertToMeters 1;
vertices ( (0 0 0) ({LX} 0 0) ({LX} {H} 0) (0 {H} 0) (0 0 0.01) ({LX} 0 0.01) ({LX} {H} 0.01) (0 {H} 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) ({NX} {NY} 1) simpleGrading (1 1 1) );
boundary (
  inlet  {{ type patch; faces ((0 4 7 3)); }}
  outlet {{ type patch; faces ((1 2 6 5)); }}
  walls  {{ type wall;  faces ((0 1 5 4) (3 7 6 2)); }}
  frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
""",
    "system/controlDict": HEADER % ("dictionary", "controlDict") + """
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 4000; deltaT 1;
writeControl timeStep; writeInterval 4000; purgeWrite 0; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
""",
    "system/fvSchemes": HEADER % ("dictionary", "fvSchemes") + """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""",
    "system/fvSolution": HEADER % ("dictionary", "fvSolution") + """
solvers {
  p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.05; }
  U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; residualControl { p 1e-8; U 1e-10; } }
relaxationFactors { equations { U 0.9; } }
""",
    "constant/transportProperties": HEADER % ("dictionary", "transportProperties") + f"transportModel Newtonian;\nnu {NU};\n",
    "constant/physicalProperties": HEADER % ("dictionary", "physicalProperties") + f"viscosityModel constant;\nnu {NU};\n",
    "constant/momentumTransport": HEADER % ("dictionary", "momentumTransport") + "simulationType laminar;\n",
    "constant/turbulenceProperties": HEADER % ("dictionary", "turbulenceProperties") + "simulationType laminar;\n",
    "0/U": HEADER % ("volVectorField", "U") + f"""
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField {{
  inlet {{ type fixedValue; value uniform ({UMEAN} 0 0); }}
  outlet {{ type zeroGradient; }}
  walls {{ type noSlip; }}
  frontAndBack {{ type empty; }}
}}
""",
    "0/p": HEADER % ("volScalarField", "p") + """
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField {
  inlet { type zeroGradient; }
  outlet { type fixedValue; value uniform 0; }
  walls { type zeroGradient; }
  frontAndBack { type empty; }
}
""",
}


def read_internal(path, vector):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\n?\(", txt)
    n = int(m.group(1))
    body = txt[m.end():]
    if vector:
        vals = re.findall(r"\(([^()]+)\)", body)[:n]
        return np.array([[float(x) for x in v.split()] for v in vals])
    return np.array([float(x) for x in body.split(")")[0].split()[:n]])


def main():
    bashrc = os.environ["FOAM_BASHRC"]
    case = tempfile.mkdtemp(prefix="lot3_foam_")
    for rel, txt in FILES.items():
        os.makedirs(os.path.join(case, os.path.dirname(rel)), exist_ok=True)
        open(os.path.join(case, rel), "w").write(txt)
    cmd = (f"source {bashrc} >/dev/null 2>&1; cd {case} && blockMesh > log.blockMesh 2>&1 && "
           "simpleFoam > log.simpleFoam 2>&1 && "
           "(postProcess -func writeCellCentres -latestTime > log.cc 2>&1 || "
           " simpleFoam -postProcess -func writeCellCentres -latestTime > log.cc 2>&1)")
    subprocess.run(["bash", "-c", cmd], check=True, timeout=1500)
    last = max((d for d in os.listdir(case) if re.fullmatch(r"\d+(\.\d+)?", d) and d != "0"), key=float)
    U = read_internal(os.path.join(case, last, "U"), True)
    p = read_internal(os.path.join(case, last, "p"), False)
    C = read_internal(os.path.join(case, last, "C"), True) if os.path.exists(os.path.join(case, last, "C")) \
        else read_internal(os.path.join(case, last, "C"), True)
    res = []
    # profil au voisinage de x = 1.5 m (ecoulement etabli), colonne de cellules la plus proche
    xs = np.unique(np.round(C[:, 0], 9))
    xc = xs[np.argmin(abs(xs - 1.5))]
    col = np.isclose(C[:, 0], xc)
    y, u = C[col, 1], U[col, 0]
    uref = 6 * UMEAN * (y / H) * (1 - y / H)
    prof_err = float(np.max(np.abs(u - uref)) / (1.5 * UMEAN))
    umax_ratio = float(u.max() / UMEAN)
    # gradient de pression entre x = 1.0 et x = 1.8, moyenne sur la section
    def pmean(x0):
        xx = xs[np.argmin(abs(xs - x0))]
        return xx, float(p[np.isclose(C[:, 0], xx)].mean())
    (x1, p1), (x2, p2) = pmean(1.0), pmean(1.8)
    dpdx = (p2 - p1) / (x2 - x1)
    dpdx_ref = -12 * NU * UMEAN / H**2
    # cellule la plus proche de l'axe : max discret = valeur exacte au centre de la cellule, d'ou la tolerance
    ymid = y[np.argmin(abs(y - H / 2))]
    res.append(("F1 Poiseuille plan, u_max / U", "OpenFOAM simpleFoam", umax_ratio,
                6 * (ymid / H) * (1 - ymid / H), 2e-3, "cellule centrale y = %.5f m, Re = 10" % ymid))
    res.append(("F2 Poiseuille plan, profil (ecart max / u_max)", "OpenFOAM simpleFoam", prof_err, 0.0, 2e-3,
                "x = %.3f m, %d cellules" % (xc, col.sum())))
    res.append(("F3 Poiseuille plan, gradient de pression", "OpenFOAM simpleFoam", dpdx, dpdx_ref, 5e-3,
                "entre x = %.2f et %.2f m" % (x1, x2)))
    ok = 0
    for case_, tool, val, ref, tol, note in res:
        err = abs(val - ref) / abs(ref) if ref != 0 else abs(val)
        good = err <= tol
        ok += good
        print("%s | %-48s | %-18s | valeur %.6g | ref %.6g | ecart %.2e | tol %.1e | %s"
              % ("PASS" if good else "FAIL", case_, tool, val, ref, err, tol, note))
    print("BILAN : %d/%d PASS" % (ok, len(res)))
    return 0 if ok == len(res) else 1


if __name__ == "__main__":
    sys.exit(main())
