#!/usr/bin/env python3
"""Banc d'essai des outils libres, lot 2, partie FEniCSx et ngspice (2026-12-07).

A executer dans un environnement conda-forge : fenics-dolfinx, mpich, gmsh, python-gmsh, ngspice.
Ecrit une ligne PASS ou FAIL par cas ; code retour 0 si tout passe.
"""
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

RES = []


def check(case, tool, val, ref, tol, note=""):
    err = abs(val - ref) / abs(ref)
    RES.append((case, tool, val, ref, err, tol, err <= tol, note))


def point_eval(u, x):
    from dolfinx import geometry
    msh = u.function_space.mesh
    tree = geometry.bb_tree(msh, msh.topology.dim)
    p = np.array([[x[0], x[1], 0.0]])
    cand = geometry.compute_collisions_points(tree, p)
    cells = geometry.compute_colliding_cells(msh, cand, p)
    return u.eval(p, cells.links(0)[:1])


def solve_linear(a, L, bcs, prefix):
    from dolfinx.fem.petsc import LinearProblem
    opts = {"ksp_type": "preonly", "pc_type": "lu"}
    try:
        pb = LinearProblem(a, L, bcs=bcs, petsc_options=opts, petsc_options_prefix=prefix)
    except TypeError:  # versions anterieures a 0.10
        pb = LinearProblem(a, L, bcs=bcs, petsc_options=opts)
    out = pb.solve()
    return out[0] if isinstance(out, tuple) else out


def elasticity_ops(E, nu):
    import ufl
    lam = E * nu / (1 - nu**2)       # contraintes planes
    mu = E / (2 * (1 + nu))
    eps = lambda u: ufl.sym(ufl.grad(u))
    sig = lambda e: 2 * mu * e + lam * ufl.tr(e) * ufl.Identity(2)
    return eps, sig


def case_thermo_bar():
    """A2 bis : barre bridee axialement, chauffee de dT, libre en y (meme cas que le lot 1)."""
    from mpi4py import MPI
    import ufl
    from dolfinx import mesh, fem
    E, nu, alpha, dT, L, h = 200e9, 0.3, 12e-6, 100.0, 1.0, 0.1
    msh = mesh.create_rectangle(MPI.COMM_WORLD, [[0, 0], [L, h]], [20, 4], mesh.CellType.triangle)
    V = fem.functionspace(msh, ("Lagrange", 2, (2,)))
    eps, sig = elasticity_ops(E, nu)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    s_th = E * alpha * dT / (1 - nu)
    a = ufl.inner(sig(eps(u)), eps(v)) * ufl.dx
    Lf = s_th * ufl.div(v) * ufl.dx
    Vx, _ = V.sub(0).collapse()
    Vy, _ = V.sub(1).collapse()
    dx_ends = fem.locate_dofs_geometrical((V.sub(0), Vx), lambda x: np.isclose(x[0], 0) | np.isclose(x[0], L))
    dy_corner = fem.locate_dofs_geometrical((V.sub(1), Vy), lambda x: np.isclose(x[0], 0) & np.isclose(x[1], 0))
    zx, zy = fem.Function(Vx), fem.Function(Vy)
    bcs = [fem.dirichletbc(zx, dx_ends, V.sub(0)), fem.dirichletbc(zy, dy_corner, V.sub(1))]
    uh = solve_linear(a, Lf, bcs, "bar_")
    uy_top = point_eval(uh, (L / 2, h))[1]
    check("F1 barre thermo-elastique, uy au sommet", "FEniCSx", uy_top, (1 + nu) * alpha * dT * h, 1e-6,
          "meme cas que A2 (scikit-fem)")


def case_kirsch():
    """F2 : plaque trouee en traction uniaxiale, facteur de concentration de contrainte.
    Reference : Kirsch (1898), plaque infinie, sigma_xx(0, a) = 3 sigma_inf.
    Quart de plaque 15a x 15a (largeur totale 30a) : l'effet de largeur finie est de l'ordre du pourcent."""
    import gmsh
    from mpi4py import MPI
    import ufl
    from dolfinx import fem, mesh as dmesh
    try:
        from dolfinx.io import gmsh as gio
        to_mesh = gio.model_to_mesh
    except ImportError:
        from dolfinx.io import gmshio as gio
        to_mesh = gio.model_to_mesh
    a_r, W, s_inf, E, nu = 1.0, 15.0, 1.0, 1.0, 0.3
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("kirsch")
    occ = gmsh.model.occ
    rect = occ.addRectangle(0, 0, 0, W, W)
    disk = occ.addDisk(0, 0, 0, a_r, a_r)
    out, _ = occ.cut([(2, rect)], [(2, disk)])
    occ.synchronize()
    gmsh.model.addPhysicalGroup(2, [s[1] for s in out], 1)
    # raffinement pres du trou
    f = gmsh.model.mesh.field
    d = f.add("Distance"); f.setNumbers(d, "PointsList", [occ.addPoint(0, 0, 0)])
    occ.synchronize()
    t = f.add("Threshold"); f.setNumber(t, "InField", d)
    f.setNumber(t, "SizeMin", 0.04); f.setNumber(t, "SizeMax", 1.0)
    f.setNumber(t, "DistMin", a_r); f.setNumber(t, "DistMax", 6 * a_r)
    f.setAsBackgroundMesh(t)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.model.mesh.generate(2)
    md = to_mesh(gmsh.model, MPI.COMM_WORLD, 0, gdim=2)
    msh = md.mesh if hasattr(md, "mesh") else md[0]
    gmsh.finalize()

    V = fem.functionspace(msh, ("Lagrange", 2, (2,)))
    eps, sig = elasticity_ops(E, nu)
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    fdim = msh.topology.dim - 1
    right = dmesh.locate_entities_boundary(msh, fdim, lambda x: np.isclose(x[0], W))
    tags = dmesh.meshtags(msh, fdim, right, np.full(len(right), 1, dtype=np.int32))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=tags)
    a = ufl.inner(sig(eps(u)), eps(v)) * ufl.dx
    Lf = ufl.dot(ufl.as_vector((s_inf, 0.0)), v) * ds(1)
    Vx, _ = V.sub(0).collapse(); Vy, _ = V.sub(1).collapse()
    left = fem.locate_dofs_geometrical((V.sub(0), Vx), lambda x: np.isclose(x[0], 0))
    bottom = fem.locate_dofs_geometrical((V.sub(1), Vy), lambda x: np.isclose(x[1], 0))
    bcs = [fem.dirichletbc(fem.Function(Vx), left, V.sub(0)), fem.dirichletbc(fem.Function(Vy), bottom, V.sub(1))]
    uh = solve_linear(a, Lf, bcs, "kirsch_")
    S = fem.functionspace(msh, ("DG", 1, (2, 2)))
    sh = fem.Function(S)
    sh.interpolate(fem.Expression(sig(eps(uh)), S.element.interpolation_points))
    sxx = point_eval(sh, (0.0, a_r * (1 + 1e-9)))[0]
    check("F2 plaque trouee de Kirsch, Kt = sxx(0,a)/s_inf", "FEniCSx + Gmsh", sxx / s_inf, 3.0, 0.03,
          "plaque finie 30a : Kt attendu legerement au-dessus de 3")
    return sxx / s_inf


def case_butterworth():
    """S1 : filtre passe-bas de Butterworth d'ordre 3 en echelle LC, doublement termine sur 50 ohms.
    Prototype normalise g = (1, 2, 1). Reference : |H(f)|/|H(0)| = 1/sqrt(1 + (f/fc)^6)."""
    R, fc = 50.0, 1e6
    w = 2 * math.pi * fc
    C1 = C3 = 1.0 / (w * R)
    L2 = 2.0 * R / w
    net = f"""* Butterworth 3
V1 in 0 DC 0 AC 1
Rs in n1 {R}
C1 n1 0 {C1}
L2 n1 n2 {L2}
C3 n2 0 {C3}
Rl n2 0 {R}
.control
ac lin 3 {fc/10} {fc}
wrdata out_a.txt vm(n2)
ac lin 1 {2*fc} {2*fc}
wrdata out_b.txt vm(n2)
quit
.endc
.end
"""
    d = tempfile.mkdtemp()
    cir = os.path.join(d, "bw3.cir")
    open(cir, "w").write(net)
    exe = os.path.join(os.path.dirname(sys.executable), "ngspice")
    subprocess.run([exe, "-b", cir], cwd=d, check=True, capture_output=True, timeout=120)
    fa = np.loadtxt(os.path.join(d, "out_a.txt"))
    fb = np.loadtxt(os.path.join(d, "out_b.txt"), ndmin=2)
    h0 = 0.5  # terminaison double : gain en bande passante = 1/2
    at_fc = 20 * math.log10(fa[-1, 1] / h0)
    at_2fc = 20 * math.log10(fb[-1, 1] / h0)
    check("S1 Butterworth ordre 3, attenuation a fc (dB)", "ngspice", at_fc, -10 * math.log10(2), 1e-3)
    check("S1 Butterworth ordre 3, attenuation a 2 fc (dB)", "ngspice", at_2fc, -10 * math.log10(1 + 2**6), 1e-3)


def main():
    for fn in (case_thermo_bar, case_kirsch, case_butterworth):
        try:
            fn()
        except Exception as exc:
            RES.append((fn.__name__, "?", float("nan"), float("nan"), float("inf"), 0, False, "EXCEPTION %r" % exc))
    ok = 0
    for case, tool, val, ref, err, tol, good, note in RES:
        ok += good
        print("%s | %-46s | %-14s | valeur %.6g | ref %.6g | ecart %.2e | tol %.0e | %s"
              % ("PASS" if good else "FAIL", case, tool, val, ref, err, tol, note))
    print("BILAN : %d/%d PASS" % (ok, len(RES)))
    return 0 if ok == len(RES) else 1


if __name__ == "__main__":
    sys.exit(main())
