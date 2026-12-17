# Open-source engineering verification bench

Before an open-source tool goes into an engineering deliverable, it should reproduce a result whose answer is known. This repository holds small, scripted checks of that kind: each case compares a tool's output against an analytical or standardized reference and prints PASS or FAIL with the measured error. Exit code 0 means every case passed.

Status on December 17, 2026: **34/34 PASS** (lot 1: 9/9, lot 2: 11/11, lot 3: 12/12, lot 4: 2/2). Recorded outputs are in `lot*/results_*.txt`. Lots 1 and 3 are re-run by GitHub Actions on every push and every Monday; lot 4 needs evaluated nuclear data and runs on a workstation.

## What is checked

| Case | Tool (version) | Reference | Measured error | Tolerance |
|---|---|---|---|---|
| Steady conduction, peak temperature | scikit-fem 12.0.2 | q/(8k), parabolic profile | 1.7e-14 | 1e-6 |
| Thermo-elastic bar, top displacement and axial stress | scikit-fem 12.0.2 | (1+ν) α ΔT h ; −E α ΔT (plane stress) | 3.3e-13 ; 1.2e-16 | 1e-6 |
| Cantilever tip deflection | scikit-fem 12.0.2 | Timoshenko beam, κ = 5/6 | 1.9e-3 | 2e-2 |
| RC low-pass, S21 from 1 MHz to 1 GHz | scikit-rf 2.3.0 | ABCD matrix, closed form | 3.5e-16 (absolute) | 1e-12 |
| Drone arming state machine, safety invariant | Z3 5.5.0 | proof by induction, plus a faulty variant that must fail | proved / rejected | exact |
| Second-order step response, overshoot | python-control 0.10.2 | exp(−ζπ/√(1−ζ²)) | 6.9e-4 | 5e-3 |
| Water saturation temperature at 1 atm | CoolProp 8.1.0 | IAPWS-95: 373.124 K | 7.9e-7 | 3e-5 |
| Thermo-elastic bar | FEniCSx 0.11.0 | same as above | 1.7e-11 | 1e-6 |
| Plate with a circular hole, stress concentration | FEniCSx 0.11.0 + Gmsh 4.15.2 | Kirsch: Kt = 3 (infinite plate) | Kt = 3.030 | 3e-2 |
| Third-order Butterworth, attenuation at fc and 2fc | ngspice 41 | −3.010 dB ; −18.129 dB | 3.3e-9 ; 4.2e-11 | 1e-3 |
| Heated thermal mass, Model Exchange FMU + CVODE | OpenModelica 1.27.2 + FMPy 0.3.32 | Ta + PR(1 − e^(−t/RC)) | 7.7e-7 | 1e-5 |
| Same model, Co-Simulation FMU: convergence order | OpenModelica 1.27.2 + FMPy 0.3.32 | order 1 expected | 1.0003 | 2e-2 |
| Thermo-elastic bar | code_aster 18.1.17 | same as above | 0 ; 0 | 1e-6 |
| Thermo-elastic bar, plane strain | MOOSE 2026.11.27 | (1+ν)/(1−ν) α ΔT h ; −E α ΔT/(1−ν) | 2.7e-12 ; 8.3e-15 | 1e-6 |
| Infinite medium, 1 group, k∞ | OpenMC 0.16.0 (multigroup) | νΣf/Σa = 1.25 | 3.6e-15 | 1e-12 |
| Infinite medium, 2 groups, k∞ | OpenMC 0.16.0 (multigroup) | (νΣf1 + νΣf2 Σs12/Σa2)/(Σa1 + Σs12) | 1.2e-4 | 4σ = 1.1e-3 |
| Thermo-elastic bar | CalculiX 2.24 | same as above | 0 ; 0 | 1e-6 |
| Cold plasma, O-mode cutoff with ions | PlasmaPy 2026.2.0 | P(ω) = 0 at ω² = ω_pe² + ω_pi² | 4.7e-12 | 1e-9 |
| Cold plasma, X-mode R and L cutoffs, upper hybrid | PlasmaPy 2026.2.0 | electron-only closed forms | ≤ 7.0e-4 | 1e-3 |
| On-axis field of 50 coaxial loops | Magpylib 6.3.0 | exact sum of single-loop fields | 1.8e-16 | 1e-9 |
| Plane Poiseuille flow, Re = 10 | OpenFOAM v2412 (simpleFoam) | u_max/U = 3/2 ; dp/dx = −12νU/h² | 6.2e-4 ; 1.3e-3 | 2e-3 ; 5e-3 |
| Steady conduction, peak temperature | Elmer 9.0 | q/(8k) | 0 | 1e-6 |
| Godiva bare sphere, ICSBEP HEU-MET-FAST-001, k_eff | OpenMC 0.16.0 + ENDF/B-VIII.0 | 1.0000 ± 0.0010 | C/E − 1 = −41 pcm (σ_MC = 41 pcm) | ±500 pcm |

The same thermo-elastic case passes identically in scikit-fem, FEniCSx, code_aster, MOOSE and CalculiX. Godiva's model uses a bare sphere of 8.7404 cm radius (IRDFF-II, section 13) with atom densities U234 4.9184e-4, U235 4.4994e-2, U238 2.4984e-3 /b-cm. Kt = 3.030 is consistent with the finite plate width used (hole diameter over width = 1/15).

## Pitfalls found while building the bench

None of these is a bug in the tools; each one produces a wrong number without an error message.

1. **scikit-fem, quadratic elements.** `get_dofs(...).nodal["u^1"]` returns vertex DOFs only; edge-midpoint DOFs stay free. Use `.all(["u^1"])`.
2. **scikit-fem, point constraints.** `get_dofs(function)` selects facets by their midpoint, so a corner yields an empty set and a rigid-body translation is left unconstrained. The solver still answers. A correct stress with a wrong absolute displacement is the signature.
3. **Inductive proofs (Z3).** The safety property alone ("armed implies preflight passed") is not inductive; it must be strengthened. The faulty variant is kept as a negative witness so that the proof cannot pass vacuously.
4. **Gmsh to code_aster.** Gmsh numbers physical groups per dimension, so a surface, a line and a point can all carry tag 1. code_aster's GMSH reader then merged groups: the top-edge node group contained a bottom-corner node and the mean displacement was off by 9 % while the field itself was right. Give physical groups unique tags across all dimensions.
5. **OpenModelica Co-Simulation FMUs** integrate with explicit Euler at the communication step (measured order 1.000; 0.3 % error at a 1 s step for a 100 s time constant). For published results, prefer a Model Exchange FMU integrated by the importer, or set the solver at export.

6. **OpenMC, zero variance.** In a one-group infinite medium every history returns exactly νΣf/Σa, so the standard deviation of k is undefined (NaN). A test written as "within n sigma" fails on an exact answer; handle that case separately.
7. **Cold plasma, ions and the O-mode cutoff.** With ions in the model the O-mode cutoff sits at √(ω_pe² + ω_pi²), not at ω_pe. The offset is m_e/m_D, 2.7e-4 for deuterium, which makes an electron-only reference look wrong by exactly that amount.

## Running it

Lot 1 (pip only):

    pip install -r lot1/requirements.txt
    python lot1/banc_outils_libres.py

Lot 2 (conda-forge, Linux or WSL2), one environment per tool family, pinned in `lot2/env_*.yml`:

    micromamba create -f lot2/env_fenicsx_ngspice.yml
    micromamba run -n banc-fenicsx python lot2/lot2_fenicsx_ngspice.py
    # then create env_code_aster, env_openmodelica and env_moose, and run
    OMC=... RUN_ASTER=... GMSH_PY=... MOOSE_EXE=... python lot2/lot2_modelica_aster_moose.py   # needs fmpy

Lot 4 (Linux or WSL2, with OpenMC, ENDF/B-VIII.0 data and Elmer installed): `bash lot4/lancer_lot4.sh`, or `python3 lot4/lot4_wsl.py` with `OPENMC_CROSS_SECTIONS` set. The Elmer case builds its own mesh with ElmerGrid.

Lot 3 (conda-forge): `micromamba create -f lot3/env_lot3_fusion.yml`, then `python lot3/lot3_fusion.py`; for OpenFOAM, `FOAM_BASHRC=<env>/etc/bashrc python lot3/lot3_openfoam_poiseuille.py`.

Script comments and printed labels are in French.

## References

1. Gustafsson, T., and McBain, G. D. (2020). scikit-fem: A Python package for finite element assembly. *Journal of Open Source Software*, 5(52), 2369. https://doi.org/10.21105/joss.02369
2. Arsenovic, A. et al. (2022). scikit-rf: An Open Source Python Package for Microwave Network Creation, Analysis, and Calibration. *IEEE Microwave Magazine*, 23(1), 98–105. https://doi.org/10.1109/MMM.2021.3117139
3. de Moura, L., and Bjørner, N. (2008). Z3: An Efficient SMT Solver. TACAS 2008, LNCS 4963, 337–340. https://doi.org/10.1007/978-3-540-78800-3_24
4. Fuller, S. et al. (2021). The Python Control Systems Library (python-control). 60th IEEE CDC, 4875–4881. https://doi.org/10.1109/CDC45484.2021.9683368
5. Bell, I. H., Wronski, J., Quoilin, S., and Lemort, V. (2014). Pure and Pseudo-pure Fluid Thermophysical Property Evaluation and the Open-Source Thermophysical Property Library CoolProp. *Ind. Eng. Chem. Res.*, 53(6), 2498–2508. https://doi.org/10.1021/ie4033999
6. Wagner, W., and Pruß, A. (2002). The IAPWS Formulation 1995 for the Thermodynamic Properties of Ordinary Water Substance. *J. Phys. Chem. Ref. Data*, 31(2), 387–535. https://doi.org/10.1063/1.1461829
7. Baratta, I. A. et al. (2023). DOLFINx: the next generation FEniCS problem solving environment. Zenodo. https://doi.org/10.5281/zenodo.10447666
8. Geuzaine, C., and Remacle, J.-F. (2009). Gmsh: A 3-D finite element mesh generator with built-in pre- and post-processing facilities. *Int. J. Numer. Meth. Eng.*, 79(11), 1309–1331. https://doi.org/10.1002/nme.2579
9. Fritzson, P. et al. (2020). The OpenModelica integrated environment for modeling, simulation, and model-based development. *Modeling, Identification and Control*, 41(4), 241–295. https://doi.org/10.4173/mic.2020.4.1
10. Blochwitz, T. et al. (2011). The Functional Mockup Interface for Tool independent Exchange of Simulation Models. 8th International Modelica Conference, 105–114. https://doi.org/10.3384/ecp11063105
11. Giudicelli, G. et al. (2024). 3.0 - MOOSE: Enabling massively parallel multiphysics simulations. *SoftwareX*, 26, 101690. https://doi.org/10.1016/j.softx.2024.101690
12. Timoshenko, S. P., and Goodier, J. N. (1970). *Theory of Elasticity*, 3rd ed. McGraw-Hill. ISBN 978-0-07-064720-4.
13. Pilkey, W. D., and Pilkey, D. F. (2008). *Peterson's Stress Concentration Factors*, 3rd ed. Wiley. ISBN 978-0-470-04824-5. https://doi.org/10.1002/9780470211106
14. Zverev, A. I. (2005). *Handbook of Filter Synthesis*. Wiley. ISBN 978-0-471-74942-4.
15. Romano, P. K. et al. (2015). OpenMC: A state-of-the-art Monte Carlo code for research and development. *Annals of Nuclear Energy*, 82, 90–97. https://doi.org/10.1016/j.anucene.2014.07.048
16. Stix, T. H. (1992). *Waves in Plasmas*. American Institute of Physics. ISBN 978-0-88318-859-0.
17. Ortner, M., and Coliado Bandeira, L. G. (2020). Magpylib: A free Python package for magnetic field computation. *SoftwareX*, 11, 100466. https://doi.org/10.1016/j.softx.2020.100466
18. Weller, H. G., Tabor, G., Jasak, H., and Fureby, C. (1998). A tensorial approach to computational continuum mechanics using object-oriented techniques. *Computers in Physics*, 12(6), 620–631. https://doi.org/10.1063/1.168744
19. Trkov, A. et al. (2020). IRDFF-II: A New Neutron Metrology Library. *Nuclear Data Sheets*, 163, 1–108. https://doi.org/10.1016/j.nds.2019.12.001
20. OECD/NEA. *International Handbook of Evaluated Criticality Safety Benchmark Experiments*, NEA/NSC/DOC(95)03, evaluation HEU-MET-FAST-001.
