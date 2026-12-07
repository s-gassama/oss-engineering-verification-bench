# MOOSE : barre thermo-elastique bridee axialement, chauffee de 100 K, libre en y, deformations planes.
# Reference : uy(y = h) = (1 + nu)/(1 - nu) alpha dT h ; sigma_xx = -E alpha dT / (1 - nu).
[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 2
    nx = 20
    ny = 4
    xmax = 1
    ymax = 0.1
  []
  [corner]
    type = ExtraNodesetGenerator
    input = gen
    new_boundary = corner
    coord = '0 0 0'
  []
[]
[GlobalParams]
  displacements = 'disp_x disp_y'
[]
[Physics/SolidMechanics/QuasiStatic]
  [all]
    strain = SMALL
    add_variables = true
    eigenstrain_names = thermal
    generate_output = 'stress_xx'
  []
[]
[AuxVariables]
  [T]
    initial_condition = 120
  []
[]
[Materials]
  [elasticity]
    type = ComputeIsotropicElasticityTensor
    youngs_modulus = 200e9
    poissons_ratio = 0.3
  []
  [thermal]
    type = ComputeThermalExpansionEigenstrain
    temperature = T
    stress_free_temperature = 20
    thermal_expansion_coeff = 12e-6
    eigenstrain_name = thermal
  []
  [stress]
    type = ComputeLinearElasticStress
  []
[]
[BCs]
  [clamp_x]
    type = DirichletBC
    variable = disp_x
    boundary = 'left right'
    value = 0
  []
  [fix_y]
    type = DirichletBC
    variable = disp_y
    boundary = corner
    value = 0
  []
[]
[Postprocessors]
  [uy_top]
    type = SideAverageValue
    variable = disp_y
    boundary = top
  []
  [sxx]
    type = ElementAverageValue
    variable = stress_xx
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
[]
[Outputs]
  csv = true
[]
