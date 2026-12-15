# Single-element power-law creep with built-in NEML2 models only (no TorchScript file).
#
# This deck is the reference for power_law_surrogate.i. It has the same mesh, loads, time
# stepping and operating point; only the NEML2 model differs (power_law_native_model.i uses
# PerzynaPlasticFlowRate, with no dislocation densities).
#
# Needs: power_law_native_model.i.
# UNITS: MPa (stress), K (temperature), m^-2 (dislocation densities), s (time).

# ---- single source of truth for the operating point ----
# The surrogate control (applied_vmises) and the mechanical Pressure BC are both
# driven from STRESS so they can never drift apart; T feeds the surrogate control.
T = 1000.0       # temperature [K]
STRESS = 250.0   # applied (von Mises == uniaxial) stress [MPa]

[GlobalParams]
  displacements = 'disp_x disp_y disp_z'
[]

[Mesh]
  [cube]
    type = GeneratedMeshGenerator
    dim = 3
    xmin = 0
    xmax = 1
    ymin = 0
    ymax = 1
    zmin = 0
    zmax = 1
    nx = 1
    ny = 1
    nz = 1
    elem_type = HEX8
  []
  [pin]
    type = ExtraNodesetGenerator
    input = cube
    new_boundary = pin
    coord = '0 0 0'
  []
[]

[Physics]
  [SolidMechanics]
    [QuasiStatic]
      [all]
        strain = SMALL             # creep is decoupled from the mechanics here (vmJ2 is
        new_system = true          # prescribed), so kinematics does not affect the creep
        add_variables = true       # outputs; SMALL/TOTAL is chosen for speed and stability
        formulation = TOTAL
        volumetric_locking_correction = true
      []
    []
  []
[]

[Materials]
  [moe_params]
    type = GenericConstantMaterial
    prop_names  = 'T     init_ep  applied_vmises'
    prop_values = '${T}  1e-8     ${STRESS}'
  []
  [convert_strain]
    type = RankTwoTensorToSymmetricRankTwoTensor
    from = 'mechanical_strain'
    to   = 'neml2_strain'
  []
  [stress]
    type = ComputeLagrangianObjectiveCustomSymmetricStress
    custom_small_stress   = 'neml2_stress'
    custom_small_jacobian = 'dneml2_stress/dneml2_strain'
  []
[]

[NEML2]
  eager = true
  input = 'power_law_native_model.i'
  [all]
    model = 'model'
    device = 'cpu'

    initialize_outputs = 'eff_inelastic_strain'
    initialize_output_values = 'init_ep'

    derivatives = 'neml2_stress neml2_strain'
  []
[]

[Postprocessors]
  [time]
    type = TimePostprocessor
    execute_on = 'INITIAL TIMESTEP_BEGIN'
    outputs = 'none'
  []
  [avg_stress]
    type = ElementAverageMaterialProperty
    mat_prop = vonmises_stress
  []
  [plastic_strain]
    type = ElementAverageMaterialProperty
    mat_prop = eff_inelastic_strain
  []
  [plastic_strain_rate]
    type = ElementAverageMaterialProperty
    mat_prop = eff_inelastic_strain_rate
  []
[]

[BCs]
  [fix_x]
    type = DirichletBC
    variable = disp_x
    value = 0
    boundary = 'pin'
  []
  [fix_y]
    type = DirichletBC
    variable = disp_y
    value = 0
    boundary = 'pin'
  []
  [fix_z]
    type = DirichletBC
    variable = disp_z
    value = 0
    boundary = 'back'
  []
  [Pressure]
    [front]
      boundary = 'front'
      factor = -${STRESS}   # uniaxial tension along z -> von Mises == STRESS MPa
    []
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Transient
  solve_type = NEWTON
  petsc_options_iname = '-pc_type -pc_factor_shift_type'
  petsc_options_value = 'lu       nonzero'
  automatic_scaling = true
  end_time = 1   # (s)
  dt = 0.05      # (s) fixed; the rate is constant, so backward Euler is exact
  nl_abs_tol = 5e-9
  nl_rel_tol = 5e-9
  nl_max_its = 40
  residual_and_jacobian_together = true
[]

[Outputs]
  exodus = true
  csv = true
  file_base = power_law_native_out
[]
