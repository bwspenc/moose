# Single-element creep test with the placeholder power-law surrogate.
#
# The TorchScript file is the power-law creep model written by make_power_law_surrogate.py.
# A trained model with the same interface can replace it: set model_file in
# power_law_surrogate_model.i. The von Mises stress is prescribed, so the creep rate is
# constant and the strain grows linearly in time. power_law_native.i runs the same problem with
# the built-in NEML2 PerzynaPlasticFlowRate; compare_power_law.py compares the two.
#
# Needs: power_law_creep.pt (written by make_power_law_surrogate.py into the run directory)
# and power_law_surrogate_model.i.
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
    prop_names  = 'T     flux      init_cell_dd init_wall_dd init_ep  applied_vmises'
    prop_values = '${T}  6.2e-07   6.0e12       1.0e13       1e-8     ${STRESS}'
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
  eager = true                            # cpp-eager route for the Python-authored model
  input = 'power_law_surrogate_model.i'    # prescribed-constant-vmJ2 composition
  load = 'neml2/TorchScriptCreepSurrogate.py'     # registers the TorchScriptCreepSurrogate model type
  [all]
    model = 'model'
    device = 'cpu'

    initialize_outputs = 'cell_dd wall_dd eff_inelastic_strain'
    initialize_output_values = 'init_cell_dd init_wall_dd init_ep'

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
  [rhoc]
    type = ElementAverageMaterialProperty
    mat_prop = cell_dd
  []
  [rhow]
    type = ElementAverageMaterialProperty
    mat_prop = wall_dd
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
  file_base = power_law_surrogate_out
[]
