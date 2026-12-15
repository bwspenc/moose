# NEML2 model for power_law_surrogate.i: implicit radial return where the creep rates come from
# TorchScriptCreepSurrogate wrapping the placeholder TorchScript file. The cell and wall dislocation
# densities are state variables because the surrogate takes them as inputs; the placeholder
# returns zero rates for them.
#
# State: eff_inelastic_strain (-), cell_dd and wall_dd (m^-2), inelastic_strain, neml2_stress.
# Forces: neml2_strain (-), T (K), flux (dpa/s), applied_vmises (MPa).

# The placeholder TorchScript file. torch.jit.load resolves it relative to the run directory.
model_file = 'power_law_creep.pt'

[Models]
  ###########################################################################
  # Trial state: compute J2 flow direction before the implicit solve
  ###########################################################################
  [trial_elastic_strain]
    type = SR2LinearCombination
    to = 'elastic_strain_neml2'
    from = 'neml2_strain inelastic_strain~1'
    weights = '1 -1'
  []
  [cauchy_stress]
    type = LinearIsotropicElasticity
    coefficient_types = 'YOUNGS_MODULUS POISSONS_RATIO'
    coefficients = '132000 0.3'
    strain = 'elastic_strain_neml2'
    stress = 'neml2_stress'
  []
  [flow_direction]
    type = AssociativeJ2FlowDirection
    mandel_stress = 'neml2_stress'
    flow_direction = 'flow_direction'
  []
  [trial_state]
    type = ComposedModel
    models = 'trial_elastic_strain cauchy_stress flow_direction'
  []

  ###########################################################################
  # Plastic strain update (used inside the implicit-solve residual)
  ###########################################################################
  [ep_rate]
    type = ScalarVariableRate
    variable = 'eff_inelastic_strain'
  []
  [plastic_strain_rate]
    type = AssociativePlasticFlow
    flow_direction = 'flow_direction'
    flow_rate = 'eff_inelastic_strain_rate'
    plastic_strain_rate = 'inelastic_strain_rate'
  []
  [plastic_strain]
    type = SR2ForwardEulerTimeIntegration
    variable = 'inelastic_strain'
  []
  [plastic_update]
    type = ComposedModel
    models = 'ep_rate plastic_strain_rate plastic_strain'
  []

  ###########################################################################
  # Stress update after plastic strain
  ###########################################################################
  [elastic_strain]
    type = SR2LinearCombination
    to = 'elastic_strain_neml2'
    from = 'neml2_strain inelastic_strain'
    weights = '1 -1'
  []
  [stress_update]
    type = ComposedModel
    models = 'elastic_strain cauchy_stress'
  []

  ###########################################################################
  # von Mises effective stress
  ###########################################################################
  [vonmises]
    type = SR2Invariant
    invariant_type = 'VONMISES'
    tensor = 'neml2_stress'
    invariant = 'vonmises_stress'
  []

  ###########################################################################
  # creep surrogate (inner) - all three rates for the implicit solve.
  # Uses the old equivalent plastic strain and current cell/wall iterates.
  # Outputs are renamed for the backward Euler integrators.
  #   equivalent_plastic_strain_rate -> eff_inelastic_strain_rate
  #   cell_dislocation_density_rate  -> cell_dd_rate  (mobile)
  #   wall_dislocation_density_rate  -> wall_dd_rate  (immobile)
  ###########################################################################
  [creep]
    type = TorchScriptCreepSurrogate
    model_file_name = ${model_file}
    von_mises_stress               = 'applied_vmises'   # VERIFY: prescribed constant, not the drifting computed stress
    temperature                    = 'T'
    equivalent_plastic_strain      = 'eff_inelastic_strain'
    cell_dislocation_density       = 'cell_dd'
    wall_dislocation_density       = 'wall_dd'
    flux                           = 'flux'
    equivalent_plastic_strain_rate = 'eff_inelastic_strain_rate'
    cell_dislocation_density_rate  = 'cell_dd_rate'
    wall_dislocation_density_rate  = 'wall_dd_rate'
  []

  ###########################################################################
  # Backward Euler consistency equations (implicit solve residuals)
  #   R0: ep      - ep_old      - dt * ep_rate      = 0
  #   R1: cell_dd - cell_dd_old - dt * cell_dd_rate = 0
  #   R2: wall_dd - wall_dd_old - dt * wall_dd_rate = 0
  ###########################################################################
  [integrate_ep]
    type = ScalarBackwardEulerTimeIntegration
    variable = 'eff_inelastic_strain'
  []
  [integrate_cell_dd]
    type = ScalarBackwardEulerTimeIntegration
    variable = 'cell_dd'
  []
  [integrate_wall_dd]
    type = ScalarBackwardEulerTimeIntegration
    variable = 'wall_dd'
  []

  ###########################################################################
  # Residual for the MNR Newton solve (3 equations, 3 unknowns)
  ###########################################################################
  [rate]
    type = ComposedModel
    models = 'plastic_update stress_update vonmises creep integrate_ep integrate_cell_dd integrate_wall_dd'
  []
[]

[EquationSystems]
  [eq_sys]
    type = NonlinearSystem
    model = 'rate'
    unknowns = 'eff_inelastic_strain cell_dd wall_dd'
  []
[]

[Solvers]
  [newton]
    type = Newton
    abs_tol = 1e-5
    rel_tol = 1e-5
    linear_solver = 'lu'
  []
  [lu]
    type = DenseLU
  []
[]

[Models]
  [predictor]
    type = ConstantExtrapolationPredictor
    unknowns_Scalar = 'eff_inelastic_strain cell_dd wall_dd'
  []
  [radial_return]
    type = ImplicitUpdate
    equation_system = 'eq_sys'
    solver = 'newton'
    predictor = 'predictor'
  []

  ###########################################################################
  # creep surrogate (outer) - rates for output reporting.
  # Evaluated once at the outer level with converged cell/wall states and
  # old ep. Outputs are renamed for reporting:
  #   equivalent_plastic_strain_rate -> eff_inelastic_strain_rate
  #   cell_dislocation_density_rate  -> cell_rate  (mobile)
  #   wall_dislocation_density_rate  -> wall_rate  (immobile)
  ###########################################################################
  [creep_report]
    type = TorchScriptCreepSurrogate
    model_file_name = ${model_file}
    von_mises_stress               = 'applied_vmises'   # VERIFY: prescribed constant, not the drifting computed stress
    temperature                    = 'T'
    equivalent_plastic_strain      = 'eff_inelastic_strain'
    cell_dislocation_density       = 'cell_dd'
    wall_dislocation_density       = 'wall_dd'
    flux                           = 'flux'
    equivalent_plastic_strain_rate = 'eff_inelastic_strain_rate'
    cell_dislocation_density_rate  = 'cell_rate'
    wall_dislocation_density_rate  = 'wall_rate'
  []

  ###########################################################################
  # Complete model - evaluated once per time step
  # After radial_return converges, cell_dd and wall_dd are the
  # backward-Euler MNR solution; no explicit forward Euler update needed.
  ###########################################################################
  [model]
    type = ComposedModel
    models = 'trial_state radial_return plastic_update elastic_strain cauchy_stress vonmises creep_report'
    additional_outputs = 'vonmises_stress eff_inelastic_strain neml2_stress
                          inelastic_strain elastic_strain_neml2
                          eff_inelastic_strain_rate cell_rate wall_rate
                          cell_dd wall_dd'
  []
[]
