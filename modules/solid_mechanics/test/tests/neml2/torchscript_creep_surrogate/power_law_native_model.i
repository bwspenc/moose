# NEML2 model for power_law_native.i: implicit radial return with a built-in power-law creep
# rate. It has the same structure as power_law_surrogate_model.i, with PerzynaPlasticFlowRate
# in place of TorchScriptCreepSurrogate and no dislocation densities.
#
# The rate is eff_inelastic_strain_rate = (applied_vmises / eta)^n. The reference stress eta is
# chosen so that the rate equals rate_ref at stress_ref. The temperature factor is 1 at the
# reference temperature, so the placeholder and this model agree at T = 1000 K only.
#
# State: eff_inelastic_strain (-), inelastic_strain, neml2_stress.
# Forces: neml2_strain (-), applied_vmises (MPa).

# (MPa) rate_ref = (stress_ref / eta)^n, so eta = stress_ref * rate_ref^(-1 / n).
# With rate_ref = 1e-2 1/s, stress_ref = 250 MPa and n = 5 (the defaults of
# make_power_law_surrogate.py), eta = 250 * 10^0.4 = 627.9716078774 MPa. NEML2 input files
# cannot evaluate expressions, so the number is written out.
eta = 627.9716078774
n = 5  # (-) stress exponent

[Models]
  [trial_elastic_strain]
    type = SR2LinearCombination
    to = 'elastic_strain_neml2'
    from = 'neml2_strain inelastic_strain~1'
    weights = '1 -1'
  []
  [cauchy_stress]
    type = LinearIsotropicElasticity
    coefficient_types = 'YOUNGS_MODULUS POISSONS_RATIO'
    coefficients = '132000 0.3'                  # (MPa, -) same as the surrogate model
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
  [vonmises]
    type = SR2Invariant
    invariant_type = 'VONMISES'
    tensor = 'neml2_stress'
    invariant = 'vonmises_stress'
  []

  # Power-law creep rate driven by the prescribed von Mises stress (MPa), not the computed one.
  [creep]
    type = PerzynaPlasticFlowRate
    yield_function = 'applied_vmises'
    flow_rate = 'eff_inelastic_strain_rate'
    reference_stress = ${eta}
    exponent = ${n}
  []
  [integrate_ep]
    type = ScalarBackwardEulerTimeIntegration
    variable = 'eff_inelastic_strain'
  []
  [rate]
    type = ComposedModel
    models = 'plastic_update stress_update vonmises creep integrate_ep'
  []
[]

[EquationSystems]
  [eq_sys]
    type = NonlinearSystem
    model = 'rate'
    unknowns = 'eff_inelastic_strain'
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
    unknowns_Scalar = 'eff_inelastic_strain'
  []
  [radial_return]
    type = ImplicitUpdate
    equation_system = 'eq_sys'
    solver = 'newton'
    predictor = 'predictor'
  []
  # The rate again, outside the solve, for reporting at the converged state.
  [creep_report]
    type = PerzynaPlasticFlowRate
    yield_function = 'applied_vmises'
    flow_rate = 'eff_inelastic_strain_rate'
    reference_stress = ${eta}
    exponent = ${n}
  []
  [model]
    type = ComposedModel
    models = 'trial_state radial_return plastic_update elastic_strain cauchy_stress vonmises creep_report'
    additional_outputs = 'vonmises_stress eff_inelastic_strain neml2_stress
                          inelastic_strain elastic_strain_neml2
                          eff_inelastic_strain_rate'
  []
[]
