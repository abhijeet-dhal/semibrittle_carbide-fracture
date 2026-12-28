# Analytical load sweep. t represents force in N.
[Mesh]
  type = GeneratedMesh
  dim = 1
  nx = 1
[]

[Problem]
  solve = false
[]

[Functions]
  [f_load_N]
    type = ParsedFunction
    expression = 't'
  []
  [f_a_um]
    type = ParsedFunction
    expression = '28.760613598638287*t^(1/3)'
  []
  [f_p0_GPa]
    type = ParsedFunction
    expression = '0.5772249458485825*t^(1/3)'
  []
  [f_sigma_ring_GPa]
    type = ParsedFunction
    expression = '0.09773120776272297*t^(1/3)'
  []
  [f_KI_MPa_sqrt_m]
    type = ParsedFunction
    expression = '0.19401094221900764*t^(1/3)'
  []
  [f_Pc_N]
    type = ParsedFunction
    expression = '136.9371628055506'
  []
[]

[Postprocessors]
  [load_N]
    type = FunctionValuePostprocessor
    function = 'f_load_N'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
  [a_um]
    type = FunctionValuePostprocessor
    function = 'f_a_um'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
  [p0_GPa]
    type = FunctionValuePostprocessor
    function = 'f_p0_GPa'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
  [sigma_ring_GPa]
    type = FunctionValuePostprocessor
    function = 'f_sigma_ring_GPa'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
  [KI_MPa_sqrt_m]
    type = FunctionValuePostprocessor
    function = 'f_KI_MPa_sqrt_m'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
  [Pc_N]
    type = FunctionValuePostprocessor
    function = 'f_Pc_N'
    point = '0 0 0'
    execute_on = 'TIMESTEP_END'
  []
[]

[Executioner]
  type = Transient
  dt = 0.05
  end_time = 30
[]

[Outputs]
  csv = true
[]

