module PowerSimulationsDynamicsControlSystemsBaseExt

import ControlSystemsBase
using PowerSimulationsDynamics:
    LinearModel, get_state_matrix, get_input_matrix, get_output_matrix, get_feedthrough_matrix

"""
    ss(m::LinearModel)

State space object of `ControlSystemsBase` with the matrices of `m`. The inputs, outputs and states keep the
order of `get_inputs(m)`, `get_outputs(m)` and `get_states(m)`. Time is in seconds and frequency in rad/s.
"""
ControlSystemsBase.ss(m::LinearModel) = ControlSystemsBase.ss(
    get_state_matrix(m), get_input_matrix(m), get_output_matrix(m), get_feedthrough_matrix(m))

end
