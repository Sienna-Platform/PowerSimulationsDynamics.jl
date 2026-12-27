module PowerSimulationsDynamicsControlSystemsBaseExt

import ControlSystemsBase
import PowerSimulationsDynamics: LinearModel

"""
    ss(m::LinearModel)

State space object of `ControlSystemsBase` with the matrices of `m`. The inputs, outputs and states keep the
order of `m.inputs`, `m.outputs` and `m.states`. Time is in seconds and frequency in rad/s.
"""
ControlSystemsBase.ss(m::LinearModel) = ControlSystemsBase.ss(m.A, m.B, m.C, m.D)

end
