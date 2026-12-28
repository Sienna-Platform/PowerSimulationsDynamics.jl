"""
Reactive compensation of the exciter of a generator. The exciter controls `|V - (R + jX) I|`, in per
unit of the machine, with the current `I` out of the unit. A negative `X` lets parallel units at one
bus share the reactive power. The measurement lag of the exciter does not apply to this term.

`R` and `X` are `R_comp` and `X_comp` of the dynamic generator. Returns `|V| - |V - (R + jX) I|`.
"""
function _get_compensation(device_states, inner_vars, dynamic_device)
    device = get_device(dynamic_device)
    R, X = PSY.get_R_comp(device), PSY.get_X_comp(device)
    iszero(R) && iszero(X) && return zero(eltype(inner_vars))
    machine = PSY.get_synchronous_machine_dynamics(device)
    states = @view device_states[get_local_state_ix(dynamic_device, typeof(machine))]
    δ = device_states[first(get_input_port_ix(dynamic_device, typeof(machine)))]
    V_R, V_I = inner_vars[VR_gen_var], inner_vars[VI_gen_var]
    sin_δ, cos_δ = sincos(δ)
    V_d, V_q = sin_δ * V_R - cos_δ * V_I, cos_δ * V_R + sin_δ * V_I
    I_d, I_q, _ = _stator_currents(machine, states, (V_d, V_q))
    V_c = _magnitude(complex(V_d, V_q) - complex(R, X) * complex(I_d, I_q))
    return sqrt(V_R^2 + V_I^2) - V_c
end

# Voltage reference of an exciter that compares it with the voltage of the terminal
_get_compensated_V_ref(dynamic_device, inner_vars) =
    get_V_ref(dynamic_device) + inner_vars[V_comp_var]

# The exciter started without the compensation at its voltage reference
function _add_start_compensation!(
    avr::PSY.ExcitationSystemDynamics,
    device_states,
    inner_vars,
    dynamic_device,
)
    V_ref =
        get_V_ref(dynamic_device) -
        _get_compensation(device_states, inner_vars, dynamic_device)
    PSY.set_V_ref!(avr, V_ref)
    set_V_ref(dynamic_device, V_ref)
    return
end

# Its reference is the field voltage
_add_start_compensation!(::PSY.AVRFixed, _, _, _) = nothing
