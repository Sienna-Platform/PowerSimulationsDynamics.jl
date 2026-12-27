"""
Current states of a branch: the inductance and resistance in series, behind the ideal
transformer at the from bus, and the inductive shunt of each bus that has one.
The states are in a reference frame that turns at `ω_sys`.
"""
function mdl_branch_ode!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    voltage_r_from::T,
    voltage_i_from::T,
    voltage_r_to::T,
    voltage_i_to::T,
    current_r_from::AbstractArray{T},
    current_i_from::AbstractArray{T},
    current_r_to::AbstractArray{T},
    current_i_to::AbstractArray{T},
    ω_sys::T,
    branch::BranchWrapper,
) where {T <: ACCEPTED_REAL_TYPES}
    L = get_x(branch)
    R = get_r(branch)
    ω_b = get_system_base_frequency(branch) * 2 * π
    a_r, a_i = reim(get_inverse_tap(branch))

    Il_r = device_states[1]
    Il_i = device_states[2]
    ΔV_r = (a_r * voltage_r_from - a_i * voltage_i_from) - voltage_r_to
    ΔV_i = (a_r * voltage_i_from + a_i * voltage_r_from) - voltage_i_to
    output_ode[1] = (ω_b / L) * (ΔV_r - (R * Il_r - ω_sys * L * Il_i))
    output_ode[2] = (ω_b / L) * (ΔV_i - (R * Il_i + ω_sys * L * Il_r))

    # The ideal transformer keeps the power, so the current takes the conjugate ratio.
    current_r_from[1] -= a_r * Il_r + a_i * Il_i
    current_i_from[1] -= a_r * Il_i - a_i * Il_r
    current_r_to[1] += Il_r
    current_i_to[1] += Il_i

    # `network_model` has the current of the capacitances at nominal frequency.
    y_from, y_to = get_bus_shunts(branch)
    Δb_from = (ω_sys - 1.0) * imag(y_from)
    Δb_to = (ω_sys - 1.0) * imag(y_to)
    current_r_from[1] += Δb_from * voltage_i_from
    current_i_from[1] -= Δb_from * voltage_r_from
    current_r_to[1] += Δb_to * voltage_i_to
    current_i_to[1] -= Δb_to * voltage_r_to

    b_from, b_to = get_b_magnetizing(branch)
    ix = 3
    if b_from < 0.0
        mdl_magnetizing_ode!(
            device_states,
            output_ode,
            ix,
            voltage_r_from,
            voltage_i_from,
            current_r_from,
            current_i_from,
            b_from,
            ω_sys,
            ω_b,
        )
        ix += 2
    end
    if b_to < 0.0
        mdl_magnetizing_ode!(
            device_states,
            output_ode,
            ix,
            voltage_r_to,
            voltage_i_to,
            current_r_to,
            current_i_to,
            b_to,
            ω_sys,
            ω_b,
        )
    end
    return
end

"""
Current states of an inductive shunt with susceptance `b < 0`, whose reactance is `-1 / b`.
They are the states `ix` and `ix + 1` of the branch: a view of them would copy its indexes.
"""
function mdl_magnetizing_ode!(
    device_states::AbstractArray{T},
    output_ode::AbstractArray{T},
    ix::Int,
    voltage_r::T,
    voltage_i::T,
    current_r::AbstractArray{T},
    current_i::AbstractArray{T},
    b::Float64,
    ω_sys::T,
    ω_b::Float64,
) where {T <: ACCEPTED_REAL_TYPES}
    Im_r = device_states[ix]
    Im_i = device_states[ix + 1]
    output_ode[ix] = ω_b * (-b * voltage_r + ω_sys * Im_i)
    output_ode[ix + 1] = ω_b * (-b * voltage_i - ω_sys * Im_r)

    current_r[1] -= Im_r
    current_i[1] -= Im_i
    return
end

"""
Add the derivative of the current from the branch into the bus with index `bus_ix`, divided by the
base speed, to the balance of the bus.
"""
function mdl_current_derivative!(
    balance_r,
    balance_i,
    output_ode,
    branch::BranchWrapper,
    bus_ix::Int,
)
    ω_b = get_system_base_frequency(branch) * 2 * π
    dIl_r, dIl_i = output_ode[1] / ω_b, output_ode[2] / ω_b
    b_from, b_to = get_b_magnetizing(branch)
    if get_bus_ix_from(branch) == bus_ix
        a_r, a_i = reim(get_inverse_tap(branch))
        balance_r[1] -= a_r * dIl_r + a_i * dIl_i
        balance_i[1] -= a_r * dIl_i - a_i * dIl_r
        if b_from < 0.0
            balance_r[1] -= output_ode[3] / ω_b
            balance_i[1] -= output_ode[4] / ω_b
        end
    end
    if get_bus_ix_to(branch) == bus_ix
        balance_r[1] += dIl_r
        balance_i[1] += dIl_i
        if b_to < 0.0
            ix = b_from < 0.0 ? 5 : 3
            balance_r[1] -= output_ode[ix] / ω_b
            balance_i[1] -= output_ode[ix + 1] / ω_b
        end
    end
    return
end
