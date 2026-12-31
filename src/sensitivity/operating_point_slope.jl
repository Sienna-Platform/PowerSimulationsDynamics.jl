# Slopes of the power flow solution. The slope of an operating point is also an `OperatingPoint`, with
# the derivatives in the places of the voltages and powers.

"""
What one unit of a parameter changes in the power flow, at constant voltages: the complex power that
each bus gives and the voltage set points, by the number of the bus.
"""
Base.@kwdef struct PowerFlowChange
    withdrawals::Dict{Int, ComplexF64} = Dict{Int, ComplexF64}()
    voltages::Dict{Int, Float64} = Dict{Int, Float64}()
    powers::Dict{Tuple{DataType, String}, Float64} =
        Dict{Tuple{DataType, String}, Float64}()
end

function _throw_no_derivative(p::PowerFlowSensitivityParameter, problem::String)
    name = "$(nameof(p.type)) $(p.name)"
    throw(
        IS.ConflictingInputsError(
            "The parameter $(repr(p.parameter)) of $name has no sensitivity: $problem.",
        ),
    )
end

_get_phasor(op::OperatingPoint, bus::PSY.ACBus) =
    ((V, θ) = get_voltage(op, bus); V * cis(θ))

_is_modeled(component::PSY.Component) = PSY.get_available(component)
_is_modeled(branch::PSY.ACBranch) = _is_connected(branch)
_is_modeled(device::PSY.StaticInjection) = _is_in_service(device)

"""
Component of the parameter, if the simulation can follow it.
"""
function _find_modeled_owner(sim::Simulation, p::PowerFlowSensitivityParameter)
    component = _find_owner(get_system(sim), p)
    _check_parameter(component, p)
    _is_modeled(component) || _throw_no_derivative(p, "it is not in service")
    return component
end

function _get_network_change(sim::Simulation, branch::PSY.ACBranch, p)
    inputs = get_simulation_inputs(sim)
    op, nr = get_operating_point(inputs), get_network_reduction_data(inputs)
    up, down, step = _get_variants(() -> _branch_entries(branch, nr), branch, p)
    (; from, to) = _get_ends(branch)
    V_from, V_to = _get_phasor(op, from), _get_phasor(op, to)
    Y11, Y12, Y21, Y22 = (up .- down) ./ 2step
    change = PowerFlowChange()
    for (bus, V, I) in (
        (from, V_from, Y11 * V_from + Y12 * V_to),
        (to, V_to, Y21 * V_from + Y22 * V_to),
    )
        change.withdrawals[PSY.get_number(bus)] = V * conj(I)
    end
    return change
end

_get_ends(branch::PSY.ACBranch) =
    (from = PSY.get_from(PSY.get_arc(branch)), to = PSY.get_to(PSY.get_arc(branch)))

function _get_network_change(sim::Simulation, load::PSY.ElectricLoad, p)
    isnothing(PSY.get_dynamic_injector(load)) ||
        _throw_no_derivative(p, "the load has a dynamic model")
    op, bus = get_operating_point(get_simulation_inputs(sim)), PSY.get_bus(load)
    up, down, step = _get_load_variants(load, p, op, 0)
    V = _get_phasor(op, bus)
    dI = (_get_load_current(up, reim(V)...) .- _get_load_current(down, reim(V)...)) ./ 2step
    return PowerFlowChange(;
        withdrawals = Dict(PSY.get_number(bus) => -V * conj(complex(dI...))),
    )
end

# Largest difference in per unit or radians between the operating point and a new power flow
const SAME_POINT = 1e-6

function _get_network_change(sim::Simulation, bus::PSY.ACBus, p)
    PSY.get_bustype(bus) in (PSY.ACBusTypes.PV, PSY.ACBusTypes.REF) || _throw_no_derivative(
        p, "a $(PSY.get_bustype(bus)) bus does not hold its voltage",
    )
    length(_get_joined_buses(sim, bus)) == 1 || _throw_no_derivative(
        p, "a branch without impedance joins the bus with another one",
    )
    return PowerFlowChange(; voltages = Dict(PSY.get_number(bus) => 1.0))
end

# The buses that are one bus of the network
function _get_joined_buses(sim::Simulation, bus::PSY.ACBus)
    lookup = get_lookup(get_simulation_inputs(sim))
    ix = lookup[PSY.get_number(bus)]
    return PSY.get_components(PSY.ACBus, get_system(sim)) do other
        return get(lookup, PSY.get_number(other), 0) == ix
    end
end

# A power flow at constant power does not need the exponents of the loads
function _get_power_flow_system(sim::Simulation)
    sys = get_system(sim)
    is_constant = get_operating_point(get_simulation_inputs(sim)).constant_power_loads
    return is_constant ? _with_supported_exponents(sys) : sys
end

"""
Solve the power flow of the simulation again from its operating point `op`, with `scale` times a change.
"""
function _solve_near(op::OperatingPoint, sys::PSY.System, change::PowerFlowChange, scale)
    data = _make_power_flow_data(sys, op.constant_power_loads)
    lookup = _complete_lookup(PF.get_bus_lookup(data), PF.get_network_reduction_data(data))
    for (number, (V, θ)) in op.voltages
        ix = lookup[number]
        data.bus_angles[ix, 1] = θ
        data.bus_type[ix, 1] == PSY.ACBusTypes.PQ && (data.bus_magnitude[ix, 1] = V)
    end
    for (number, S) in change.withdrawals
        data.bus_active_power_withdrawals[lookup[number], 1] += scale * real(S)
        data.bus_reactive_power_withdrawals[lookup[number], 1] += scale * imag(S)
    end
    for (number, slope) in change.voltages
        data.bus_voltage_setpoint[lookup[number], 1] += scale * slope
        data.bus_magnitude[lookup[number], 1] += scale * slope
    end
    # See `OperatingPoint(::Nothing, ...)`
    return Base.invokelatest(
        _solve_operating_point, data, sys, op.constant_power_loads,
    )::OperatingPoint
end

_combine(f, a::OperatingPoint, b::OperatingPoint) = OperatingPoint(
    Dict(key => f.(value, b.voltages[key]) for (key, value) in a.voltages),
    Dict(key => f.(value, b.powers[key]) for (key, value) in a.powers),
    a.constant_power_loads,
)
_get_largest(op::OperatingPoint) =
    maximum(maximum(abs, v) for table in (op.voltages, op.powers) for v in values(table))

"""
Throw an error if the simulation does not start from the power flow of its `System` as it is now, because
the slopes are those of this power flow.
"""
function _check_operating_point(op::OperatingPoint, sys::PSY.System)
    same = _solve_near(op, sys, PowerFlowChange(), 0.0)
    difference = _get_largest(_combine(-, same, op))
    difference <= SAME_POINT || throw(
        IS.ConflictingInputsError(
            "A PowerFlowSensitivityParameter needs a simulation that starts from the power flow of the System, and the two differ by up to $difference (per unit or radians). The System changed after the build, or the power flow of the simulation has other injections or settings.",
        ),
    )
    return
end

# Largest change of the power flow in the central differences, in per unit
const POWER_FLOW_STEP = 1e-4
# Largest difference of the slopes of the two sides, relative to the largest slope
const LARGEST_KINK = 1e-2

function _get_central_slope(
    op::OperatingPoint,
    up::OperatingPoint,
    down::OperatingPoint,
    step,
    p,
)
    change = _combine(-, up, down)
    bend = _combine(-, _combine(-, up, op), _combine(-, op, down))
    _get_largest(bend) <= LARGEST_KINK * _get_largest(change) || _throw_no_derivative(
        p,
        "the power flow has a kink at this value, for example because two units share the reactive power of a bus and one has no active power",
    )
    return _combine((a, b) -> (a - b) / 2step, up, down)
end

"""
Derivative of the operating point with respect to a parameter of a component of the `System` of the
simulation. `sys` has the loads as the power flow sees them.
"""
_get_point_slope(
    sim::Simulation,
    component::Union{PSY.ACBranch, PSY.ElectricLoad, PSY.ACBus},
    p,
    sys::PSY.System,
) = _get_change_slope(sim, component, p, sys)

function _get_change_slope(sim::Simulation, component, p, sys::PSY.System)
    op = get_operating_point(get_simulation_inputs(sim))
    change = _get_network_change(sim, component, p)
    largest = maximum(abs, [values(change.withdrawals)...; values(change.voltages)...])
    iszero(largest) && return _combine((a, _) -> zero(a), op, op)
    step = POWER_FLOW_STEP / largest
    up, down = map(scale -> _solve_near(op, sys, change, scale), (step, -step))
    return _get_central_slope(op, up, down, step, p)
end

# The units of a bus share its reactive power by their set points, so the `System` has the change.
function _get_point_slope(sim::Simulation, unit::PSY.StaticInjection, p, sys::PSY.System)
    op, bus = get_operating_point(get_simulation_inputs(sim)), PSY.get_bus(unit)
    key = (typeof(unit), PSY.get_name(unit))
    haskey(op.powers, key) || _throw_no_derivative(p, "it is not in the power flow")
    is_free =
        any(b -> PSY.get_bustype(b) == PSY.ACBusTypes.REF, _get_joined_buses(sim, bus))
    set_point = PSY.get_active_power_setpoint(unit, u"CU")
    is_free |= isnothing(set_point) || abs(first(op.powers[key]) - set_point) > SAME_POINT
    is_free &&
        _throw_no_derivative(p, "the power flow computes the active power of this unit")
    step = POWER_FLOW_STEP * PSY.get_base_power(sys) / PSY.get_base_power(unit)
    up, down, step = _get_variants(_find_owner(sys, p), p; step) do
        return _solve_near(op, sys, PowerFlowChange(), 0.0)
    end
    return _get_central_slope(op, up, down, step, p)
end
