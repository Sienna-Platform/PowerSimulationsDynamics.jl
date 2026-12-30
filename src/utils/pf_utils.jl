# PowerFlows gives the active and reactive power of the shunt at 1 per unit.
_get_shunt_power(shunt::PSY.SwitchedAdmittance) = PF._switched_admittance_withdrawal(shunt)

# A switched shunt stays a constant admittance.
function _hold_loads_at_constant_power!(data::PF.PowerFlowData, sys::PSY.System)
    total_active_power =
        data.bus_active_power_withdrawals .+
        data.bus_active_power_constant_current_withdrawals .+
        data.bus_active_power_constant_impedance_withdrawals
    total_reactive_power =
        data.bus_reactive_power_withdrawals .+
        data.bus_reactive_power_constant_current_withdrawals .+
        data.bus_reactive_power_constant_impedance_withdrawals
    data.bus_active_power_constant_current_withdrawals .= 0.0
    data.bus_active_power_constant_impedance_withdrawals .= 0.0
    data.bus_reactive_power_constant_current_withdrawals .= 0.0
    data.bus_reactive_power_constant_impedance_withdrawals .= 0.0
    for shunt in PSY.get_available_components(PSY.SwitchedAdmittance, sys)
        PF.add_switched_admittance!(data, shunt)
    end
    data.bus_active_power_withdrawals .=
        total_active_power .- data.bus_active_power_constant_impedance_withdrawals
    data.bus_reactive_power_withdrawals .=
        total_reactive_power .- data.bus_reactive_power_constant_impedance_withdrawals
    return
end

function _make_power_flow_data(sys::PSY.System, use_constant_power_loads::Bool = true)
    # The default solver on macOS does not always give the same last bit.
    solution_parameters = PF.SolutionParameters(; linear_solver = "KLU")
    pf = PF.ACPowerFlow{PF.TrustRegionACPowerFlow}(; solution_parameters)
    return _make_power_flow_data(pf, sys, use_constant_power_loads)
end

function _make_power_flow_data(
    pf::PF.AbstractACPowerFlow,
    sys::PSY.System,
    use_constant_power_loads::Bool,
)
    use_constant_power_loads || return PF.PowerFlowData(pf, sys)
    data = PF.PowerFlowData(pf, _with_supported_exponents(sys))
    _hold_loads_at_constant_power!(data, sys)
    return data
end

# PowerFlows refuses other exponents, and an exponent has no effect at constant power.
function _with_supported_exponents(sys::PSY.System)
    all(_has_zip_exponents, PSY.get_components(PSY.ExponentialLoad, sys)) && return sys
    copied_sys = deepcopy(sys)
    for load in PSY.get_components(!_has_zip_exponents, PSY.ExponentialLoad, copied_sys)
        PSY.set_alpha!(load, 0.0)
        PSY.set_beta!(load, 0.0)
    end
    return copied_sys
end

_has_zip_exponents(load::PSY.ExponentialLoad) =
    PSY.get_alpha(load) in (0.0, 1.0, 2.0) && PSY.get_beta(load) in (0.0, 1.0, 2.0)

_depends_on_voltage(::PSY.ElectricLoad) = false
_depends_on_voltage(load::PSY.ExponentialLoad) =
    (!iszero(PSY.get_alpha(load)) && !iszero(PSY.get_active_power(load, u"SU"))) ||
    (!iszero(PSY.get_beta(load)) && !iszero(PSY.get_reactive_power(load, u"SU")))
_depends_on_voltage(load::ZIPLoads) = any(
    !iszero,
    (
        PSY.get_current_active_power(load, u"SU"),
        PSY.get_current_reactive_power(load, u"SU"),
        PSY.get_impedance_active_power(load, u"SU"),
        PSY.get_impedance_reactive_power(load, u"SU"),
    ),
)

_find_loads(condition::Function, sys::PSY.System) = _sort_by_name(
    PSY.get_components(
        load -> PSY.get_available(load) && condition(load),
        PSY.ElectricLoad,
        sys,
    ),
)
_get_voltage_dependent_loads(sys::PSY.System) = _find_loads(_depends_on_voltage, sys)

function _list_names(components)
    names = join(PSY.get_name.(first(components, 3)), ", ")
    return length(components) > 3 ? "$names, ..." : names
end

"""
What the power flow has no model for in a load, or `nothing` if it has a model of the load.
"""
_get_pf_problem(load::PSY.ElectricLoad) =
    _get_pf_problem(load, PSY.get_dynamic_injector(load))
_get_pf_problem(::PSY.ElectricLoad, ::Nothing) = nothing
function _get_pf_problem(load::PSY.ExponentialLoad, ::Nothing)
    _has_zip_exponents(load) && return nothing
    return "ExponentialLoad $(PSY.get_name(load)) has the voltage exponents $(PSY.get_alpha(load)) and $(PSY.get_beta(load)), and the power flow supports only 0, 1 and 2"
end
_get_pf_problem(load::PSY.ElectricLoad, dynamic_model::PSY.DynamicInjection) =
    "$(nameof(typeof(load))) $(PSY.get_name(load)) has the dynamic model $(nameof(typeof(dynamic_model))), and the power flow has no model of it"
# Its control holds the active power, so its static load is a model of it.
_get_pf_problem(load::PSY.ElectricLoad, ::PSY.ActiveConstantPowerLoad) =
    _get_pf_problem(load, nothing)

# The problems of at most three loads, or `nothing`.
function _describe_pf_problems(sys::PSY.System)
    loads = _find_loads(!isnothing ∘ _get_pf_problem, sys)
    isempty(loads) && return nothing
    problems = join(_get_pf_problem.(first(loads, 3)), "; ")
    return length(loads) > 3 ? "$problems; and $(length(loads) - 3) more" : problems
end

function _check_loads_in_pf(sys::PSY.System, use_constant_power_loads::Bool)
    use_constant_power_loads && return
    problems = _describe_pf_problems(sys)
    isnothing(problems) && return
    throw(
        IS.ConflictingInputsError(
            "`use_constant_power_loads_in_pf = false` needs a power flow model of each load. $problems. Use `use_constant_power_loads_in_pf = true` to hold all loads at constant power in the power flow.",
        ),
    )
end

# How to use the load models in the power flow, or why this System does not allow it.
_advise_load_models(sys::PSY.System) = _advise_load_models(_describe_pf_problems(sys))
_advise_load_models(::Nothing) =
    "To use the load models in the power flow too, build the Simulation with `use_constant_power_loads_in_pf = false`."
_advise_load_models(problems::String) =
    "This System does not allow `use_constant_power_loads_in_pf = false`, which uses the load models in the power flow too: $problems."

function _warn_constant_power_loads(sys::PSY.System)
    loads = _get_voltage_dependent_loads(sys)
    isempty(loads) && return
    @warn "The power flow holds the loads that depend on the voltage at constant power ($(length(loads)): $(_list_names(loads))). The dynamics start from this power at the solved voltage, and use the model of each load, or its dynamic model if it has one. $(_advise_load_models(sys))"
    return
end

"""
Whether `data` of `sys` scales loads with the voltage. A switched shunt does not count.
"""
function _scales_loads_with_voltage(data::PF.PowerFlowData, sys::PSY.System)
    isempty(_get_voltage_dependent_loads(sys)) && return false
    bus_lookup =
        _complete_lookup(PF.get_bus_lookup(data), PF.get_network_reduction_data(data))
    shunts = zeros(_count_buses(bus_lookup), 2)
    for shunt in PSY.get_available_components(PSY.SwitchedAdmittance, sys)
        # `data` has all the buses of the System, or the simulation does not accept it
        bus_ix = bus_lookup[PSY.get_number(PSY.get_bus(shunt))]
        shunts[bus_ix, :] .+= _get_shunt_power(shunt)
    end
    current = (
        data.bus_active_power_constant_current_withdrawals,
        data.bus_reactive_power_constant_current_withdrawals,
    )
    impedance = (
        data.bus_active_power_constant_impedance_withdrawals,
        data.bus_reactive_power_constant_impedance_withdrawals,
    )
    return any(terms -> any(!iszero, terms[:, 1]), current) ||
           any(k -> !isapprox(impedance[k][:, 1], shunts[:, k]; atol = 1e-9), 1:2)
end

"""
Solve the first time step of the power flow of `sys` with the settings, the injections and the
voltages of `data` as its start.
"""
function _solve_again(
    data::PF.PowerFlowData,
    sys::PSY.System,
    use_constant_power_loads::Bool,
)
    again = _make_power_flow_data(PF.get_pf(data), sys, use_constant_power_loads)
    if PF.get_bus_lookup(again) != PF.get_bus_lookup(data)
        throw(
            IS.ConflictingInputsError(
                "The supplied power flow does not belong to this System, because it has other buses.",
            ),
        )
    end
    again.bus_active_power_injections .= data.bus_active_power_injections
    again.bus_reactive_power_injections .= data.bus_reactive_power_injections
    again.bus_voltage_setpoint .= data.bus_voltage_setpoint
    again.bus_angles .= data.bus_angles
    # A PV bus at a reactive power limit starts from its setpoint again.
    again.bus_magnitude .=
        ifelse.(
            again.bus_type .== PSY.ACBusTypes.PQ,
            data.bus_magnitude,
            data.bus_voltage_setpoint,
        )
    union!(again.filled_buses, data.filled_buses)
    merge!(again.supplied_active_inputs, data.supplied_active_inputs)
    PF.solve_power_flow!(again; time_steps = [1])
    return again
end
