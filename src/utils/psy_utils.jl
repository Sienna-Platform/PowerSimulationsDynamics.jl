# This is where we do some type piracy on the PSY types
# The network does not have the unavailable buses
get_n_buses(sys::PSY.System) =
    count(Returns(true), PSY.get_components(PSY.get_available, PSY.ACBus, sys))

_is_online(::PSY.StaticInjection) = true
_is_online(unit::Union{PSY.ThermalGen, PSY.HydroGen, PSY.LogicalGenerationUnit}) =
    PSY.get_status(unit) == PSY.OperationalStates.ONLINE

# The network has no place for a device at a bus out of service
_is_in_service(x::PSY.StaticInjection) =
    PSY.get_available(x) && PSY.get_available(PSY.get_bus(x))

_filter_function(x::PSY.StaticInjection) =
    !isnothing(PSY.get_dynamic_injector(x)) && _is_in_service(x) && _is_online(x)

_is_load(::PSY.StaticInjection) = false
_is_load(::PSY.ElectricLoad) = true

"""
Warn about each available unit with a dynamic model that the simulation ignores because the
unit is not online.
"""
function _warn_offline_units(sys::PSY.System)
    offline_units = PSY.get_components(PSY.StaticInjection, sys) do unit
        return !isnothing(PSY.get_dynamic_injector(unit)) &&
               _is_in_service(unit) &&
               !_is_online(unit)
    end
    for unit in offline_units
        @warn "$(typeof(unit)) $(PSY.get_name(unit)) is available but its status is $(PSY.get_status(unit)), so the simulation ignores its dynamic model. The power flow still counts its power. Set its status to ONLINE, or make it unavailable."
    end
    return
end

# A System stores its components in a Dict, so indices must not follow its iteration order.
_sort_by_name(components) =
    sort!(collect(components); by = x -> (PSY.get_name(x), string(nameof(typeof(x)))))

"""
Warn about the available devices that the simulation ignores because their bus is out of service.
"""
function _warn_buses_out_of_service(sys::PSY.System)
    devices = PSY.get_components(PSY.get_available, PSY.StaticInjection, sys)
    ignored = _sort_by_name(filter(!_is_in_service, collect(devices)))
    isempty(ignored) && return
    names = join(["$(nameof(typeof(x))) $(PSY.get_name(x))" for x in ignored], ", ")
    @warn "The simulation ignores these devices, because their buses are out of service: $names. Make the devices unavailable too."
    return
end

function get_injectors_with_dynamics(sys::PSY.System)
    return _sort_by_name(
        PSY.get_components(x -> _filter_function(x), PSY.StaticInjection, sys),
    )
end

function get_injection_without_dynamics(sys::PSY.System)
    return _sort_by_name(
        PSY.get_components(
            x ->
                isnothing(PSY.get_dynamic_injector(x)) &&
                    _is_in_service(x) &&
                    !_is_load(x),
            PSY.StaticInjection,
            sys,
        ),
    )
end

"""
Available branches of `sys` that the simulation models with current states, sorted by name: the ones
in `names`, and all lines or all branches when requested.
"""
function get_dynamic_branches(
    sys::PSY.System,
    names::Vector{String},
    all_lines::Bool,
    all_branches::Bool,
)
    branches = collect(
        PSY.ACBranch,
        PSY.get_components(PSY.ACBranch, sys) do branch
            return PSY.get_available(branch) && PSY.get_name(branch) in names
        end,
    )
    unknown = setdiff(names, PSY.get_name.(branches))
    if !isempty(unknown)
        throw(
            IS.ConflictingInputsError(
                "`dynamic_branches` has names that are not available AC branches of the System: $(join(unknown, ", ")).",
            ),
        )
    end
    # Branches are a super set of Lines. Both options together are redundant.
    if all_branches
        append!(branches, PSY.get_components(PSY.get_available, PSY.ACBranch, sys))
    elseif all_lines
        append!(branches, PSY.get_components(PSY.get_available, PSY.Line, sys))
    end
    unique!(branch -> (typeof(branch), PSY.get_name(branch)), branches)
    if !allunique(PSY.get_name.(branches))
        throw(
            IS.ConflictingInputsError(
                "Two dynamic branches of different types have the same name. The simulation finds the states of a branch by its name, so rename one of them.",
            ),
        )
    end
    devices = PSY.get_dynamic_injector.(get_injectors_with_dynamics(sys))
    repeated = intersect(PSY.get_name.(branches), PSY.get_name.(devices))
    if !isempty(repeated)
        throw(
            IS.ConflictingInputsError(
                "A dynamic branch and a dynamic device have the same name: $(join(repeated, ", ")). The simulation finds the states of both by name, so rename one of them.",
            ),
        )
    end
    _check_state_names(branches)
    foreach(_check_dynamic_branch, branches)
    sort!(branches; by = PSY.get_name)
    return convert(Vector{PSY.ACTransmission}, branches)
end

# A line without impedance merges its buses, so it stays static.
_joins_buses(line::PSY.Line) =
    iszero(PSY.get_r(line, u"SU")) && iszero(PSY.get_x(line, u"SU"))
_joins_buses(::PSY.TwoWindingTransformer) = false

function _check_dynamic_branch(branch::Union{PSY.Line, PSY.TwoWindingTransformer})
    if PSY.get_x(branch, u"SU") <= 0.0 && !_joins_buses(branch)
        throw(
            IS.ConflictingInputsError(
                "$(typeof(branch)) $(PSY.get_name(branch)) needs a positive reactance to be a dynamic branch.",
            ),
        )
    end
    return
end

_check_dynamic_branch(branch::PSY.ACBranch) = throw(
    IS.ConflictingInputsError(
        "$(typeof(branch)) $(PSY.get_name(branch)) has no dynamic model. Only a Line or a TwoWindingTransformer can be a dynamic branch.",
    ),
)

"""
Real form `[G B; -B G]` of the transpose of `ybus`. `network_model` reads it by columns, and
column `i` then holds row `i` of `ybus`. The two differ only with phase shifters.
"""
function transform_ybus_to_rectangular(
    ybus::SparseArrays.SparseMatrixCSC{Complex{Float32}, Int},
)
    # TODO: Improve performance here
    y = SparseArrays.sparse(transpose(ybus))
    return hcat(vcat(real(y), -imag(y)), vcat(imag(y), real(y)))
end

function transform_load_to_constant_impedance(load::PSY.StandardLoad)
    # Total Load Calculations
    active_power, reactive_power, max_active_power, max_reactive_power =
        _compute_total_load_parameters(load)
    # Set Impedance Power
    PSY.set_impedance_active_power!(load, active_power * u"CU")
    PSY.set_impedance_reactive_power!(load, reactive_power * u"CU")
    PSY.set_max_impedance_active_power!(load, max_active_power * u"CU")
    PSY.set_max_impedance_reactive_power!(load, max_reactive_power * u"CU")
    # Set everything else to zero
    PSY.set_constant_active_power!(load, 0.0 * u"CU")
    PSY.set_constant_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_constant_active_power!(load, 0.0 * u"CU")
    PSY.set_max_constant_reactive_power!(load, 0.0 * u"CU")
    PSY.set_current_active_power!(load, 0.0 * u"CU")
    PSY.set_current_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_current_active_power!(load, 0.0 * u"CU")
    PSY.set_max_current_reactive_power!(load, 0.0 * u"CU")
    return
end

function _compute_total_load_parameters(load::PSY.StandardLoad)
    @warn "Load data is transformed under the assumption of a 1.0 p.u. Voltage Magnitude"
    # Constant Power Data
    constant_active_power = PSY.get_constant_active_power(load, u"CU")
    constant_reactive_power = PSY.get_constant_reactive_power(load, u"CU")
    max_constant_active_power = PSY.get_max_constant_active_power(load, u"CU")
    max_constant_reactive_power = PSY.get_max_constant_reactive_power(load, u"CU")
    # Constant Current Data
    current_active_power = PSY.get_current_active_power(load, u"CU")
    current_reactive_power = PSY.get_current_reactive_power(load, u"CU")
    max_current_active_power = PSY.get_max_current_active_power(load, u"CU")
    max_current_reactive_power = PSY.get_max_current_reactive_power(load, u"CU")
    # Constant Admittance Data
    impedance_active_power = PSY.get_impedance_active_power(load, u"CU")
    impedance_reactive_power = PSY.get_impedance_reactive_power(load, u"CU")
    max_impedance_active_power = PSY.get_max_impedance_active_power(load, u"CU")
    max_impedance_reactive_power = PSY.get_max_impedance_reactive_power(load, u"CU")
    # Total Load Calculations
    active_power = constant_active_power + current_active_power + impedance_active_power
    reactive_power =
        constant_reactive_power + current_reactive_power + impedance_reactive_power
    max_active_power =
        max_constant_active_power + max_current_active_power + max_impedance_active_power
    max_reactive_power =
        max_constant_reactive_power +
        max_current_reactive_power +
        max_impedance_reactive_power
    return active_power, reactive_power, max_active_power, max_reactive_power
end

function transform_load_to_constant_current(load::PSY.StandardLoad)
    # Total Load Calculations
    active_power, reactive_power, max_active_power, max_reactive_power =
        _compute_total_load_parameters(load)
    # Set Impedance Power
    PSY.set_current_active_power!(load, active_power * u"CU")
    PSY.set_current_reactive_power!(load, reactive_power * u"CU")
    PSY.set_max_current_active_power!(load, max_active_power * u"CU")
    PSY.set_max_current_reactive_power!(load, max_reactive_power * u"CU")
    # Set everything else to zero
    PSY.set_constant_active_power!(load, 0.0 * u"CU")
    PSY.set_constant_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_constant_active_power!(load, 0.0 * u"CU")
    PSY.set_max_constant_reactive_power!(load, 0.0 * u"CU")
    PSY.set_impedance_active_power!(load, 0.0 * u"CU")
    PSY.set_impedance_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_impedance_active_power!(load, 0.0 * u"CU")
    PSY.set_max_impedance_reactive_power!(load, 0.0 * u"CU")
    return
end

function transform_load_to_constant_power(load::PSY.StandardLoad)
    # Total Load Calculations
    active_power, reactive_power, max_active_power, max_reactive_power =
        _compute_total_load_parameters(load)
    # Set Impedance Power
    PSY.set_constant_active_power!(load, active_power * u"CU")
    PSY.set_constant_reactive_power!(load, reactive_power * u"CU")
    PSY.set_max_constant_active_power!(load, max_active_power * u"CU")
    PSY.set_max_constant_reactive_power!(load, max_reactive_power * u"CU")
    # Set everything else to zero
    PSY.set_current_active_power!(load, 0.0 * u"CU")
    PSY.set_current_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_current_active_power!(load, 0.0 * u"CU")
    PSY.set_max_current_reactive_power!(load, 0.0 * u"CU")
    PSY.set_impedance_active_power!(load, 0.0 * u"CU")
    PSY.set_impedance_reactive_power!(load, 0.0 * u"CU")
    PSY.set_max_impedance_active_power!(load, 0.0 * u"CU")
    PSY.set_max_impedance_reactive_power!(load, 0.0 * u"CU")
    return
end

function make_basic_bus(bus::PSY.ACBus)
    return PSY.ACBus(;
        number = PSY.get_number(bus),
        name = PSY.get_name(bus),
        available = PSY.get_available(bus),
        bustype = PSY.get_bustype(bus),
        voltage_limits = PSY.get_voltage_limits(bus, u"CU"),
        base_voltage = PSY.get_base_voltage(bus),
        voltage_setpoint = PSY.get_voltage_setpoint(bus),
        input_basis = u"CU",
    )
end

function make_basic_line(line::PSY.Line, sys::PSY.System)
    bus_original_from = PSY.get_arc(line).from
    bus_original_to = PSY.get_arc(line).to
    bus_from = PSY.get_bus(sys, PSY.get_number(bus_original_from))
    bus_to = PSY.get_bus(sys, PSY.get_number(bus_original_to))
    return PSY.Line(;
        name = PSY.get_name(line),
        available = PSY.get_available(line),
        arc = PSY.Arc(bus_from, bus_to),
        r = line.r,
        x = line.x,
        b = line.b,
        rating = line.rating,
        angle_limits = line.angle_limits,
        rating_b = line.rating_b,
        rating_c = line.rating_c,
        g = line.g,
        base_power = PSY.get_base_power(line),
        input_basis = u"CU",
    )
end

function build_ybus_from_branches(
    lines::Vector{<:PSY.Branch},
    buses::Vector{PSY.ACBus},
    ;
    base_power::Float64,
)
    sys = PSY.System(base_power)
    for b in buses
        bus = make_basic_bus(b)
        PSY.add_component!(sys, bus)
    end
    for l in lines
        line = make_basic_line(l, sys)
        PSY.add_component!(sys, line)
    end
    return PowerNetworkMatrices.Ybus(sys)
end
