abstract type Perturbation end

"""
    mutable struct BranchTrip <: Perturbation
        time::Float64
        branch_type::Type{<:[`PowerSystems.ACBranch`](@extref)}
        branch_name::String
    end

A BranchTrip completely disconnects a static branch from the system: a line, a transformer with two windings, a series compensator or a closed breaker. A branch in `dynamic_branches` or a `PowerSystems.ThreeWindingTransformer` gives an error.
A second trip of the same branch changes nothing, and a [`BranchImpedanceChange`](@ref) with multiplier 1.0 connects a line again.
**Note:** Islanding is currently not supported in `PowerSimulationsDynamics.jl`. If a [`BranchTrip`](@ref) isolates a generation unit, the system may diverge due to the isolated generator.

# Arguments:

- `time::Float64` : Defines when the Branch Trip will happen. This time should be inside the time span considered in the Simulation
- `branch_tipe::Type{<:PowerSystems.ACBranch}` : Branch type (subtype of [`PowerSystems.ACBranch`](@extref))
- `branch_name::String` : User defined name for identifying the branch
"""
mutable struct BranchTrip <: Perturbation
    time::Float64
    branch_type::Type{<:PSY.ACBranch}
    branch_name::String
end

"""
    mutable struct BranchImpedanceChange <: Perturbation
        time::Float64
        branch_type::Type{<:PSY.ACBranch}
        branch_name::String
        multiplier::Float64
    end

A BranchImpedanceChange multiplies the series impedance of a line, `r` and `x`, by a user defined multiplier. The shunts of the line, such as line charging, do not change. Currently there is only support for static lines, [`PowerSystems.Line`](@extref).
Future releases will provide support for a Dynamic Line.
The multiplier always refers to the impedance in the `System`, also after other changes of the same line. After a [`BranchTrip`](@ref), the change connects the line again with the new impedance and its shunts.

# Arguments:

- `time::Float64` : Defines when the Branch Impedance Change will happen. This time should be inside the time span considered in the Simulation
- `branch_tipe::Type{<:PowerSystems.ACBranch}` : Branch type (subtype of [`PowerSystems.ACBranch`](@extref))
- `branch_name::String` : User defined name for identifying the branch
- `multiplier::Float64` : Factor on the series impedance of the line. It must be larger than zero. For example, 2.0 doubles the impedance, and 0.5 represents two equal circuits in parallel.
"""
mutable struct BranchImpedanceChange <: Perturbation
    time::Float64
    branch_type::Type{<:PSY.ACBranch}
    branch_name::String
    multiplier::Float64
end

function _get_branch_for_perturbation(
    inputs::SimulationInputs,
    sys::PSY.System,
    perturbation::T,
) where {T <: Perturbation}
    branch = PSY.get_component(perturbation.branch_type, sys, perturbation.branch_name)
    if isnothing(branch) || !_is_connected(branch)
        throw(
            IS.ConflictingInputsError(
                "Branch $(perturbation.branch_type) $(perturbation.branch_name) not existent or unavailable in the system. Use PSY.show_components(system, $(perturbation.branch_type)) to check valid component names",
            ),
        )
    end
    if any(wrapper -> get_branch(wrapper) === branch, get_dynamic_branches(inputs))
        throw(
            IS.ConflictingInputsError(
                "$T supports only static branches, and $(perturbation.branch_name) is a dynamic branch. Take it out of `dynamic_branches`.",
            ),
        )
    end
    return branch
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::BranchImpedanceChange)
    if !(pert.multiplier > 0.0)
        throw(
            IS.ConflictingInputsError(
                "The multiplier of a BranchImpedanceChange must be larger than zero, and it is $(pert.multiplier). Use a BranchTrip to disconnect the branch.",
            ),
        )
    end
    branch = _get_branch_for_perturbation(inputs, sys, pert)
    if !isa(branch, PSY.Line)
        throw(
            IS.ConflictingInputsError(
                "BranchImpedanceChange supports only static lines, and $(PSY.get_name(branch)) is a $(typeof(branch)).",
            ),
        )
    end
    # The series admittance goes from y to y / multiplier.
    z = complex(PSY.get_r(branch, u"SU"), PSY.get_x(branch, u"SU"))
    Δy = (1.0 / pert.multiplier - 1.0) / z
    entries =
        _branch_entries(branch, get_network_reduction_data(inputs)) .+ (Δy, -Δy, -Δy, Δy)
    return _branch_affect(branch, entries)
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::BranchTrip)
    branch = _get_branch_for_perturbation(inputs, sys, pert)
    return _branch_affect(branch, ntuple(_ -> zero(ComplexF64), 4))
end

function _branch_affect(branch::PSY.ACBranch, entries::NTuple{4, ComplexF64})
    return (integrator) -> begin
        @debug "Changing the entries of branch $(PSY.get_name(branch)) in the Ybus" entries
        ybus_update!(integrator.p, branch, entries)
    end
end

_branch_affect(branch::PSY.ThreeWindingTransformer, ::NTuple{4, ComplexF64}) = throw(
    IS.ConflictingInputsError(
        "BranchTrip does not support a ThreeWindingTransformer, and $(PSY.get_name(branch)) is one.",
    ),
)

"""
Entries `(Y11, Y12, Y21, Y22)` that `branch` adds to the Ybus.
"""
_branch_entries(branch::PSY.ACBranch, nr::PNM.NetworkReductionData) =
    ComplexF64.(PNM.ybus_branch_entries(branch, nr))

# `ybus` holds the transpose of the admittance matrix. See `transform_ybus_to_rectangular`.
function ybus_update!(
    ybus::SparseArrays.SparseMatrixCSC{Float32, Int},
    branch::PSY.ACBranch,
    lookup::Dict{Int, Int},
    (Y11, Y12, Y21, Y22)::NTuple{4, ComplexF64},
)
    arc = PSY.get_arc(branch)
    from = lookup[PSY.get_number(PSY.get_from(arc))]
    to = lookup[PSY.get_number(PSY.get_to(arc))]
    n = length(lookup)
    for (row, col, Y) in
        ((from, from, Y11), (to, from, Y12), (from, to, Y21), (to, to, Y22))
        ybus[row, col] += real(Y)
        ybus[row, col + n] += imag(Y)
        ybus[row + n, col] -= imag(Y)
        ybus[row + n, col + n] += real(Y)
    end
    return
end

# NOTE: A FixedAdmittance ybus_update! method intentionally does not exist.
# FixedAdmittance is folded into the static Ybus by PNM.Ybus(sys) at build time
# (see _wrap_static_injectors / _wrap_loads in simulation_inputs.jl) and is
# never updated dynamically. If a FixedAdmittance perturbation is added in the
# future, the new ybus_update! method must mirror the rectangular four-entry
# pattern used for ACBranch above, since ybus_rectangular is real-valued Float32.

# Set the entries of `branch` in the Ybus, whatever earlier perturbations did to it.
function ybus_update!(
    inputs::SimulationInputs,
    branch::PSY.ACBranch,
    entries::NTuple{4, ComplexF64},
)
    key = (typeof(branch), PSY.get_name(branch))
    current = get(inputs.changed_branches, key) do
        return _branch_entries(branch, get_network_reduction_data(inputs))
    end
    ybus_update!(get_ybus(inputs), branch, get_lookup(inputs), entries .- current)
    inputs.changed_branches[key] = entries
    return
end

"""
    function NetworkSwitch(
        time::Float64,
        ybus::SparseArrays.SparseMatrixCSC{Complex{Float64}, Int},
    )

Allows to modify directly the admittance matrix, Ybus, used in the Simulation.
This allows the user to perform branch modifications, three phase faults (with impedance larger than zero) or branch trips, as long as the new Ybus provided captures that perturbation.
The new Ybus replaces all earlier changes. A later [`BranchTrip`](@ref) or [`BranchImpedanceChange`](@ref) takes the line as it is in the `System`, so the new Ybus must contain that line without changes.

# Arguments:

- `time::Float64` : Defines when the Network Switch will happen. This time should be inside the time span considered in the Simulation
- `ybus` : Complex admittance matrix, as a `PowerNetworkMatrices.Ybus` or a `SparseMatrixCSC{Complex{Float32}, Int}`. It must not have the dynamic branches and the constant impedance loads (`include_constant_impedance_loads = false`), because the simulation has its own model of them. A warning tells if it has them, but not for a branch if the switch also changes a static branch between the same buses, and not for a load if the switch also adds a shunt, such as a fault, at its bus
"""
mutable struct NetworkSwitch <: Perturbation
    time::Float64
    ybus_rectangular::SparseArrays.SparseMatrixCSC{Float32, Int}
    function NetworkSwitch(
        time::Float64,
        ybus::SparseArrays.SparseMatrixCSC{Complex{Float32}, Int},
    )
        n_bus = size(ybus)[1]
        sub_nets = PNM.find_subnetworks(ybus, collect(1:n_bus))
        length(sub_nets) > 1 && throw(IS.DataFormatError("Network not connected"))
        # TODO: Improve performance here
        ybus_rect = transform_ybus_to_rectangular(ybus)
        new(time, ybus_rect)
    end
end

function NetworkSwitch(time::Float64, ybus::PNM.Ybus)
    return NetworkSwitch(time, ybus.data)
end

# The simulation has its own model of the dynamic branches. If the new Ybus has them too, its change
# between their buses is their admittance.
function _warn_double_branches(change, inputs::SimulationInputs)
    n_buses = get_bus_count(inputs)
    branches = get_dynamic_branches(inputs)
    ybus = zero(change)
    for wrapper in branches
        branch = get_branch(wrapper)
        entries = _branch_entries(branch, get_network_reduction_data(inputs))
        ybus_update!(ybus, branch, get_lookup(inputs), entries)
    end
    names = String[]
    for wrapper in branches
        from, to = get_bus_ix_from(wrapper), get_bus_ix_to(wrapper)
        entries = [to, to + n_buses]
        if isapprox(change[from, entries], ybus[from, entries]; rtol = 1e-3)
            push!(names, PSY.get_name(wrapper))
        end
    end
    isempty(names) && return
    @warn "The Ybus of a NetworkSwitch has the dynamic branches $(join(names, ", ")), so they act twice after the switch. Build the Ybus from a System without them."
    return
end

# The simulation has its own model of the loads. A line without a tap changes the sum of a row of
# the Ybus only by its shunts, so the sum tells if the new Ybus has the loads of the bus too.
function _warn_double_loads(change, inputs::SimulationInputs, sys::PSY.System)
    n_buses = get_bus_count(inputs)
    loads = zeros(ComplexF64, n_buses)
    names = fill("", n_buses)
    for load in PSY.get_available_components(PSY.StandardLoad, sys)
        P = PSY.get_impedance_active_power(load, u"SU")
        Q = PSY.get_impedance_reactive_power(load, u"SU")
        ix = get_lookup(inputs)[PSY.get_number(PSY.get_bus(load))]
        loads[ix] += complex(P, -Q)
        names[ix] = PSY.get_name(PSY.get_bus(load))
    end
    # The matrix is transposed: the columns of a bus are the real and the imaginary part of its row
    sums = vec(sum(change[1:n_buses, :]; dims = 1))
    is_double = map(enumerate(loads)) do (ix, load)
        G, B = sums[ix], sums[ix + n_buses]
        iszero(real(load)) &&
            return !iszero(load) && isapprox(B, imag(load); rtol = 1e-3)
        return isapprox(G, real(load); rtol = 1e-3)
    end
    any(is_double) || return
    @warn "The Ybus of a NetworkSwitch has the constant impedance loads of $(join(names[is_double], ", ")), so they act twice after the switch. Build the PowerNetworkMatrices.Ybus with include_constant_impedance_loads = false."
    return
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::NetworkSwitch)
    change = pert.ybus_rectangular - get_ybus(inputs)
    _warn_double_branches(change, inputs)
    _warn_double_loads(change, inputs, sys)
    return (integrator) -> begin
        # TODO: This code can be more performant using SparseMatrix methods
        for (i, v) in enumerate(pert.ybus_rectangular)
            @debug "Changing Ybus network"
            integrator.p.ybus_rectangular[i] = v
        end
        empty!(integrator.p.changed_branches)
        return
    end
end

"""
    mutable struct ControlReferenceChange <: Perturbation
        time::Float64
        device::[`PowerSystems.DynamicInjection`](@extref)
        signal::Symbol
        ref_value::Float64
    end

A ControlReferenceChange allows to change the reference setpoint provided by a generator/inverter.

# Arguments:

- `time::Float64` : Defines when the Control Reference Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.DynamicInjection}` : Dynamic device ([`PowerSystems.DynamicInjection`](@extref))
- `signal::Symbol` : determines which reference setpoint will be modified. The accepted signals are:
    - `:P_ref`: Modifies the active power reference setpoint.
    - `:V_ref`: Modifies the voltage magnitude reference setpoint (if used).
    - `:Q_ref`: Modifies the reactive power reference setpoint (if used).
    - `:ω_ref`: Modifies the frequency setpoint.
- `ref_value::Float64` : User defined value for setpoint reference.
"""
mutable struct ControlReferenceChange <: Perturbation
    time::Float64
    device::PSY.DynamicInjection
    signal::Symbol
    ref_value::Float64

    function ControlReferenceChange(
        time::Float64,
        device::PSY.DynamicInjection,
        signal::Symbol,
        ref_value::Float64,
    )
        if signal ∉ ACCEPTED_CONTROL_REFS
            error("Signal $signal not accepted as a control reference change")
        end
        new(time, device, signal, ref_value)
    end
end

function _is_same_device(
    device1::DynamicWrapper{T},
    device2::T,
) where {T <: PSY.DynamicInjection}
    return PSY.get_name(device1) == PSY.get_name(device2)
end

function _is_same_device(
    ::DynamicWrapper{T},
    ::U,
) where {T <: PSY.DynamicInjection, U <: PSY.DynamicInjection}
    return false
end

function _find_device_index(inputs::SimulationInputs, device::PSY.DynamicInjection)
    wrapped_devices = get_dynamic_injectors(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

function _is_same_device(
    device1::StaticWrapper{T},
    device2::U,
) where {T <: PSY.StaticInjection, U <: PSY.StaticInjection}
    if T != U
        return false
    end
    if PSY.get_name(device1) == PSY.get_name(device2)
        return true
    elseif PSY.get_name(device1) != PSY.get_name(device2)
        return false
    else
        error("comparison failed for $device1 and $device2")
    end
end

function _find_device_index(inputs::SimulationInputs, device::PSY.StaticInjection)
    wrapped_devices = get_static_injectors(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::ControlReferenceChange)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    return (integrator) -> begin
        wrapped_device = get_dynamic_injectors(integrator.p)[wrapped_device_ix]
        @debug "Changing $(PSY.get_name(wrapped_device)) $(pert.signal) to $(pert.ref_value)"
        getfield(wrapped_device, pert.signal)[] = pert.ref_value
        return
    end
end

"""
    mutable struct SourceBusVoltageChange <: Perturbation
        time::Float64
        device::PSY.Source
        signal::Symbol
        ref_value::Float64
    end

A `SourceBusVoltageChange` allows to change the reference setpoint provided by a voltage source.

# Arguments:

- `time::Float64` : Defines when the Control Reference Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.Source}` : Voltage source device ([`PowerSystems.Source`](@extref))
- `signal::Symbol` : determines which reference setpoint will be modified. The accepted signals are:
    - :V_ref Modifies the internal voltage magnitude reference setpoint.
    - :θ_ref  Modifies the internal voltage angle reference setpoint.
- `ref_value::Float64` : User defined value for setpoint reference.
"""
mutable struct SourceBusVoltageChange <: Perturbation
    time::Float64
    device::PSY.Source
    signal::Symbol
    ref_value::Float64
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::SourceBusVoltageChange)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    return (integrator) -> begin
        wrapped_device = get_static_injectors(integrator.p)[wrapped_device_ix]
        if pert.signal == :V_ref
            set_V_ref(wrapped_device, pert.ref_value)
        elseif pert.signal == :θ_ref
            set_θ_ref(wrapped_device, pert.ref_value)
        else
            error("Signal $signal not accepted as a control reference change in SourceBus")
        end
        return
    end
end

"""
    mutable struct GeneratorTrip <: Perturbation
        time::Float64
        device::[`PowerSystems.DynamicInjection`](@extref)
    end

A `GeneratorTrip` allows to disconnect a Dynamic Generation unit from the system at a specified time.

# Arguments:

- `time::Float64` : Defines when the Generator Trip will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.DynamicInjection}` : Device to disconnect ([`PowerSystems.DynamicInjection`](@extref))
"""
mutable struct GeneratorTrip <: Perturbation
    time::Float64
    device::PSY.DynamicInjection
end

function get_affect(inputs::SimulationInputs, ::PSY.System, pert::GeneratorTrip)
    wrapped_device_ix = _find_device_index(inputs, pert.device)
    return (integrator) -> begin
        wrapped_device = get_dynamic_injectors(integrator.p)[wrapped_device_ix]
        ix_range = get_ix_range(wrapped_device)
        @debug "Changing connection status $(PSY.get_name(wrapped_device)), setting states $ix_range to 0.0"
        if integrator.du !== nothing
            @debug "setting du $ix_range to 0.0"
            integrator.du[ix_range] .= 0.0
        end
        integrator.u[ix_range] .= 0.0
        set_connection_status(wrapped_device, 0)
    end
end

"""
    mutable struct LoadChange <: Perturbation
        time::Float64
        device::[`PowerSystems.ElectricLoad`](@extref)
        signal::Symbol
        ref_value::Float64
    end

A LoadChange allows to change the active or reactive power setpoint from a load.

# Arguments:

- `time::Float64` : Defines when the Load Change will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.ElectricLoad}` : Load device ([`PowerSystems.ElectricLoad`](@extref))
- `signal::Symbol` : determines which reference setpoint will be modified. The accepted signals are:
    - `:P_ref`: Modifies the active power reference setpoint.
    - `:Q_ref`: Modifies the reactive power reference setpoint.
- `ref_value::Float64` : User defined value for setpoint reference. It is in per unit of the base power of the load.
"""
mutable struct LoadChange <: Perturbation
    time::Float64
    device::PSY.ElectricLoad
    signal::Symbol
    ref_value::Float64

    function LoadChange(
        time::Float64,
        device::PSY.ElectricLoad,
        signal::Symbol,
        ref_value::Float64,
    )
        # Currently I'm assumming P_ref and Q_ref are constant impedance to
        if signal ∈ [:P_ref, :Q_ref]
            @warn(
                "P_ref and Q_ref signals will be deprecated. It will be assumed as a change in constant impedance for StandardLoads and a change in constant power for PowerLoads. Allowed signals are $(ACCEPTED_LOADCHANGE_REFS)"
            )
        end
        if signal ∉ ACCEPTED_LOADCHANGE_REFS
            error("Signal $signal not accepted as a control reference change in Loads")
        end
        new(time, device, signal, ref_value)
    end
end

function _find_device_index(inputs::SimulationInputs, device::PSY.ElectricLoad)
    wrapped_devices = get_static_loads(inputs)
    wrapped_device_ixs = findall(x -> _is_same_device(x, device), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    end
    return wrapped_device_ixs[1]
end

# Term of the load model that each signal of a LoadChange sets
_load_signals(::Union{PSY.PowerLoad, PSY.ExponentialLoad}) =
    (P_ref = :P_power, P_ref_power = :P_power, Q_ref = :Q_power, Q_ref_power = :Q_power)
_load_signals(::PSY.StandardLoad) = (
    P_ref = :P_impedance,
    P_ref_impedance = :P_impedance,
    P_ref_power = :P_power,
    P_ref_current = :P_current,
    Q_ref = :Q_impedance,
    Q_ref_impedance = :Q_impedance,
    Q_ref_power = :Q_power,
    Q_ref_current = :Q_current,
)
_load_signals(ld::PSY.ElectricLoad) = error(
    "The load type of load $(PSY.get_name(ld)) is not supported for a LoadChange perturbation",
)

# Terms of a load in the data of the System, on the base of the load
_load_terms(ld::Union{PSY.PowerLoad, PSY.ExponentialLoad}) =
    Dict(
        :P_power => PSY.get_active_power(ld, u"CU"),
        :Q_power => PSY.get_reactive_power(ld, u"CU"),
    )
_load_terms(ld::PSY.StandardLoad) = Dict(
    :P_power => PSY.get_constant_active_power(ld, u"CU"),
    :P_current => PSY.get_current_active_power(ld, u"CU"),
    :P_impedance => PSY.get_impedance_active_power(ld, u"CU"),
    :Q_power => PSY.get_constant_reactive_power(ld, u"CU"),
    :Q_current => PSY.get_current_reactive_power(ld, u"CU"),
    :Q_impedance => PSY.get_impedance_reactive_power(ld, u"CU"),
)

_load_key(ld::PSY.ElectricLoad) = (typeof(ld), PSY.get_name(ld))

# The load of the perturbation can be in the System of the user, and the simulation has a copy.
_get_simulation_load(sys::PSY.System, ld::PSY.ElectricLoad) =
    PSY.get_component(typeof(ld), sys, PSY.get_name(ld))

# Set a term of a load, on the base of the load. The wrapper has the sum of the loads at the bus,
# and `changed_loads` the present terms of each load that a perturbation changed.
function _set_load_term!(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
    term::Symbol,
    value::Float64,
    base_power_conversion::Float64,
)
    terms = get!(() -> _load_terms(ld), inputs.changed_loads, _load_key(ld))
    change = (value - terms[term]) * base_power_conversion
    setproperty!(wrapper, term, getproperty(wrapper, term) + change)
    terms[term] = value
    return
end

function _set_load_term!(
    ::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ExponentialLoad,
    term::Symbol,
    value::Float64,
    base_power_conversion::Float64,
)
    params = get_exp_params(wrapper)[get_exp_names(wrapper)[PSY.get_name(ld)]]
    field = term == :P_power ? :P_exp : :Q_exp
    setproperty!(params, field, value * base_power_conversion)
    return
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::LoadChange)
    wrapped_device_ix = _find_zip_load_ix(inputs, pert.device)
    ld = _get_simulation_load(sys, pert.device)
    if !PSY.get_available(ld)
        @error("Load $(PSY.get_name(ld)) is unavailable. Perturbation ignored")
        return Returns(nothing)
    end
    term = get(_load_signals(ld), pert.signal, nothing)
    if isnothing(term)
        error(
            "Signal $(pert.signal) is not accepted for $(typeof(ld)) $(PSY.get_name(ld)). Use one of $(keys(_load_signals(ld))).",
        )
    end
    base_power_conversion = PSY.get_base_power(ld) / PSY.get_base_power(sys)
    return (integrator) -> begin
        wrapper = get_static_loads(integrator.p)[wrapped_device_ix]
        @debug "Changing load $(PSY.get_name(ld)) $(pert.signal) to $(pert.ref_value)"
        _set_load_term!(
            integrator.p,
            wrapper,
            ld,
            term,
            pert.ref_value,
            base_power_conversion,
        )
        return
    end
end

"""
    mutable struct LoadTrip <: Perturbation
        time::Float64
        device::[`PowerSystems.ElectricLoad`](@extref)
    end

A `LoadTrip` allows the user to disconnect a load from the system.

# Arguments:

- `time::Float64` : Defines when the Generator Trip will happen. This time should be inside the time span considered in the Simulation
- `device::Type{<:PowerSystems.ElectricLoad}` : Load to disconnect ([`PowerSystems.ElectricLoad`](@extref))
"""
mutable struct LoadTrip <: Perturbation
    time::Float64
    device::PSY.ElectricLoad
end

function _trip_load!(
    inputs::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ElectricLoad,
    base_power_conversion::Float64,
)
    for term in keys(_load_terms(ld))
        _set_load_term!(inputs, wrapper, ld, term, 0.0, base_power_conversion)
    end
    return
end

function _trip_load!(
    ::SimulationInputs,
    wrapper::StaticLoadWrapper,
    ld::PSY.ExponentialLoad,
    ::Float64,
)
    exp_names = get_exp_names(wrapper)
    tripped_ix = pop!(exp_names, PSY.get_name(ld))
    deleteat!(get_exp_params(wrapper), tripped_ix)
    map!(ix -> ix > tripped_ix ? ix - 1 : ix, values(exp_names))
    return
end

function get_affect(inputs::SimulationInputs, sys::PSY.System, pert::LoadTrip)
    wrapped_device_ix = _find_zip_load_ix(inputs, pert.device)
    ld = _get_simulation_load(sys, pert.device)
    if !PSY.get_available(ld)
        @error("Load $(PSY.get_name(ld)) is unavailable. Perturbation ignored")
        return Returns(nothing)
    end
    base_power_conversion = PSY.get_base_power(ld) / PSY.get_base_power(sys)
    return (integrator) -> begin
        wrapper = get_static_loads(integrator.p)[wrapped_device_ix]
        @debug "Removing load $(PSY.get_name(ld))"
        _trip_load!(integrator.p, wrapper, ld, base_power_conversion)
        return
    end
end

function _find_zip_load_ix(
    inputs::SimulationInputs,
    device::U,
) where {U <: Union{PSY.PowerLoad, PSY.StandardLoad, PSY.ExponentialLoad}}
    if !isnothing(PSY.get_dynamic_injector(device))
        throw(
            IS.ConflictingInputsError(
                "$(typeof(device)) $(PSY.get_name(device)) has a dynamic model, so a LoadChange or a LoadTrip cannot change it. Use a GeneratorTrip of its dynamic model to disconnect it.",
            ),
        )
    end
    wrapped_devices = get_static_loads(inputs)
    bus_affected = PSY.get_bus(device)
    wrapped_device_ixs =
        findall(x -> PSY.get_name(x) == PSY.get_name(bus_affected), wrapped_devices)
    if isempty(wrapped_device_ixs)
        error(
            "Device $(typeof(device))-$(PSY.get_name(device)) not found in the simulation inputs",
        )
    else
        IS.@assert_op length(wrapped_device_ixs) == 1
    end
    return wrapped_device_ixs[1]
end

"""
    function PerturbState(
        time::Float64,
        index::Int,
        value::Float64,
    )
Allows the user to modify the state `index` by adding `value`. The user should modify dynamic states only, since algebraic state may require to do a reinitialization.
# Arguments:
- `time::Float64` : Defines when the modification of the state will happen. This time should be inside the time span considered in the Simulation.
- `index::Int` : Defines which state index you want to modify
- `value::Float64` : Defines how much the state will increase in value
"""
mutable struct PerturbState <: Perturbation
    time::Float64
    index::Int
    value::Float64
end

function get_affect(::SimulationInputs, ::PSY.System, pert::PerturbState)
    return (integrator) -> begin
        @debug "Modifying state"
        integrator.u[pert.index] += pert.value
        return
    end
end
