"""
Container for the output of a dynamic simulation run.

`SimulationResults` stores the solved trajectory together with lookup structures
used by post-processing utilities (state maps, bus lookup, setpoints, and
auxiliary pointers).
"""
struct SimulationResults
    global_index::MAPPING_DICT
    bus_lookup::Dict{Int, Int}
    system::PSY.System
    time_log::Dict{Symbol, Any}
    solution::SciMLBase.AbstractODESolution
    setpoints::Dict{String, Dict{String, Float64}}
    global_vars_update_pointers::Dict{Int, Int}
    network_reduction_data::PNM.NetworkReductionData
    perturbations::Vector{<:Perturbation}
    operating_point::OperatingPoint
    function SimulationResults(
        inputs::SimulationInputs,
        system::PSY.System,
        time_log,
        solution,
        perturbations::Vector{<:Perturbation},
    )
        new(
            make_global_state_map(inputs),
            get_lookup(inputs),
            system,
            time_log,
            solution,
            get_setpoints(inputs),
            get_global_vars_update_pointers(inputs),
            get_network_reduction_data(inputs),
            perturbations,
            get_operating_point(inputs),
        )
    end
end

get_global_index(res::SimulationResults) = res.global_index
get_bus_count(res::SimulationResults) = get_n_buses(res.system)
get_bus_lookup(res::SimulationResults) = res.bus_lookup
get_system(res::SimulationResults) = res.system
get_solution(res::SimulationResults) = res.solution
get_setpoints(res::SimulationResults) = res.setpoints
get_global_vars_update_pointers(res::SimulationResults) = res.global_vars_update_pointers

# Perturbations that `is_event` selects, in the order of the run
_get_events(is_event, res::SimulationResults) =
    sort(filter(is_event, res.perturbations); by = pert -> pert.time)

# First of the times `ts` with the values after an event at `time`. The solver can store the
# values before and after it at the same time.
function _first_index_after(ts, time::Float64)
    ix = searchsortedfirst(ts, time)
    return ix <= length(ts) && ts[ix] == time ? ix + 1 : ix
end

_is_reference_change(::Perturbation, ::String, ::Symbol) = false
_is_reference_change(pert::ControlReferenceChange, name::String, signal::Symbol) =
    PSY.get_name(pert.device) == name && pert.signal == signal

# Reference `signal` of a unit at the times `ts`, with its ControlReferenceChange
function _get_reference_series(
    res::SimulationResults,
    name::String,
    signal::Symbol,
    start_value::Float64,
    ts,
)
    series = fill(start_value, length(ts))
    for pert in _get_events(pert -> _is_reference_change(pert, name, signal), res)
        series[_first_index_after(ts, pert.time):end] .= pert.ref_value
    end
    return series
end

function _get_speed_reference_series(res::SimulationResults, name::String, ts)
    unit = PSY.get_component(PSY.DynamicInjection, get_system(res), name)
    return _get_reference_series(
        res,
        name,
        :ω_ref,
        _frequency_ref_pu(unit, PSY.get_frequency(get_system(res))),
        ts,
    )
end

_is_trip(::Perturbation, ::String) = false
_is_trip(pert::GeneratorTrip, name::String) = PSY.get_name(pert.device) == name

# The states of a tripped unit are zero, and not all the models give zero with them.
function _set_zero_after_trip!(
    values::Vector{Float64},
    res::SimulationResults,
    name::String,
    ts,
)
    for trip in _get_events(pert -> _is_trip(pert, name), res)
        values[_first_index_after(ts, trip.time):end] .= 0.0
    end
    return values
end

# The `dt` of a result getter: nothing, a time step, or the times, for example a range.
_sample_times(::Nothing) = nothing
_sample_times(dt::Real) = Float64(dt)
_sample_times(dt::AbstractVector{<:Real}) = convert(Vector{Float64}, dt)

function _get_bus_index(res::SimulationResults, bus_number::Int)
    return get(get_bus_lookup(res), bus_number) do
        error("Bus $bus_number is not in the network of the simulation.")
    end
end

"""
Internal function to obtain as a Vector of Float64 of a specific state. It receives the solution and the
global index for a state.

"""
function _post_proc_state_series(solution, ix::Int, dt::Nothing, unique_timestamps::Bool)
    if unique_timestamps
        ix_t = unique(i -> solution.t[i], eachindex(solution.t))
    else
        ix_t = eachindex(solution.t)
    end
    ts = solution.t[ix_t]
    state = solution[ix, ix_t]
    return ts, state
end

# Rounding error that a requested time can have at the ends of the results.
_time_tolerance(t_start::Float64, t_end::Float64) = 1e-9 * (t_end - t_start)

function _post_proc_state_series(solution, ix::Int, dt::Float64, ::Bool)
    t_start, t_end = first(solution.t), last(solution.t)
    ts = collect(range(t_start; stop = t_end, step = dt))
    # The rounding of the last step can put it just after the end.
    if last(ts) + dt - t_end <= _time_tolerance(t_start, t_end)
        push!(ts, t_end)
    end
    state = solution(ts; idxs = ix)
    return ts, state.u
end

function _post_proc_state_series(solution, ix::Int, dt::Vector{Float64}, ::Bool)
    t_start, t_end = first(solution.t), last(solution.t)
    tolerance = _time_tolerance(t_start, t_end)
    outside = findfirst(t -> !(t_start - tolerance <= t <= t_end + tolerance), dt)
    if !isnothing(outside)
        throw(
            IS.ConflictingInputsError(
                "The time $(dt[outside]) s in `dt` is not in the simulation results, which go from $t_start to $t_end s.",
            ),
        )
    end
    # The getters find the times of the events in the series.
    if !issorted(dt; lt = <=)
        throw(
            IS.ConflictingInputsError(
                "The times in `dt` must increase. A getter with `unique_timestamps = false` returns the time of an event twice, so use the times of one with `unique_timestamps = true`.",
            ),
        )
    end
    ts = clamp.(dt, t_start, t_end)
    state = solution(ts; idxs = ix)
    return ts, state.u
end

"""
Function to obtain the state time series of a specific state. It receives the simulation, and a tuple
containing the name of the Dynamic Device and the symbol of the state.
"""
function post_proc_state_series(
    res::SimulationResults,
    ref::Tuple{String, Symbol},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    global_state_index = get_global_index(res)
    if !haskey(global_state_index, ref[1])
        available_devices = join(keys(global_state_index), ", ")
        error("Device $(ref[1]) not found. Available devices: $available_devices")
    end

    state_dict = global_state_index[ref[1]]
    if !haskey(state_dict, ref[2])
        available_states = join(keys(state_dict), ", ")
        error(
            "State $(ref[2]) not found in device $(ref[1]). Available states: $available_states",
        )
    end

    ix = state_dict[ref[2]]
    return _post_proc_state_series(get_solution(res), ix, dt, unique_timestamps)
end

function _get_injector(res::SimulationResults, name::String)
    device = PSY.get_component(PSY.StaticInjection, get_system(res), name)
    isnothing(device) && error("Device $(name) not found in the system")
    return device
end

# Dynamic model of a device, for the outputs that only the dynamic models have
function _get_dynamic_model(res::SimulationResults, name::String)
    model = PSY.get_dynamic_injector(_get_injector(res, name))
    isnothing(model) && error("Dynamic model of $(name) not found in the system")
    return model
end

"""
Function to obtain voltage and output currents for a dynamic device. It receives the simulation, and the name
of the Dynamic Device.
"""
function post_proc_voltage_current_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)::NTuple{5, Vector{Float64}}
    #Note: Type annotation since get_dynamic_injector is type unstable and solution is Union{Nothing, DAESol}
    bus_lookup = get_bus_lookup(res)
    n_buses = length(bus_lookup)
    solution = res.solution
    device = _get_injector(res, name)
    bus_ix = _get_bus_index(res, PSY.get_number(PSY.get_bus(device)))
    ts, V_R, V_I =
        post_proc_voltage_series(solution, bus_ix, n_buses, dt, unique_timestamps)
    dyn_device = PSY.get_dynamic_injector(device)
    if !PSY.get_available(device)
        # The simulation leaves out an unavailable device.
        I_R, I_I = zero(V_R), zero(V_I)
    elseif isnothing(dyn_device)
        _, I_R, I_I = compute_output_current(res, device, V_R, V_I, dt, unique_timestamps)
    else
        _, I_R, I_I =
            compute_output_current(res, dyn_device, V_R, V_I, dt, unique_timestamps)
        _set_zero_after_trip!(I_R, res, name, ts)
        _set_zero_after_trip!(I_I, res, name, ts)
    end
    return ts, V_R, V_I, I_R, I_I
end

"""
Function to obtain voltage using the bus index (and not the bus number). It receives the solution, the bus index and
the total number of buses.

"""
function post_proc_voltage_series(
    solution,
    bus_ix::Int,
    n_buses::Int,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, V_R = _post_proc_state_series(solution, bus_ix, dt, unique_timestamps)
    _, V_I = _post_proc_state_series(solution, bus_ix + n_buses, dt, unique_timestamps)
    return collect(ts), collect(V_R), collect(V_I)
end

"""
Function to compute the real current output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_real_current_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, _, _, I_R, _ = post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, I_R
end
"""
Function to compute the imaginary current output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_imaginary_current_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, _, _, _, I_I = post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, I_I
end

"""
Function to compute the active power output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_activepower_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, V_R, V_I, I_R, I_I =
        post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, V_R .* I_R + V_I .* I_I
end

"""
Function to compute the active power output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_reactivepower_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, V_R, V_I, I_R, I_I =
        post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, V_I .* I_R - V_R .* I_I
end

"""
Function to compute the field current output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_field_current_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    bus_lookup = get_bus_lookup(res)
    n_buses = length(bus_lookup)
    solution = res.solution
    dyn_device = _get_dynamic_model(res, name)
    device = _get_injector(res, name)
    bus_ix = _get_bus_index(res, PSY.get_number(PSY.get_bus(device)))
    ts, V_R, V_I =
        post_proc_voltage_series(solution, bus_ix, n_buses, dt, unique_timestamps)
    _, I_fd = compute_field_current(res, dyn_device, V_R, V_I, dt, unique_timestamps)
    return ts, _set_zero_after_trip!(I_fd, res, name, ts)
end

"""
Function to compute the field voltage output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_field_voltage_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    dyn_device = _get_dynamic_model(res, name)
    ts, Vf = compute_field_voltage(res, dyn_device, dt, unique_timestamps)
    return ts, _set_zero_after_trip!(Vf, res, name, ts)
end

"""
Function to compute the pss output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the string
name of the Dynamic Injection device.

"""
function post_proc_pss_output_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    dyn_device = _get_dynamic_model(res, name)
    ts, Vs = compute_pss_output(res, dyn_device, dt, unique_timestamps)
    return ts, _set_zero_after_trip!(Vs, res, name, ts)
end

"""
Function to compute the mechanical torque output time series of a Dynamic Injection series out of the DAE Solution. It receives the solution and the
string name of the Dynamic Injection device.

"""
function post_proc_mechanical_torque_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    dyn_device = _get_dynamic_model(res, name)
    ts, τm = compute_mechanical_torque(res, dyn_device, dt, unique_timestamps)
    return ts, _set_zero_after_trip!(τm, res, name, ts)
end

# Series admittance of a branch after an event, over the one of its data
_admittance_factor(::BranchTrip) = 0.0
_admittance_factor(pert::BranchImpedanceChange) = 1.0 / pert.multiplier

_is_branch_change(::Perturbation, ::PSY.System, ::PSY.ACBranch) = false
_is_branch_change(
    pert::Union{BranchTrip, BranchImpedanceChange},
    sys::PSY.System,
    branch::PSY.ACBranch,
) = PSY.get_component(pert.branch_type, sys, pert.branch_name) === branch

_is_connected(branch::PSY.ACBranch) = PSY.get_available(branch)
_is_connected(branch::PSY.DiscreteControlledACBranch) =
    PSY.get_available(branch) &&
    PSY.get_branch_status(branch) == PSY.DiscreteControlledBranchStatus.CLOSED

"""
Function to compute the current flowing through an AC branch through their series element.
The current is computed through the `from` bus into the `to` bus. The ideal transformer of the
branch is at the `from` bus, so the first voltage is the one of the `from` bus over the tap.
"""
function post_proc_branch_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    system = get_system(res)
    bus_lookup = get_bus_lookup(res)
    n_buses = length(bus_lookup)
    solution = res.solution
    branch = PSY.get_component(PSY.ACBranch, system, name)
    if isnothing(branch)
        error("Branch $(name) not found in the system")
    end
    bus_from_number = PSY.get_number(PSY.get_from(PSY.get_arc(branch)))
    bus_to_number = PSY.get_number(PSY.get_to(PSY.get_arc(branch)))
    bus_from_ix = _get_bus_index(res, bus_from_number)
    bus_to_ix = _get_bus_index(res, bus_to_number)
    ts, V_R_from, V_I_from =
        post_proc_voltage_series(solution, bus_from_ix, n_buses, dt, unique_timestamps)
    _, V_R_to, V_I_to =
        post_proc_voltage_series(solution, bus_to_ix, n_buses, dt, unique_timestamps)
    V_from = complex.(V_R_from, V_I_from)
    V_to = complex.(V_R_to, V_I_to)
    V_from, I_flow =
        _compute_branch_current(res, branch, ts, V_from, V_to, dt, unique_timestamps)
    return ts,
    real.(V_from),
    imag.(V_from),
    V_R_to,
    V_I_to,
    real.(I_flow),
    imag.(I_flow)
end

function _compute_branch_current(
    res::SimulationResults,
    branch::PSY.ACBranch,
    ts,
    V_from,
    V_to,
    dt,
    unique_timestamps,
)
    name = PSY.get_name(branch)
    states = get(get_global_index(res), name, nothing)
    if !isnothing(states) && haskey(states, :Il_R)
        _, I_R = post_proc_state_series(res, (name, :Il_R), dt, unique_timestamps)
        _, I_I = post_proc_state_series(res, (name, :Il_I), dt, unique_timestamps)
        return V_from, complex.(I_R, I_I)
    end
    data = PNM.equivalent_branch(branch, res.network_reduction_data)
    z = complex(PNM.get_equivalent_r(data), PNM.get_equivalent_x(data))
    Y21 = _branch_entries(branch, res.network_reduction_data)[3]
    V_from = -Y21 * z * V_from
    factors = fill(_is_connected(branch) ? 1.0 : 0.0, length(ts))
    for pert in _get_events(p -> _is_branch_change(p, get_system(res), branch), res)
        factors[_first_index_after(ts, pert.time):end] .= _admittance_factor(pert)
    end
    return V_from, factors .* (V_from .- V_to) ./ z
end

"""
Function to compute the frequency of a Dynamic Injection component.
"""
function post_proc_frequency_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    dyn_device = _get_dynamic_model(res, name)
    ts, ω = compute_frequency(res, dyn_device, dt, unique_timestamps)
    return ts, _set_zero_after_trip!(ω, res, name, ts)
end

"""
    get_state_series(
        res::SimulationResults,
        ref::Tuple{String, Symbol};
        dt::Union{Nothing, Float64, Vector{Float64}} = nothing,
        unique_timestamps::Bool = true,
    )
    end

Function to obtain series of states out of DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `ref:Tuple{String, Symbol}` : Tuple used to identify the dynamic device, via its name, as a `String`, and the associated state as a `Symbol`.
"""
function get_state_series(
    res::SimulationResults,
    ref::Tuple{String, Symbol};
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_state_series(res, ref, _sample_times(dt), unique_timestamps)
end

"""
    get_voltage_magnitude_series(
        res::SimulationResults,
        bus_number::Int
    )

Function to obtain the voltage magnitude series out of the DAE Solution.

# Arguments:

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Bus number identifier
"""
function get_voltage_magnitude_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
)
    n_buses = get_bus_count(res)
    bus_ix = _get_bus_index(res, bus_number)
    ts, V_R, V_I =
        post_proc_voltage_series(
            res.solution,
            bus_ix,
            n_buses,
            _sample_times(dt),
            unique_timestamps,
        )
    return ts, sqrt.(V_R .^ 2 .+ V_I .^ 2)
end

"""
    get_voltage_angle_series(
        res::SimulationResults,
        bus_number::Int
    )

Function to obtain the voltage angle series out of the DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Bus number identifier
"""
function get_voltage_angle_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
)
    n_buses = get_bus_count(res)
    bus_ix = _get_bus_index(res, bus_number)
    ts, V_R, V_I =
        post_proc_voltage_series(
            res.solution,
            bus_ix,
            n_buses,
            _sample_times(dt),
            unique_timestamps,
        )
    return ts, atan.(V_I, V_R)
end

"""
    get_real_current_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the real current time series of a Dynamic Injection series out of the DAE Solution, in per unit of the base power of the system.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_real_current_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_real_current_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_imaginary_current_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the imaginary current time series of a Dynamic Injection series out of the DAE Solution, in per unit of the base power of the system.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_imaginary_current_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_imaginary_current_series(
        res,
        name,
        _sample_times(dt),
        unique_timestamps,
    )
end

"""
    get_activepower_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the active power output time series of a Dynamic Injection series out of the DAE Solution, in per unit of the base power of the system.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_activepower_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_activepower_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_reactivepower_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the reactive power output time series of a Dynamic Injection series out of the DAE Solution, in per unit of the base power of the system.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_reactivepower_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_reactivepower_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_field_current_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the field current time series of a Dynamic Generator out of the DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_field_current_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_field_current_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_field_voltage_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the field voltage time series of a Dynamic Generator out of the DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_field_voltage_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_field_voltage_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_pss_output_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the pss output time series of a Dynamic Generator out of the DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_pss_output_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_pss_output_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    get_mechanical_torque_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the mechanical torque time series of the mechanical torque out of the DAE Solution.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_mechanical_torque_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_mechanical_torque_series(
        res,
        name,
        _sample_times(dt),
        unique_timestamps,
    )
end

"""
    get_real_current_branch_flow(
            res::SimulationResults,
            name::String,
    )
Function to obtain the real part of the current in the series element of a Branch, in per unit on the system base.
The current flows from the `from` bus to the `to` bus. It does not include the shunts of the branch.
With a tap ratio or a phase shift, it is the current at the `to` bus, because the ideal transformer is at the `from` bus.

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref). The flow does not follow a [`NetworkSwitch`](@ref).
An unavailable branch or an open switch has no flow.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified line
"""
function get_real_current_branch_flow(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    ts, _, _, _, _, Ir, _ =
        post_proc_branch_series(res, name, _sample_times(dt), unique_timestamps)
    return ts, Ir
end

"""
    get_imaginary_current_branch_flow(
            res::SimulationResults,
            name::String,
    )
Function to obtain the imaginary part of the current in the series element of a Branch, in per unit on the system base.
The current flows from the `from` bus to the `to` bus. It does not include the shunts of the branch.
With a tap ratio or a phase shift, it is the current at the `to` bus, because the ideal transformer is at the `from` bus.

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref). The flow does not follow a [`NetworkSwitch`](@ref).
An unavailable branch or an open switch has no flow.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified line
"""
function get_imaginary_current_branch_flow(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    ts, _, _, _, _, _, Ii =
        post_proc_branch_series(res, name, _sample_times(dt), unique_timestamps)
    return ts, Ii
end

function _check_side(side::Symbol)
    side in (:from, :to) && return
    throw(
        IS.ConflictingInputsError(
            "The side of a branch must be :from or :to, and it is $(repr(side)).",
        ),
    )
end

"""
    get_activepower_branch_flow(
            res::SimulationResults,
            name::String,
            side::Symbol,
    )
Function to obtain the active power that enters the series element of a Branch at one end, in per unit on the system base.
The power does not include the shunts of the branch.

With `:from`, it is the power that flows out of the `from` bus into the branch.
With `:to`, it is the power that flows out of the `to` bus into the branch, so it is negative when the `to` bus receives power.

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref). The flow does not follow a [`NetworkSwitch`](@ref).
An unavailable branch or an open switch has no flow.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified line
- `side::Symbol` : Side of the branch, `:from` or `:to`
"""
function get_activepower_branch_flow(
    res::SimulationResults,
    name::String,
    side::Symbol;
    dt = nothing,
    unique_timestamps = true,
)
    _check_side(side)
    ts, V_R_from, V_I_from, V_R_to, V_I_to, Ir, Ii =
        post_proc_branch_series(res, name, _sample_times(dt), unique_timestamps)
    side === :from && return ts, V_R_from .* Ir + V_I_from .* Ii
    return ts, -(V_R_to .* Ir + V_I_to .* Ii)
end

"""
    get_reactivepower_branch_flow(
            res::SimulationResults,
            name::String,
            side::Symbol,
    )
Function to obtain the reactive power that enters the series element of a Branch at one end, in per unit on the system base.
The power does not include the shunts of the branch.

With `:from`, it is the power that flows out of the `from` bus into the branch.
With `:to`, it is the power that flows out of the `to` bus into the branch, so it is negative when the `to` bus receives power.

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref). The flow does not follow a [`NetworkSwitch`](@ref).
An unavailable branch or an open switch has no flow.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified line
- `side::Symbol` : Side of the branch, `:from` or `:to`
"""
function get_reactivepower_branch_flow(
    res::SimulationResults,
    name::String,
    side::Symbol;
    dt = nothing,
    unique_timestamps = true,
)
    _check_side(side)
    ts, V_R_from, V_I_from, V_R_to, V_I_to, Ir, Ii =
        post_proc_branch_series(res, name, _sample_times(dt), unique_timestamps)
    side === :from && return ts, V_I_from .* Ir - V_R_from .* Ii
    return ts, -(V_I_to .* Ir - V_R_to .* Ii)
end

"""
    get_frequency_series(
            res::SimulationResults,
            name::String,
    )

Function to obtain the frequency time series of a Dynamic Injection out of the DAE Solution.
It is zero after a [`GeneratorTrip`](@ref) of the device.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `name::String` : Name to identify the specified device
"""
function get_frequency_series(
    res::SimulationResults,
    name::String;
    dt = nothing,
    unique_timestamps = true,
)
    return post_proc_frequency_series(res, name, _sample_times(dt), unique_timestamps)
end

"""
    show_states_initial_value(res::SimulationResults)

Function to print initial states.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
"""
function show_states_initial_value(res::SimulationResults)
    global_index = get_global_index(res)
    devices = map(get_injectors_with_dynamics(get_system(res))) do unit
        device = PSY.get_dynamic_injector(unit)
        name = PSY.get_name(device)
        return name => [s => global_index[name][s] for s in PSY.get_states(device)]
    end
    branches = [
        name => sort(index; byvalue = true) for
        (name, index) in sort!(collect(global_index); by = first) if haskey(index, :Il_R)
    ]
    x0 = first(res.solution.u)
    return _show_states(get_system(res), get_bus_lookup(res), x0, devices, branches)
end
