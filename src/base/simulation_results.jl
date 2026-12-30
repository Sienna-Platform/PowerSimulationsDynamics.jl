# Time and units of the loss of synchronism that stopped a run
const LossOfSynchronism =
    Union{Nothing, @NamedTuple{time::Float64, units::Tuple{String, String}}}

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
    # Times at which the perturbations changed the system, in this order.
    changes::Vector{Tuple{Float64, Perturbation}}
    operating_point::OperatingPoint
    state_event_times::Vector{Pair{StateEvent, Float64}}
    dynamic_injectors::Vector{DynamicWrapper}
    loss_of_synchronism::LossOfSynchronism
    # Time of each change of the islands, and the number of the island of each bus after it
    island_changes::Vector{Tuple{Float64, Vector{Int}}}
    function SimulationResults(
        inputs::SimulationInputs,
        system::PSY.System,
        time_log,
        solution,
        perturbations::Vector{<:Perturbation},
        changes::Vector{Tuple{Float64, Perturbation}},
        state_event_times::Vector{Pair{StateEvent, Float64}},
        loss_of_synchronism::LossOfSynchronism,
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
            changes,
            get_operating_point(inputs),
            state_event_times,
            get_dynamic_injectors(inputs),
            loss_of_synchronism,
            get_network_islands(inputs).changes,
        )
    end
end

get_global_index(res::SimulationResults) = res.global_index
get_bus_count(res::SimulationResults) = _count_buses(get_bus_lookup(res))
get_bus_lookup(res::SimulationResults) = res.bus_lookup
_get_wrapper(res::SimulationResults, name::String) =
    only(filter(w -> PSY.get_name(w) == name, res.dynamic_injectors))
get_system(res::SimulationResults) = res.system
get_solution(res::SimulationResults) = res.solution
get_setpoints(res::SimulationResults) = res.setpoints
get_global_vars_update_pointers(res::SimulationResults) = res.global_vars_update_pointers
get_perturbations(res::SimulationResults) = res.perturbations
get_changes(res::SimulationResults) = res.changes
get_operating_point(res::SimulationResults) = res.operating_point

"""
    get_state_event_times(res::SimulationResults)

The [`StateEvent`](@ref)s that acted and their times, in seconds, as pairs `event => time` in the
order in which they acted. The time is the end of the delay, when the action ran. The vector is
empty if no state event acted.
"""
get_state_event_times(res::SimulationResults) = res.state_event_times

"""
    get_loss_of_synchronism(res::SimulationResults)

The loss of synchronism that stopped a run with an `angle_limit` in [`execute!`](@ref), or `nothing`
if none did. The result is `(time = t, units = (a, b))`: at the end of the step at `t`, in seconds,
the angle of the unit `a` was ahead of that of `b` by more than the limit. They have the largest
difference in the system.
"""
get_loss_of_synchronism(res::SimulationResults) = res.loss_of_synchronism

"""
Series of the [`InputSignal`](@ref) of a control signal of a device, or zeros without one.
"""
function _input_signal_series(
    res::SimulationResults,
    name::String,
    signal::Symbol,
    ts::AbstractVector{Float64},
)
    ix = findfirst(
        pert -> _is_signal_of(pert, ControlInput(name, signal)),
        get_perturbations(res),
    )
    isnothing(ix) && return zeros(length(ts))
    pert = get_perturbations(res)[ix]
    # The first of the two points at a jump has the state before it
    return map(eachindex(ts)) do k
        jump = findfirst(t -> 0.0 <= t - ts[k] <= EVENT_TIME_TOLERANCE, pert.times)
        isnothing(jump) && return Float64(pert.f(ts[k]))
        is_before = k == 1 || ts[k - 1] < ts[k]
        return Float64(pert.f(is_before ? prevfloat(pert.times[jump]) : pert.times[jump]))
    end
end

_is_signal_of(::Perturbation, ::ControlInput) = false
_is_signal_of(pert::InputSignal, input::ControlInput) = pert.input == input

_new_reference(::Perturbation, ::String, ::Symbol) = nothing
_new_reference(pert::ControlReferenceChange, name::String, signal::Symbol) =
    PSY.get_name(pert.device) == name && pert.signal === signal ? pert.ref_value : nothing

"""
Series of the reference `signal` of a device: `initial_value`, then the value of each
[`ControlReferenceChange`](@ref), plus the [`InputSignal`](@ref).
"""
function _reference_series(
    res::SimulationResults,
    name::String,
    signal::Symbol,
    initial_value::Float64,
    ts::Vector{Float64},
)
    series = fill(initial_value, length(ts))
    for (time, pert) in get_changes(res)
        value = _new_reference(pert, name, signal)
        isnothing(value) || (series[_first_index_after(ts, time):end] .= value)
    end
    return series .+ _input_signal_series(res, name, signal, ts)
end

get_network_reduction_data(res::SimulationResults) = res.network_reduction_data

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
        devices = PSY.get_components(
            d -> PSY.get_name(d) == ref[1],
            PSY.DynamicInjection,
            get_system(res),
        )
        reason = join(_explain_missing_state(d, ref[2]) for d in devices)
        error(
            "State $(ref[2]) not found in device $(ref[1]).$reason Available states: $available_states",
        )
    end

    ix = state_dict[ref[2]]
    return _post_proc_state_series(get_solution(res), ix, dt, unique_timestamps)
end

"""
Index of the first point of `ts` after the events at `event_time`. The solver stores the values
before and after the events at the same time.
"""
function _first_index_after(ts::Vector{Float64}, event_time::Float64)
    ix = searchsortedfirst(ts, event_time)
    return ix <= length(ts) && ts[ix] == event_time ? ix + 1 : ix
end

_is_trip(::Perturbation, ::String) = false
_is_trip(pert::GeneratorTrip, name::String) = PSY.get_name(pert.device) == name

"""
Set the series of an output of the device `name` to zero after its trip.
"""
function _remove_after_trip!(
    series::Vector{Float64},
    ts::Vector{Float64},
    res::SimulationResults,
    name::String,
)
    for (time, pert) in get_changes(res)
        _is_trip(pert, name) && (series[_first_index_after(ts, time):end] .= 0.0)
    end
    return
end

# Inverters give zeros without times for the outputs that only machines have.
_remove_after_trip!(::Vector{Float64}, ::Nothing, ::SimulationResults, ::String) = nothing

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
    n_buses = get_bus_count(res)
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
        # The states of a tripped device are zero, which is not zero current in all models
        _remove_after_trip!(I_R, ts, res, name)
        _remove_after_trip!(I_I, ts, res, name)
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
    n_buses = get_bus_count(res)
    solution = res.solution
    dyn_device = _get_dynamic_model(res, name)
    device = _get_injector(res, name)
    bus_ix = _get_bus_index(res, PSY.get_number(PSY.get_bus(device)))
    ts, V_R, V_I =
        post_proc_voltage_series(solution, bus_ix, n_buses, dt, unique_timestamps)
    _, I_fd = compute_field_current(res, dyn_device, V_R, V_I, dt, unique_timestamps)
    _remove_after_trip!(I_fd, ts, res, name)
    return ts, I_fd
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
    _remove_after_trip!(Vf, ts, res, name)
    return ts, Vf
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
    _remove_after_trip!(Vs, ts, res, name)
    return ts, Vs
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
    _remove_after_trip!(τm, ts, res, name)
    return ts, τm
end

function _get_ac_branch(res::SimulationResults, name::String)
    branch = PSY.get_component(PSY.ACBranch, get_system(res), name)
    if isnothing(branch)
        error("Branch $(name) not found in the system")
    end
    _check_two_port(branch)
    _check_merged(branch, get_bus_lookup(res))
    return branch
end

"""
Current in the series element of an AC branch, and the voltages at its two ends. The current
flows from the `from` bus to the `to` bus and leaves the branch at the `to` bus. The ideal
transformer of the branch is at the `from` bus, so the first voltage is the one of the `from`
bus divided by the complex tap, which a [`NetworkSwitch`](@ref) can change. All values are in per
unit on the system base.
"""
function post_proc_branch_series(
    res::SimulationResults,
    name::String,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    n_buses = get_bus_count(res)
    solution = res.solution
    branch = _get_ac_branch(res, name)
    bus_from_number = PSY.get_number(PSY.get_from(PSY.get_arc(branch)))
    bus_to_number = PSY.get_number(PSY.get_to(PSY.get_arc(branch)))
    bus_from_ix = _get_bus_index(res, bus_from_number)
    bus_to_ix = _get_bus_index(res, bus_to_number)
    ts, V_R_from, V_I_from =
        post_proc_voltage_series(solution, bus_from_ix, n_buses, dt, unique_timestamps)
    _, V_R_to, V_I_to =
        post_proc_voltage_series(solution, bus_to_ix, n_buses, dt, unique_timestamps)
    V_from, V_to = complex.(V_R_from, V_I_from), complex.(V_R_to, V_I_to)

    states = get(get_global_index(res), name, nothing)
    if !isnothing(states) && haskey(states, :Il_R)
        _, I_R = post_proc_state_series(res, (name, :Il_R), dt, unique_timestamps)
        _, I_I = post_proc_state_series(res, (name, :Il_I), dt, unique_timestamps)
        V_from ./=
            _complex_tap(PNM.equivalent_branch(branch, get_network_reduction_data(res)))
    else
        history = _get_branch_history(res, branch)
        _warn_unknown_state(branch, history)
        series = _get_state_series(history, ts)
        V_from ./= getproperty.(series, :tap)
        I_flow = _get_series_admittance.(series) .* (V_from .- V_to)
        I_R, I_I = real.(I_flow), imag.(I_flow)
    end
    return ts, real.(V_from), imag.(V_from), V_R_to, V_I_to, I_R, I_I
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
    # Without its states, the equation of a droop or an oscillator still gives a speed.
    _remove_after_trip!(ω, ts, res, name)
    return ts, ω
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

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref), and each [`NetworkSwitch`](@ref): see [Branches After a NetworkSwitch](@ref).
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

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref), and each [`NetworkSwitch`](@ref): see [Branches After a NetworkSwitch](@ref).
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

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref), and each [`NetworkSwitch`](@ref): see [Branches After a NetworkSwitch](@ref).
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

A dynamic branch uses its current states. A static branch follows its [`BranchTrip`](@ref) and [`BranchImpedanceChange`](@ref), and each [`NetworkSwitch`](@ref): see [Branches After a NetworkSwitch](@ref).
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
        return name => [s => global_index[name][s] for s in _get_states(device)]
    end
    branches = [
        name => sort(index; byvalue = true) for
        (name, index) in sort!(collect(global_index); by = first) if haskey(index, :Il_R)
    ]
    x0 = first(res.solution.u)
    return _show_states(get_system(res), get_bus_lookup(res), x0, devices, branches)
end
