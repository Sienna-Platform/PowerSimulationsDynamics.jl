# Eigenvalues 1/s below this do not count for the stability: a double zero of the angle and the speed
# has a rounding error far above the one of a single zero.
const SLOW_EIGENVALUE = 1e-4
# Largest error of a stability margin that is zero, in 1/s
const STABILITY_TOLERANCE = 1e-6
# The search of a margin ends with its two ends this close, in MW.
const MARGIN_TOLERANCE = 1e-3
# Two modes at neighboring points are the same mode above this likeness, which is 1 for equal ones.
const MIN_MODE_LIKENESS = 0.5

const CONTINUATION_BUILD_KWARGS =
    [:frequency_reference, :dynamic_branches, :all_lines_dynamic, :all_branches_dynamic]

"""
    struct ContinuationSmallSignalOutput

Result of [`continuation_small_signal_analysis`](@ref). The transfers are in MW, and the base case has
the transfer 0. Read it with:

- [`has_margin`](@ref) and [`get_margin`](@ref) : Smallest transfer at which a mode has less than the damping ratio `min_damping`
- [`get_critical_mode`](@ref) : Mode that has the least stability at the margin
- [`has_nose`](@ref) and [`get_nose_transfer`](@ref) : Largest transfer of the power flow
- [`get_transfers`](@ref) and [`get_small_signal_outputs`](@ref) : Transfer and [`SmallSignalOutput`](@ref PowerSimulationsDynamics.SmallSignalOutput) of each point
- [`get_modes`](@ref) : Path of each mode
- [`get_stop_reason`](@ref) and [`get_stop_message`](@ref) : Why the points end
"""
struct ContinuationSmallSignalOutput
    margin::Union{Nothing, Float64}
    critical_mode::Union{Nothing, eltype(fieldtype(SmallSignalOutput, :damping))}
    nose_transfer::Union{Nothing, Float64}
    transfers::Vector{Float64}
    outputs::Vector{SmallSignalOutput}
    modes::Vector{
        @NamedTuple{
            transfers::Vector{Float64},
            eigenvalues::Vector{ComplexF64},
            damping::Vector{Float64},
        }
    }
    stop_reason::Symbol
    stop_message::String
end

"Whether the system becomes unstable on the path, or has less damping than `min_damping`"
has_margin(result::ContinuationSmallSignalOutput) = !isnothing(result.margin)

"""
Smallest transfer in MW at which a mode has less than the damping ratio `min_damping`. It is `0.0` if
the base case has such a mode, and an error if the path has none. See [`has_margin`](@ref).
"""
function get_margin(result::ContinuationSmallSignalOutput)
    _check_margin(result)
    return result.margin
end

"""
Mode that has the least stability at the margin, with its `eigenvalue`, `damping` and the
`(device, state)` that participates the most in it. It is an error without a margin.
"""
function get_critical_mode(result::ContinuationSmallSignalOutput)
    _check_margin(result)
    return result.critical_mode
end

function _check_margin(result::ContinuationSmallSignalOutput)
    has_margin(result) && return
    throw(
        IS.ConflictingInputsError(
            "No mode loses its damping before the path ends at $(last(result.transfers)) MW with $(repr(result.stop_reason)). Use `has_margin` first.",
        ),
    )
end

"Whether the power flow has its largest transfer on the path"
has_nose(result::ContinuationSmallSignalOutput) = !isnothing(result.nose_transfer)

"Largest transfer of the power flow in MW. It is an error without one. See [`has_nose`](@ref)."
function get_nose_transfer(result::ContinuationSmallSignalOutput)
    has_nose(result) && return result.nose_transfer
    throw(
        IS.ConflictingInputsError(
            "The power flow has no nose before the path ends. Use `has_nose` first.",
        ),
    )
end

"Transfer in MW of each point with eigenvalues"
get_transfers(result::ContinuationSmallSignalOutput) = result.transfers

"[`SmallSignalOutput`](@ref PowerSimulationsDynamics.SmallSignalOutput) of each point"
get_small_signal_outputs(result::ContinuationSmallSignalOutput) = result.outputs

"""
Path of each mode of the base case, with its `transfers`, `eigenvalues` and `damping`. The mode with the
least damping at the base case comes first. A complex pair is one mode. If a pair becomes two real modes,
its path continues with one of them. A path ends where no mode of the next point is like it.
"""
get_modes(result::ContinuationSmallSignalOutput) = result.modes

"""
Why the points end: `:nose`, `:target`, `:device_start` if a device does not start, most often because it
is at a limit, `:linear_model` if a point has no linear state model, or `:power_flow` if the power flow
does not go on
"""
get_stop_reason(result::ContinuationSmallSignalOutput) = result.stop_reason

"Text that explains the stop reason, such as the device and its limit for `:device_start`"
get_stop_message(result::ContinuationSmallSignalOutput) = result.stop_message

# ------------------------------- The system at a transfer -------------------------------

# A power of a component, its value at the base case, and its relative change for each MW
const MovedPower = Tuple{PSY.Component, PowerFlowSensitivityParameter, Float64, Float64}

# `sys` is a copy. `unit` is the transfer in MW of a loading of 1 in `results`.
struct TransferPath
    sys::PSY.System
    moved::Vector{MovedPower}
    results::PF.ContinuationResults
    unit::Float64
end

_get_transfer(path::TransferPath, point::PF.ContinuationPoint) =
    PF.get_loading(point) * path.unit

_get_powers(component::PSY.Component) =
    filter(name -> contains(String(name), "power"), _get_power_flow_parameters(component))

_is_at_reference(component::PSY.Component) =
    PSY.get_bustype(PSY.get_bus(component)) == PSY.ACBusTypes.REF

"Active power in MW of a component at the base case. The power flow computes the one of a unit."
_get_base_transfer(op::OperatingPoint, unit::T) where {T <: PSY.StaticInjection} =
    first(get(op.powers, (T, PSY.get_name(unit)), (0.0, 0.0))) * PSY.get_base_power(unit)
function _get_base_transfer(::OperatingPoint, load::PSY.ElectricLoad)
    names = filter(name -> !contains(String(name), "reactive"), _get_powers(load))
    values = [_get_value(load, PowerFlowSensitivityParameter(load, name)) for name in names]
    return sum(values) * PSY.get_base_power(load)
end

"Components of `sys` with the names of the `given` ones that have a part of the transfer"
function _find_components(sys::PSY.System, op::OperatingPoint, given, side::String)
    found = map(collect(given)) do component
        T, name = typeof(component), PSY.get_name(component)
        isempty(_get_powers(component)) && throw(
            IS.ConflictingInputsError(
                "$(nameof(T)) $name cannot be in the $side. Use generators and loads.",
            ),
        )
        own = PSY.get_component(T, sys, name)
        isnothing(own) &&
            throw(IS.ConflictingInputsError("$(nameof(T)) $name not found in the System."))
        return own
    end
    unique!(objectid, found)
    filter!(found) do component
        return _is_in_service(component) && _get_base_transfer(op, component) > 0.0
    end
    isempty(found) && throw(
        IS.ConflictingInputsError(
            "No component of the $side is available and has an active power larger than zero.",
        ),
    )
    return found
end

# The units of the source give more and its loads draw less. It is the opposite in the sink.
_get_source_sign(::PSY.StaticInjection) = 1
_get_source_sign(::PSY.ElectricLoad) = -1

"Each component takes a part of the transfer in proportion to its active power at the base case."
function _find_moved_powers(sys::PSY.System, op::OperatingPoint, source, sink)
    from = _find_components(sys, op, source, "source")
    to = _find_components(sys, op, sink, "sink")
    isdisjoint(objectid.(from), objectid.(to)) ||
        throw(IS.ConflictingInputsError("A component is in both the source and the sink."))
    moved = MovedPower[]
    for (components, sign) in ((from, 1), (to, -1))
        total = sum(component -> _get_base_transfer(op, component), components)
        for component in components
            # The power flow computes the power of a unit at the reference bus.
            sign_of_unit = _get_source_sign(component)
            sign_of_unit > 0 && _is_at_reference(component) && continue
            for name in _get_powers(component)
                parameter = PowerFlowSensitivityParameter(component, name)
                value = _get_value(component, parameter)
                push!(moved, (component, parameter, value, sign * sign_of_unit / total))
            end
        end
    end
    return moved
end

function _set_transfer!(moved::Vector{MovedPower}, transfer::Float64)
    for (component, parameter, value, change) in moved
        _set_value!(component, parameter, (1 + change * transfer) * value)
    end
    return
end

# Newton-Raphson keeps a start that is close to a solution. Near the nose there are two solutions, and
# another solver can find the other one.
function _make_newton_data(sys::PSY.System)
    solution_parameters = PF.SolutionParameters(; linear_solver = "KLU")
    pf = PF.ACPowerFlow{PF.NewtonRaphsonACPowerFlow}(; solution_parameters)
    return _make_power_flow_data(pf, sys, true)
end

"""
Copy `sys` and follow its power flow from the base case to the nose or to `target`. The loads have
constant power in the power flow, as in a [`Simulation`](@ref).
"""
function _make_transfer_path(sys::PSY.System, source, sink; target, steps)
    sys = deepcopy(sys)
    get_injections(data) = (
        p_gen = data.bus_active_power_injections[:, 1],
        p_load = data.bus_active_power_withdrawals[:, 1],
        q_load = data.bus_reactive_power_withdrawals[:, 1],
    )
    data = _make_power_flow_data(sys)
    base = get_injections(data)
    PF.solve_power_flow!(data)
    moved = _find_moved_powers(sys, OperatingPoint(data, sys), source, sink)
    # With the load of the system as the unit, small and large transfers need a similar number of steps.
    load = sum(p -> max(p, 0.0), base.p_load)
    unit = (load > 0.0 ? load : 1.0) * PSY.get_base_power(sys)
    _set_transfer!(moved, unit)
    direction = map(-, get_injections(_make_power_flow_data(sys)), base)
    _set_transfer!(moved, 0.0)
    follow(; kwargs...) = PF.solve_continuation_power_flow!(
        data; direction, target = target / unit, kwargs...,
    )
    # Long steps find the end of the path, and then it has its points.
    results = follow()
    last_loading = PF.get_loading(last(PF.get_points(results)))
    if last_loading > 0.0
        max_step = last_loading / steps
        # A step also has the change of the voltages, so there can be more points than `steps`.
        results = follow(; step = max_step, max_step, max_points = 500 + 100 * steps)
    end
    return TransferPath(sys, moved, results, unit)
end

"""
Set the components at `transfer` and solve the power flow from the voltages of the path, which are linear
between two points.
"""
function _solve_at_transfer!(path::TransferPath, transfer::Float64)
    points = PF.get_points(path.results)
    transfers = _get_transfer.(Ref(path), points)
    high = clamp(
        searchsortedfirst(transfers, transfer),
        min(2, length(points)),
        length(points),
    )
    low = max(high - 1, 1)
    s = low == high ? 0.0 :
        (transfer - transfers[low]) / (transfers[high] - transfers[low])
    between(get_values) =
        (1 - s) .* get_values(points[low]) .+ s .* get_values(points[high])
    _set_transfer!(path.moved, transfer)
    data = _make_newton_data(path.sys)
    data.bus_magnitude[:, 1] .= between(PF.get_bus_magnitude)
    data.bus_angles[:, 1] .= between(PF.get_bus_angles)
    PF.solve_power_flow!(data)
    return data
end

# ------------------------------- The eigenvalues at a transfer -------------------------------

# Keeps the errors of a build, which does not throw, and gives its warnings to another logger
struct ErrorCollector{T <: Logging.AbstractLogger} <: Logging.AbstractLogger
    messages::Vector{String}
    warnings::T
end
Logging.min_enabled_level(::ErrorCollector) = Logging.Warn
Logging.shouldlog(logger::ErrorCollector, level, args...) =
    level >= Logging.Error || (
        level >= Logging.min_enabled_level(logger.warnings) &&
        Logging.shouldlog(logger.warnings, level, args...)
    )
Logging.catch_exceptions(::ErrorCollector) = false
function Logging.handle_message(
    logger::ErrorCollector, level, message, args...; exception = nothing, kwargs...,
)
    level < Logging.Error &&
        return Logging.handle_message(logger.warnings, level, message, args...; kwargs...)
    push!(logger.messages, _describe_error(message, exception))
    return
end
_describe_error(message, ::Nothing) = string(message)
_describe_error(_, (e, _)::Tuple) = sprint(showerror, e)
_describe_error(_, e::Exception) = sprint(showerror, e)

# Gives each message to another logger one time. The decimal numbers in it do not count, because they
# change along the path.
struct PathLogger{T <: Logging.AbstractLogger} <: Logging.AbstractLogger
    shown::T
    known::Set{Tuple{Any, String}}
end
PathLogger(shown::Logging.AbstractLogger) = PathLogger(shown, Set{Tuple{Any, String}}())
Logging.min_enabled_level(logger::PathLogger) = Logging.min_enabled_level(logger.shown)
Logging.shouldlog(logger::PathLogger, args...) = Logging.shouldlog(logger.shown, args...)
function Logging.handle_message(
    logger::PathLogger, level, message, _module, group, id, args...; kwargs...,
)
    key = (id, replace(string(message), DECIMAL_NUMBER => ""))
    key in logger.known && return
    push!(logger.known, key)
    return Logging.handle_message(
        logger.shown, level, message, _module, group, id, args...; kwargs...,
    )
end
const DECIMAL_NUMBER = r"-?\d+\.\d+(e[-+]?\d+)?"

"""
Eigenvalues of `sys` at the power flow `data`, or the reason why there are none, as
`stop_reason => message`.
"""
function _analyze_power_flow(
    ::Type{T}, sys::PSY.System, data; kwargs...,
) where {T <: SimulationModel}
    first(PF.get_converged(data)) ||
        return :power_flow => "The power flow does not converge."
    collector = ErrorCollector(String[], Logging.current_logger())
    output = Logging.with_logger(collector) do
        sim = _make_simulation(T, sys, "", (0.0, 1.0); power_flow = data, kwargs...)
        _build!(sim)
        sim.status == BUILT && return _try_small_signal_analysis(sim)
        return :device_start => get(collector.messages, 1, "A device does not start.")
    end
    # A device can log an error and still start.
    _has_eigenvalues(output) && foreach(message -> @error(message), collector.messages)
    return output
end

function _try_small_signal_analysis(sim::Simulation)
    try
        return small_signal_analysis(sim)
    catch e
        return _describe_failure(e)
    end
end
_describe_failure(e::IS.ConflictingInputsError) = :linear_model => sprint(showerror, e)
_describe_failure(_) = rethrow()

_is_beyond(value, ::Nothing) = false
_is_beyond(value, (; min, max)) =
    !(min - BOUNDS_TOLERANCE <= value <= max + BOUNDS_TOLERANCE)
_get_limits(unit::T, name::Symbol) where {T} =
    hasfield(T, name) ? getfield(unit, name) : nothing

"Names of the units with an active or reactive power beyond its limits"
function _find_units_beyond_limits(sys::PSY.System, data)
    op = OperatingPoint(data, sys)
    return [
        name for ((T, name), (active, reactive)) in op.powers if
        _is_beyond(
            active,
            _get_limits(PSY.get_component(T, sys, name), :active_power_limits),
        ) ||
        _is_beyond(
            reactive,
            _get_limits(PSY.get_component(T, sys, name), :reactive_power_limits),
        )
    ]
end

# ------------------------------- The unstable transfer -------------------------------

"""
Smallest distance in 1/s of an eigenvalue to the damping ratio `min_damping`, and its mode. It is
negative if a mode has less damping.
"""
function _find_worst_mode(output::SmallSignalOutput, min_damping::Float64)
    modes = filter(mode -> abs(mode.eigenvalue) > SLOW_EIGENVALUE, output.damping)
    isempty(modes) && return Inf, nothing
    distance(mode) = -real(mode.eigenvalue) - min_damping * abs(mode.eigenvalue)
    value, k = findmin(distance, modes)
    return value, modes[k]
end

_has_enough_damping(output::SmallSignalOutput, min_damping) =
    first(_find_worst_mode(output, min_damping)) >= -STABILITY_TOLERANCE

"""
Smallest transfer at which a mode has less than the damping ratio `min_damping`, and this mode. The
smallest distance of all modes needs no match of modes. It can jump where a real mode is near zero.
"""
function _find_margin(analyze, transfers, outputs, min_damping)
    k = findfirst(output -> !_has_enough_damping(output, min_damping), outputs)
    isnothing(k) && return nothing, nothing
    k == 1 && return 0.0, last(_find_worst_mode(outputs[1], min_damping))
    low, high = transfers[k - 1], transfers[k]
    (f_low, _), (f_high, mode) = _find_worst_mode.(outputs[(k - 1):k], min_damping)
    bisect = false
    while high - low > MARGIN_TOLERANCE
        width = high - low
        # False position, or the middle if the last one did not halve the distance of the ends. Both
        # ends can be below zero, because a good point can be below it by the tolerance.
        transfer = if bisect || !isfinite(f_low) || f_low <= 0
            (low + high) / 2
        else
            (low * f_high - high * f_low) / (f_high - f_low)
        end
        output = analyze(transfer)
        if !_has_eigenvalues(output)
            @warn "The margin is between $low and $high MW, because the system has no eigenvalues at $transfer MW: $(last(output))"
            return low, mode
        end
        f, worst = _find_worst_mode(output, min_damping)
        abs(f) < STABILITY_TOLERANCE && return transfer, worst
        if f > 0
            low, f_low = transfer, f
        else
            high, f_high, mode = transfer, f, worst
        end
        bisect = high - low > width / 2
    end
    return high, mode
end
_has_eigenvalues(::SmallSignalOutput) = true
_has_eigenvalues(::Pair) = false

# ------------------------------- The path of each mode -------------------------------

"""
Mode of `b` that continues each of the `modes` of `a`, or 0. The likeness of two modes is
`|wᵢ vⱼ| |wⱼ vᵢ|` with the left vectors `w` and the right vectors `v`, so it does not depend on the
units of the states.
"""
function _match_modes(a::SmallSignalOutput, b::SmallSignalOutput, modes::Vector{Int})
    matches = zeros(Int, length(modes))
    # A block that changes at a limit can change the states of the linear model.
    a.index == b.index || return matches
    likeness =
        abs.(a.eigenvectors \ b.eigenvectors) .*
        abs.(transpose(b.eigenvectors \ a.eigenvectors))
    candidates = _get_modes(b)
    pairs = [
        (likeness[i, j], n, j) for (n, i) in enumerate(modes) if i > 0 for
        j in candidates if likeness[i, j] >= MIN_MODE_LIKENESS
    ]
    # The best pairs first
    for (_, n, j) in sort!(pairs; rev = true)
        matches[n] == 0 && !(j in matches) && (matches[n] = j)
    end
    return matches
end

# One of each complex pair
_get_modes(output::SmallSignalOutput) =
    findall(λ -> imag(λ) >= 0 && abs(λ) > SLOW_EIGENVALUE, output.eigenvalues)

function _trace_modes(transfers::Vector{Float64}, outputs::Vector{SmallSignalOutput})
    first_output = first(outputs)
    modes = _get_modes(first_output)
    sort!(modes; by = k -> _damping_ratio(first_output.eigenvalues[k]))
    eigenvalues = [[first_output.eigenvalues[k]] for k in modes]
    for (a, b) in zip(outputs, Iterators.drop(outputs, 1))
        modes = _match_modes(a, b, modes)
        for (path, k) in zip(eigenvalues, modes)
            k > 0 && push!(path, b.eigenvalues[k])
        end
    end
    return map(eigenvalues) do path
        return (
            transfers = transfers[1:length(path)],
            eigenvalues = path,
            damping = _damping_ratio.(path),
        )
    end
end

# ------------------------------- The analysis -------------------------------

"""
    continuation_small_signal_analysis(
        ::Type{<:SimulationModel},
        system::PowerSystems.System;
        source,
        sink,
        min_damping = 0.0,
        target = Inf,
        steps = 20,
        kwargs...,
    )

Eigenvalues of the system as more power goes from `source` to `sink`, up to the largest transfer of the
power flow. The result is a [`ContinuationSmallSignalOutput`](@ref PowerSimulationsDynamics.ContinuationSmallSignalOutput)
with the transfer at which the system becomes unstable, which can be far below the one of the power flow.

```julia
result = continuation_small_signal_analysis(
    MassMatrixModel,
    sys;
    source = get_components(Generator, sys),
    sink = get_components(StaticLoad, sys),
)
has_margin(result)        # whether the system becomes unstable
get_margin(result)        # with this transfer in MW
get_critical_mode(result) # the mode that becomes unstable
get_nose_transfer(result) # the power flow has a solution up to this transfer in MW
```

In the source the generators give more and the loads draw less. In the sink the generators give less and
the loads draw more. Each component takes a part in proportion to its active power at the base case, and a
load keeps its power factor. A component that is out of service or has no active power has no part. The
reference bus supplies the change of the losses. A load of the source that is smaller than its part becomes
generation.

The path is a continuation power flow of PowerFlows with all the loads at constant power, as in the power
flow of a [`Simulation`](@ref). Their models in the dynamics stay as they are, and they have a large effect
on the result. The voltage set points stay too. `system` does not change.

- Reactive power limits are not in the power flow. A warning names the first units that pass a limit of their active or reactive power.
- A device that cannot start, most often because it is at a limit, ends the points and the result names it. It is an error at the base case.
- A mode that loses its damping and has it again between two points is not found, and the nose itself has no eigenvalues. Use more `steps`.
- Eigenvalues with `abs(λ) < 1e-4` 1/s do not count. This limit is larger than the one of [`is_stable`](@ref), because the angle and the speed can have a double zero.
- It computes all the eigenvalues at each point, so a system with thousands of states needs time.

# Arguments:

- `::SimulationModel` : [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref)
- `system` : [`PowerSystems.System`](@extref) **without** time delays
- `source`, `sink` : The generators and loads that change, such as the result of `get_components`
- `min_damping::Float64` : Default `0.0`. Damping ratio that each mode needs
- `target::Float64` : Default `Inf`. Largest transfer in MW
- `steps::Int` : Default `20`. Smallest number of steps from the base case to the end of the path
- `frequency_reference`, `dynamic_branches`, `all_lines_dynamic`, `all_branches_dynamic` : Options of [`Simulation`](@ref)
"""
function continuation_small_signal_analysis(
    ::Type{T},
    system::PSY.System;
    source,
    sink,
    min_damping = 0.0,
    target = Inf,
    steps = 20,
    kwargs...,
) where {T <: SimulationModel}
    check_kwargs(kwargs, CONTINUATION_BUILD_KWARGS, "continuation_small_signal_analysis")
    0 <= min_damping < 1 || throw(
        IS.ConflictingInputsError(
            "`min_damping` is a ratio from 0 to 1, and it is $min_damping.",
        ),
    )
    steps >= 1 ||
        throw(IS.ConflictingInputsError("`steps` is at least 1, and it is $steps."))
    target > 0 ||
        throw(IS.ConflictingInputsError("`target` is larger than 0 MW, and it is $target."))
    logger = PathLogger(Logging.current_logger())
    path = Logging.with_logger(logger) do
        return _make_transfer_path(system, source, sink; target, steps)
    end
    analyze(data) = _analyze_power_flow(T, path.sys, data; kwargs...)
    transfers, outputs, stop_reason, message = _analyze_points(analyze, path, logger)
    margin, critical_mode =
        _find_margin(transfers, outputs, Float64(min_damping)) do transfer
            return Logging.with_logger(logger) do
                return analyze(_solve_at_transfer!(path, transfer))
            end
        end
    nose_transfer = if PF.has_nose(path.results)
        _get_transfer(path, PF.get_nose(path.results))
    else
        nothing
    end
    return ContinuationSmallSignalOutput(
        margin,
        critical_mode,
        nose_transfer,
        transfers,
        outputs,
        _trace_modes(transfers, outputs),
        stop_reason,
        message,
    )
end

"Eigenvalues at the points of the path, and why they end"
function _analyze_points(analyze, path::TransferPath, logger::PathLogger)
    points = PF.get_points(path.results)
    # The power flow has no regular solution at the nose, which is the last point.
    PF.has_nose(path.results) && (points = points[1:(end - 1)])
    stop_reason, message = _get_path_end(path)
    transfers, outputs = Float64[], SmallSignalOutput[]
    known, warned = String[], false
    for point in points
        transfer = _get_transfer(path, point)
        data, output = Logging.with_logger(logger) do
            data = _solve_at_transfer!(path, transfer)
            return data, analyze(data)
        end
        if !_has_eigenvalues(output)
            stop_reason, message = output
            isempty(outputs) &&
                error("The system has no eigenvalues at the base case. $message")
            break
        end
        push!(transfers, transfer)
        push!(outputs, output)
        # A unit that is already beyond a limit at the base case says nothing about the path.
        beyond = _find_units_beyond_limits(path.sys, data)
        length(outputs) == 1 && (known = beyond)
        if !warned && !isempty(setdiff(beyond, known))
            warned = true
            @warn "The power of $(join(sort!(setdiff(beyond, known)), ", ")) passes a limit at the transfer $(round(transfer; digits = 2)) MW. The power flow does not have these limits, so the larger transfers of the result can be too high."
        end
    end
    return transfers, outputs, stop_reason, message
end

function _get_path_end(path::TransferPath)
    reason = PF.get_stop_reason(path.results)
    reason in (:nose, :target) && return reason => ""
    transfer = _get_transfer(path, last(PF.get_points(path.results)))
    return :power_flow => "The continuation power flow stops at $transfer MW with $(repr(reason))."
end
