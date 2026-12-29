"""
    _internal_impedance(device)

Impedance between the bus of a device and an internal voltage that turns at the speed of
`compute_frequency`, in per unit on the base of the device. The frequency divider uses it as the
weight of this speed.

It is `nothing` for a device whose current follows the voltage of the bus, and `missing` for a model
without a method. A model that holds a voltage needs a method.
"""
_internal_impedance(::PSY.DynamicInjection) = missing
_internal_impedance(::PSY.StaticInjection) = nothing
_internal_impedance(
    ::Union{
        PSY.SingleCageInductionMachine,
        PSY.SimplifiedSingleCageInductionMachine,
        PSY.ActiveConstantPowerLoad,
        PSY.DynamicExponentialLoad,
        PSY.CSVGN1,
        PSY.AggregateDistributedGenerationA,
    },
) = nothing
_internal_impedance(source::PSY.Source) =
    complex(PSY.get_R_th(source, u"CU"), PSY.get_X_th(source, u"CU"))
_internal_impedance(source::PSY.PeriodicVariableSource) =
    complex(PSY.get_R_th(source), PSY.get_X_th(source))
_internal_impedance(generator::PSY.DynamicGenerator) =
    _internal_impedance(PSY.get_synchronous_machine_dynamics(generator))
_internal_impedance(inverter::PSY.DynamicInverter) = _internal_impedance(
    PSY.get_active_power_control(inverter),
    PSY.get_inner_control(inverter),
    PSY.get_filter(inverter),
)

# With two reactances, the mean of the axes d and q
_internal_impedance(::PSY.SynchronousMachineDynamics) = missing
_internal_impedance(
    machine::Union{
        PSY.AndersonFouadMachine,
        PSY.SimpleAFMachine,
        PSY.MarconatoMachine,
        PSY.SimpleMarconatoMachine,
        PSY.SauerPaiMachine,
        PSY.GENTPJ,
        PSY.GENQEC,
    },
) = complex(PSY.get_R(machine), (PSY.get_Xd_pp(machine) + PSY.get_Xq_pp(machine)) / 2)
_internal_impedance(
    machine::Union{
        PSY.RoundRotorQuadratic,
        PSY.RoundRotorExponential,
        PSY.SalientPoleQuadratic,
        PSY.SalientPoleExponential,
    },
) = complex(PSY.get_R(machine), PSY.get_Xd_pp(machine))
_internal_impedance(machine::PSY.OneDOneQMachine) =
    complex(PSY.get_R(machine), (PSY.get_Xd_p(machine) + PSY.get_Xq_p(machine)) / 2)
_internal_impedance(machine::PSY.BaseMachine) =
    complex(PSY.get_R(machine), PSY.get_Xd_p(machine))
# The change of the stator flux with constant rotor fluxes gives the subtransient reactance.
_internal_impedance(machine::Union{PSY.FullMachine, PSY.SimpleFullMachine}) = complex(
    PSY.get_R(machine),
    -(
        1 / PSY.get_inv_d_fluxlink(machine)[1, 1] +
        1 / PSY.get_inv_q_fluxlink(machine)[1, 1]
    ) / 2,
)

_internal_impedance(::Any, ::Any, ::Any) = missing
# The current of a grid-following inverter follows the voltage.
_internal_impedance(
    ::Union{PSY.ActivePowerPI, PSY.ActiveRenewableControllerAB},
    ::Any,
    ::Any,
) = nothing
# A grid-forming inverter holds the capacitor voltage behind its virtual impedance.
_internal_impedance(
    ::Union{
        PSY.VirtualInertia,
        PSY.ActivePowerDroop,
        PSY.ActiveVirtualOscillator,
        PSY.ActiveGridFormingControllerA,
        PSY.ActiveGridFormingControllerB,
    },
    control::PSY.VoltageModeControl,
    filter::PSY.LCLFilter,
) = complex(
    PSY.get_rv(control) + PSY.get_rg(filter),
    PSY.get_lv(control) + PSY.get_lg(filter),
)

_model_names(device::PSY.DynamicInjection) = string(nameof(typeof(device)))
_model_names(generator::PSY.DynamicGenerator) =
    "DynamicGenerator with $(nameof(typeof(PSY.get_synchronous_machine_dynamics(generator))))"
function _model_names(inverter::PSY.DynamicInverter)
    outer = nameof(typeof(PSY.get_active_power_control(inverter)))
    inner = nameof(typeof(PSY.get_inner_control(inverter)))
    filter = nameof(typeof(PSY.get_filter(inverter)))
    return "DynamicInverter with $outer, $inner and $filter"
end

_check_impedance(impedance, _) = impedance
function _check_impedance(::Missing, device)
    @warn "$(PSY.get_name(device)), a $(_model_names(device)), has no weight in the frequency of the buses. If it holds a voltage, the frequency of the buses near it is wrong. Add a method of `PowerSimulationsDynamics._internal_impedance` for its model."
    return
end

# Speed states of a device and the inertia constant of each one, in seconds. The state `nothing`
# is the speed of the internal voltage, from `compute_frequency`.
_inertias(::PSY.DynamicInjection) = ()
_inertias(generator::PSY.DynamicGenerator) = _inertias(PSY.get_shaft(generator))
_inertias(inverter::PSY.DynamicInverter) =
    _inertias(PSY.get_active_power_control(inverter))
_inertias(::PSY.ActivePowerControl) = ()
_inertias(control::PSY.VirtualInertia) = ((:ω_oc, PSY.get_Ta(control) / 2),)
_inertias(shaft::PSY.SingleMass) = ((:ω, PSY.get_H(shaft)),)
_inertias(shaft::PSY.FiveMassShaft) = (
    (:ω, PSY.get_H(shaft)),
    (:ω_hp, PSY.get_H_hp(shaft)),
    (:ω_ip, PSY.get_H_ip(shaft)),
    (:ω_lp, PSY.get_H_lp(shaft)),
    (:ω_ex, PSY.get_H_ex(shaft)),
)

"""
Function to obtain the frequency time series of a PeriodicVariableSource out of the DAE Solution.
"""
function compute_frequency(
    res::SimulationResults,
    source::PSY.PeriodicVariableSource,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    solution = get_solution(res)
    _check_dense(solution)
    ix = get_global_index(res)[PSY.get_name(source)][:θt]
    ts, _ = _post_proc_state_series(solution, ix, dt, unique_timestamps)
    base_speed = 2 * π * PSY.get_frequency(get_system(res))
    return ts, 1.0 .+ _post_proc_derivative_series(solution, ix, ts, dt) ./ base_speed
end

"""
One speed in a mean of speeds: its device and bus, its weight on the system base, which is an
inertia or a susceptance, and the function `(dt, unique_timestamps) -> (ts, ω)` of its series.
"""
struct WeightedSpeed
    name::String
    bus_ix::Int
    weight::Float64
    get_series::Function
end

_get_bus_index(res::SimulationResults, device::PSY.StaticInjection) =
    _get_bus_index(res, PSY.get_number(PSY.get_bus(device)))

_speed_series(res::SimulationResults, device, state::Symbol, dt, unique_timestamps) =
    post_proc_state_series(res, (PSY.get_name(device), state), dt, unique_timestamps)
_speed_series(res::SimulationResults, device, ::Nothing, dt, unique_timestamps) =
    compute_frequency(res, device, dt, unique_timestamps)

function _get_inertia_speeds(res::SimulationResults)
    speeds = WeightedSpeed[]
    for unit in get_injectors_with_dynamics(get_system(res))
        device = PSY.get_dynamic_injector(unit)
        name = PSY.get_name(device)
        base_ratio = PSY.get_base_power(device) / PSY.get_base_power(get_system(res))
        for (state, H) in _inertias(device)
            series(dt, unique_t) = _speed_series(res, device, state, dt, unique_t)
            weight = H * base_ratio
            push!(speeds, WeightedSpeed(name, _get_bus_index(res, unit), weight, series))
        end
    end
    return speeds
end

function _get_voltage_speeds(res::SimulationResults)
    speeds = WeightedSpeed[]
    function add!(unit, device, series)
        z = _check_impedance(_internal_impedance(device), device)
        isnothing(z) && return
        base_ratio = PSY.get_base_power(device) / PSY.get_base_power(get_system(res))
        # The susceptance if the resistance is small. A source can be only a resistance.
        weight = abs(1 / z) * base_ratio
        name = PSY.get_name(device)
        push!(speeds, WeightedSpeed(name, _get_bus_index(res, unit), weight, series))
        return
    end
    for unit in get_injectors_with_dynamics(get_system(res))
        device = PSY.get_dynamic_injector(unit)
        add!(unit, device, (dt, unique_t) -> compute_frequency(res, device, dt, unique_t))
    end
    function constant_speed(dt, unique_t)
        ts, _ = _post_proc_state_series(get_solution(res), 1, dt, unique_t)
        return ts, ones(length(ts))
    end
    for unit in get_injection_without_dynamics(get_system(res))
        add!(unit, unit, constant_speed)
    end
    return speeds
end

"""
Susceptance `x / (r^2 + x^2)` of the series impedance between two buses, from the two Ybus entries
between them. It is without the tap angle, which has opposite signs in the two entries.
"""
function _series_susceptance(Y12::ComplexF64, Y21::ComplexF64)
    y = sqrt(Y12 * Y21)
    # The root on the side of the series admittance, which is the mean entry with a minus sign
    return real(y * conj(Y12 + Y21)) > 0.0 ? imag(y) : -imag(y)
end

# The entries between two buses, without the diagonal
_mutual_entries(Y::SparseArrays.SparseMatrixCSC{<:Complex}) =
    SparseArrays.dropzeros!(
        ComplexF64.(Y - SparseArrays.spdiagm(LinearAlgebra.diag(Y))),
    )

function _series_susceptances(Y::SparseArrays.SparseMatrixCSC{ComplexF64})
    rows, cols, _ = SparseArrays.findnz(Y)
    values = [_series_susceptance(Y[i, j], Y[j, i]) for (i, j) in zip(rows, cols)]
    return SparseArrays.dropzeros!(SparseArrays.sparse(rows, cols, values, size(Y)...))
end

"""
Network and units during a simulation, for the means of speeds.
"""
mutable struct ConnectedNetwork
    # Ybus entries between each two buses. Those of parallel branches add up, also with phase shifts
    entries::SparseArrays.SparseMatrixCSC{ComplexF64, Int}
    # Their values before the changes of branches, which give the size of the rounding errors
    initial::SparseArrays.SparseMatrixCSC{ComplexF64, Int}
    # The two entries of each changed branch
    changed::Dict{PSY.ACBranch, NTuple{2, ComplexF64}}
    # The changes of static branches up to now
    changes::Vector{Perturbation}
    tripped::Set{String}
end

function ConnectedNetwork(res::SimulationResults)
    ybus = PNM.Ybus(get_system(res); include_constant_impedance_loads = false)
    network = _mutual_entries(ybus.data)
    return ConnectedNetwork(
        network,
        copy(network),
        Dict{PSY.ACBranch, NTuple{2, ComplexF64}}(),
        Perturbation[],
        Set{String}(),
    )
end

Base.copy(x::ConnectedNetwork) = ConnectedNetwork(
    copy(x.entries),
    x.initial,
    copy(x.changed),
    copy(x.changes),
    copy(x.tripped),
)

_mutual_entries((_, Y12, Y21, _)::NTuple{4, ComplexF64}) = (Y12, Y21)

# With the data of the `System`
_get_mutual_entries(res::SimulationResults, branch::PSY.ACBranch) =
    _mutual_entries(_series_entries(branch, get_network_reduction_data(res)))

function _add_branch!(
    Y,
    res::SimulationResults,
    branch::PSY.ACBranch,
    (Y12, Y21)::NTuple{2, ComplexF64},
)
    arc = PSY.get_arc(branch)
    from = _get_bus_index(res, PSY.get_number(PSY.get_from(arc)))
    to = _get_bus_index(res, PSY.get_number(PSY.get_to(arc)))
    Y[from, to] += Y12
    Y[to, from] += Y21
    return from, to
end

function _set_branch!(
    network::ConnectedNetwork,
    res::SimulationResults,
    branch::PSY.ACBranch,
    entries::NTuple{2, ComplexF64},
)
    Y = network.entries
    present = get(() -> _get_mutual_entries(res, branch), network.changed, branch)
    from, to = _add_branch!(Y, res, branch, entries .- present)
    network.changed[branch] = entries
    # The Ybus has single precision.
    if abs(Y[from, to]) <= 4 * eps(Float32) * abs(network.initial[from, to])
        Y[from, to] = Y[to, from] = 0.0
    end
    SparseArrays.dropzeros!(Y)
    return
end

# Whether a change affects the network or the units. Shunts and references have no effect.
_changes_network(::Perturbation) = false
_changes_network(
    ::Union{GeneratorTrip, BranchTrip, BranchImpedanceChange, NetworkSwitch},
) = true

function _change_network!(
    network::ConnectedNetwork,
    ::SimulationResults,
    pert::GeneratorTrip,
)
    push!(network.tripped, PSY.get_name(pert.device))
    return
end

function _change_network!(
    network::ConnectedNetwork,
    res::SimulationResults,
    pert::Union{BranchTrip, BranchImpedanceChange},
)
    branch = PSY.get_component(pert.branch_type, get_system(res), pert.branch_name)
    args = (
        network.changes,
        get_system(res),
        _get_dynamic_branches(res),
        get_bus_lookup(res),
        get_network_reduction_data(res),
    )
    get!(network.changed, branch) do
        return _mutual_entries(_get_present_entries(branch, args...))
    end
    entries = _mutual_entries(_get_new_entries(branch, pert, args...))
    push!(network.changes, pert)
    return _set_branch!(network, res, branch, entries)
end

_get_dynamic_branches(res::SimulationResults) = [
    _get_ac_branch(res, name) for
    (name, states) in get_global_index(res) if haskey(states, :Il_R)
]

function _change_network!(
    network::ConnectedNetwork,
    res::SimulationResults,
    pert::NetworkSwitch,
)
    n = size(pert.ybus_rectangular, 1) ÷ 2
    Y = pert.ybus_rectangular
    # The matrix holds the transpose. See `transform_ybus_to_rectangular`.
    entries = _mutual_entries(
        SparseArrays.sparse(
            transpose(complex.(Y[1:n, 1:n], Y[1:n, (n + 1):(2 * n)])),
        ),
    )
    dynamic_branches = _get_dynamic_branches(res)
    # A plain matrix has only the static branches, and the switch keeps the dynamic ones.
    if isnothing(pert.network)
        for branch in dynamic_branches
            _add_branch!(entries, res, branch, _get_mutual_entries(res, branch))
        end
    end
    network.entries, network.initial = entries, copy(entries)
    opened = filter(p -> first(p) in dynamic_branches, network.changed)
    empty!(network.changed)
    push!(network.changes, pert)
    foreach(p -> _set_branch!(network, res, first(p), last(p)), opened)
    return
end

"""
The network at the start and after each change of a branch or a unit, with the time of the change.
"""
function _get_networks(res::SimulationResults)
    network = ConnectedNetwork(res)
    networks = [(-Inf, copy(network))]
    changes = filter(change -> _changes_network(last(change)), get_changes(res))
    for (time, change) in sort!(changes; by = first)
        _change_network!(network, res, change)
        push!(networks, (time, copy(network)))
    end
    return networks
end

"""
Indices of the buses with a path of branches to the bus `bus_ix`.
"""
function _get_island(Y::SparseArrays.SparseMatrixCSC, bus_ix::Int)
    island, is_new = [bus_ix], trues(size(Y, 1))
    is_new[bus_ix] = false
    for bus in island, k in SparseArrays.nzrange(Y, bus)
        other = SparseArrays.rowvals(Y)[k]
        is_new[other] && push!(island, other)
        is_new[other] = false
    end
    return sort!(island)
end

# Weights of the speeds in the center of inertia, of the system or of the island of a bus
_get_inertia_weights(::ConnectedNetwork, weights, buses, ::Nothing) =
    weights ./ sum(weights)
function _get_inertia_weights(network::ConnectedNetwork, weights, buses, bus_ix::Int)
    in_island = in.(buses, Ref(_get_island(network.entries, bus_ix)))
    return _get_inertia_weights(network, weights .* in_island, buses, nothing)
end

"""
Row of the bus `bus_ix` in the matrix `D` of the frequency divider: the weights of the speeds, which
add up to one. They are not a number for a bus without a path to one of the speeds.
"""
function _get_divider_weights(network::ConnectedNetwork, weights, buses, bus_ix::Int)
    susceptances = _series_susceptances(network.entries)
    island = _get_island(susceptances, bus_ix)
    row = zeros(size(susceptances, 1))
    in_island = findall(in(island), buses)
    all(iszero, weights[in_island]) && return fill(NaN, length(weights))
    b = susceptances[island, island]
    diagonal = vec(sum(b; dims = 2))
    for k in in_island
        diagonal[searchsortedfirst(island, buses[k])] += weights[k]
    end
    unit = Float64.(island .== bus_ix)
    row[island] = (SparseArrays.spdiagm(diagonal) - b) \ unit
    return row[buses] .* weights
end

"""
Function `(dt, unique_timestamps) -> (ts, ω)` of the mean of `speeds`. `get_weights` gives their
weights in the mean for each network of the simulation. A mean without speeds is not a number.
"""
function _get_mean_speed(
    get_weights::Function,
    res::SimulationResults,
    speeds::Vector{WeightedSpeed},
    bus_ix::Union{Nothing, Int},
)
    buses = [speed.bus_ix for speed in speeds]
    weights = map(_get_networks(res)) do (time, network)
        connected = [
            speed.name in network.tripped ? 0.0 : speed.weight for speed in speeds
        ]
        return time, get_weights(network, connected, buses, bus_ix)
    end
    return function (dt, unique_timestamps)
        ts, _ = _post_proc_state_series(get_solution(res), 1, dt, unique_timestamps)
        starts = [_first_index_after(ts, time) for (time, _) in weights]
        ω = fill(isempty(speeds) ? NaN : 0.0, length(ts))
        for (k, speed) in enumerate(speeds)
            all(w -> iszero(last(w)[k]), weights) && continue
            series = last(speed.get_series(dt, unique_timestamps))
            for (i, (_, w)) in enumerate(weights)
                # The speed of a tripped unit can be infinite.
                iszero(w[k]) && continue
                range = starts[i]:(get(starts, i + 1, length(ts) + 1) - 1)
                ω[range] .+= w[k] .* view(series, range)
            end
        end
        return ts, ω
    end
end

_get_center_of_inertia_speed(res::SimulationResults, bus_ix) =
    _get_mean_speed(_get_inertia_weights, res, _get_inertia_speeds(res), bus_ix)

"""
Function `(dt, unique_timestamps) -> (ts, ω)` of the frequency of a bus from the angle of its voltage.
"""
function _get_angle_speed(res::SimulationResults, bus_ix::Int)
    solution, n_buses = get_solution(res), get_bus_count(res)
    base_speed = 2 * π * PSY.get_frequency(get_system(res))
    function get_angles(dt, unique_t)
        ts, V_R, V_I = post_proc_voltage_series(solution, bus_ix, n_buses, dt, unique_t)
        θ = atan.(V_I, V_R)
        return ts, cumsum([first(θ); rem2pi.(diff(θ), RoundNearest)])
    end
    return function (dt, unique_timestamps)
        ts, slope = _rate_of_change_series(get_angles, res, dt, unique_timestamps)
        ω_sys = _system_frequency_series(res, dt, unique_timestamps)
        return ts, ω_sys .+ slope ./ base_speed
    end
end

"""
Times of the changes of the network, and whether the bus `bus_ix` has a path to a unit that can give
it a voltage after each.
"""
function _get_source_changes(res::SimulationResults, bus_ix::Int)
    units = filter(get_injectors_with_dynamics(get_system(res))) do unit
        return _get_island_role(PSY.get_dynamic_injector(unit)) != NEEDS_SOURCE
    end
    return map(_get_networks(res)) do (time, network)
        island = _get_island(network.entries, bus_ix)
        has_source = any(units) do unit
            return _get_bus_index(res, unit) in island &&
                   !(PSY.get_name(unit) in network.tripped)
        end
        return time, has_source
    end
end

"""
Function `(dt, unique_timestamps) -> (ts, ω)` of the frequency of a bus: the mean of the speeds, or the
frequency of the voltage angle while the bus has a source and no path to a speed.
"""
function _get_bus_speed(res::SimulationResults, bus_ix::Int)
    mean_speed =
        _get_mean_speed(_get_divider_weights, res, _get_voltage_speeds(res), bus_ix)
    angle_speed = _get_angle_speed(res, bus_ix)
    source_changes = _get_source_changes(res, bus_ix)
    return function (dt, unique_timestamps)
        ts, ω = mean_speed(dt, unique_timestamps)
        has_source = falses(length(ts))
        for (time, is_connected) in source_changes
            has_source[_first_index_after(ts, time):end] .= is_connected
        end
        from_angle = isnan.(ω) .& has_source
        any(from_angle) || return ts, ω
        if get_solution(res).dense
            ω[from_angle] = last(angle_speed(dt, unique_timestamps))[from_angle]
        else
            number = _get_first_numbers(get_bus_lookup(res))[bus_ix]
            @warn "The frequency of the bus $number is `NaN` at $(count(from_angle)) times, because no unit of its island has a speed. The angle of the voltage gives it with all the steps of the solver: run `execute!` without `saveat`, `dense` and `save_everystep`."
        end
        return ts, ω
    end
end

"""
Rate of change of the series `f`, a function `(dt, unique_timestamps) -> (ts, ω)`, between two
times that are never on different sides of an event.
"""
function _rate_of_change_series(f::Function, res::SimulationResults, dt, unique_timestamps)
    solution = get_solution(res)
    _check_dense(solution)
    ts, _ = _post_proc_state_series(solution, 1, dt, unique_timestamps)
    t = solution.t
    # The solver stores the time of an event twice.
    breaks = [prevfloat(t[1]); t[findall(iszero, diff(t))]; t[end]]
    is_after(k) = isnothing(dt) && k > 1 && ts[k] == ts[k - 1] < t[end]
    times = [is_after(k) ? nextfloat(ts[k]) : ts[k] for k in eachindex(ts)]
    # The sum changes a start of -0.0, which sorts before 0.0.
    starts = nextfloat.(breaks[searchsortedfirst.(Ref(breaks), times) .- 1]) .+ 0.0
    ends = breaks[searchsortedfirst.(Ref(breaks), times)]
    first_times = max.(times .- FREQUENCY_DIFFERENCE_STEP, starts)
    last_times = min.(times .+ FREQUENCY_DIFFERENCE_STEP, ends)
    grid = sort!(unique([first_times; last_times]))
    ω = last(f(grid, true))
    at(time) = ω[searchsortedfirst(grid, time)]
    return ts, (at.(last_times) .- at.(first_times)) ./ (last_times .- first_times)
end

"""
Set the values of `series` to `NaN` where the voltage of the bus is too low for a frequency.
"""
function _block_low_voltage!(series, res::SimulationResults, bus_number, dt, unique_t)
    _, V = get_voltage_magnitude_series(res, bus_number; dt, unique_timestamps = unique_t)
    series[V .< FREQUENCY_BLOCKING_VOLTAGE] .= NaN
    return series
end

"""
    get_frequency_series(
        res::SimulationResults,
        bus_number::Int;
        dt = nothing,
        unique_timestamps = true,
    )

Times and frequency of a bus, in per unit, with the frequency divider of Milano and Ortega.
It is a mean of the speeds of the machines, the grid-forming inverters and the sources, with
weights from the reactances between them and the bus. See [Frequency of a Bus](@ref) for the
equations and the devices.

It is not the exact derivative of the voltage angle. In a 9-bus system the largest error was 0.008 Hz
later than 0.1 s after an event, and 0.06 Hz before that, or 1.8 Hz with a dynamic line. With two
machines 60 degrees apart, it was 0.06 Hz and 0.4 Hz. See [Error of the formula](@ref).

While the island of the bus has only grid-following inverters, which have no speed, the frequency
is that of the voltage angle. This needs all the steps of the solver: with `saveat` in
[`execute!`](@ref) the value is `NaN` there, with a warning.

The value is `NaN` while the voltage of the bus is below 0.3 per unit, and while the bus has no path
to a source. At a change of the network the value can jump. The default gives the
value before the event, and `unique_timestamps = false` also gives the one after it.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Bus number identifier
"""
function get_frequency_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
)
    dt = _sample_times(dt)
    ts, ω = _get_bus_speed(res, _get_bus_index(res, bus_number))(dt, unique_timestamps)
    return ts, _block_low_voltage!(ω, res, bus_number, dt, unique_timestamps)
end

"""
    get_rocof_series(
        res::SimulationResults,
        bus_number::Int;
        dt = nothing,
        unique_timestamps = true,
    )

Times and rate of change of the frequency of a bus, in per unit per second. Multiply by the nominal
frequency to get Hz/s. It is the slope of the series of [`get_frequency_series`](@ref), and it is
`NaN` at the same times.

Do not use this rate in the first 0.1 s after an event, or where machines of one island are far apart
in angle. In a 9-bus system the error in the first 0.1 s was larger than the largest rate of the
voltage angle: 3.4 Hz/s of 3.1 Hz/s. Later it was 20 % of that rate, and 40 % with two machines 60
degrees apart. See [Error of the formula](@ref).

A slope never uses points on the two sides of an event, so a jump of the frequency gives no peak.
The solution must have all its steps, so do not use `saveat` in [`execute!`](@ref).

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Bus number identifier
"""
function get_rocof_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
)
    dt = _sample_times(dt)
    speed = _get_bus_speed(res, _get_bus_index(res, bus_number))
    ts, rate = _rate_of_change_series(speed, res, dt, unique_timestamps)
    return ts, _block_low_voltage!(rate, res, bus_number, dt, unique_timestamps)
end

"""
    get_coi_frequency_series(res::SimulationResults; dt = nothing, unique_timestamps = true)
    get_coi_frequency_series(
        res::SimulationResults,
        bus_number::Int;
        dt = nothing,
        unique_timestamps = true,
    )

Times and frequency of the center of inertia, in per unit: the mean of the speeds with the weights
`H * S`, the inertia constant times the base power. The machines and the inverters with
`VirtualInertia` count. A unit leaves the mean when it trips. See
[Frequency of the Center of Inertia](@ref).

The first method uses all the units of the system. With `bus_number`, only the units with a path of
branches to that bus count, so each island has its own frequency. The value is `NaN` while no such
unit is connected, also in a system that never had one.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Number of a bus of the island
"""
get_coi_frequency_series(res::SimulationResults; dt = nothing, unique_timestamps = true) =
    _get_center_of_inertia_speed(res, nothing)(_sample_times(dt), unique_timestamps)
get_coi_frequency_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
) = _get_center_of_inertia_speed(res, _get_bus_index(res, bus_number))(
    _sample_times(dt),
    unique_timestamps,
)

"""
    get_coi_rocof_series(res::SimulationResults; dt = nothing, unique_timestamps = true)
    get_coi_rocof_series(
        res::SimulationResults,
        bus_number::Int;
        dt = nothing,
        unique_timestamps = true,
    )

Times and rate of change of the frequency of the center of inertia, in per unit per second, with the
units of [`get_coi_frequency_series`](@ref). As in [`get_rocof_series`](@ref), a slope never crosses
an event, and the solution must have all its steps.

# Arguments

- `res::SimulationResults` : Simulation Results object that contains the solution
- `bus_number::Int` : Number of a bus of the island
"""
get_coi_rocof_series(res::SimulationResults; dt = nothing, unique_timestamps = true) =
    _rate_of_change_series(
        _get_center_of_inertia_speed(res, nothing),
        res,
        _sample_times(dt),
        unique_timestamps,
    )
get_coi_rocof_series(
    res::SimulationResults,
    bus_number::Int;
    dt = nothing,
    unique_timestamps = true,
) = _rate_of_change_series(
    _get_center_of_inertia_speed(res, _get_bus_index(res, bus_number)),
    res,
    _sample_times(dt),
    unique_timestamps,
)

# The current of the battery follows the voltage.
_internal_impedance(::PSY.ActiveOuterBESSController, ::Any, ::Any) = nothing

# The current of the inverter follows the voltage.
_internal_impedance(::PSY.ActiveRenewableControllerAD, ::Any, ::Any) = nothing

# These controls hold the internal voltage behind the filter.
_internal_impedance(
    ::Union{PSY.ActiveGridFormingControllerA, PSY.ActiveGridFormingControllerB},
    ::Union{PSY.GridFormingVoltageControllerA, PSY.GridFormingVoltageControllerB},
    filter::PSY.RLFilter,
) = _source_impedance(filter)

_inertias(control::PSY.ActiveGridFormingControllerB) = ((:ω_oc, PSY.get_H(control)),)
# At the active current limit, `ω_oc` is not the speed of the internal voltage.
_inertias(device::REGFMB1Inverter) =
    ((nothing, PSY.get_H(PSY.get_active_power_control(device))),)

# Speed of the internal voltage. It is the virtual speed `ω_oc` while the angle is free, and the
# speed of the PLL plus that of the limit while the active current limit holds the angle.
function compute_frequency(
    res::SimulationResults,
    device::REGFMB1Inverter,
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(device)
    inner, pll = PSY.get_inner_control(device), PSY.get_reference_frame_rotation(device)
    _, V_R, V_I, _, _ =
        post_proc_voltage_current_series(res, name, dt, unique_timestamps)
    ts, x_active = _states_series(
        res,
        name,
        PSY.get_active_power_control(device),
        dt,
        unique_timestamps,
    )
    _, x_inner = _states_series(res, name, inner, dt, unique_timestamps)
    _, x_pll = _states_series(res, name, pll, dt, unique_timestamps)
    ω0, X = 2 * π * PSY.get_frequency(get_system(res)), _reactance(device)
    ω = map(
        x_active,
        x_inner,
        x_pll,
        V_R,
        V_I,
    ) do (θ_oc, ω_oc), states, (ε_pll, θ_pll), V_r, V_i
        V = complex(V_r, V_i)
        is_frozen = abs(V) < PSY.get_V_frz(pll)
        Δω_pll, _ = _pll_deviation(pll, ε_pll, θ_pll, V, is_frozen)
        dδ_dt = ω0 * (ω_oc - 1.0 - Δω_pll)
        _, dδ_dt, _ = _limited_angle(inner, X, states, θ_oc - θ_pll, dδ_dt)
        return 1.0 + (is_frozen ? 0.0 : Δω_pll) + dδ_dt / ω0
    end
    return ts, ω
end
