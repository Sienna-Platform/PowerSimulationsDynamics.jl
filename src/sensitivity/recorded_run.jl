# The equations of a finished run, `M dx/dt = f(x, t)`, between each two of its events

"""
The equations between two events. Both types of simulation model give the same ones. `x_start` is the
state after the event at the start, and `x_stop` the one before the event at the end.
"""
struct Phase{F, J}
    start::Float64
    stop::Float64
    x_start::Vector{Float64}
    x_stop::Vector{Float64}
    inputs::SimulationInputs
    f!::F
    jacobian!::J
    causes::EventCauses
    # Variables that the event at the start set to a constant
    resets::Vector{Int}
    # Set points and terms of a load that a perturbation set, by type, name and signal
    set_values::Set{Tuple{DataType, String, Symbol}}
end

function _make_phase(
    inputs::SimulationInputs,
    x_start::Vector{Float64},
    start::Float64,
    stop::Float64;
    x_stop = x_start,
    causes = EventCauses(),
    resets = Int[],
    set_values = Set{Tuple{DataType, String, Symbol}}(),
)
    model = MassMatrixModel(inputs, x_start, SimCache)
    jacobian = JacobianFunctionWrapper(
        MassMatrixModel(inputs, x_start, JacobianCache),
        x_start,
    )
    f!(f, x, t) = model(f, x, inputs, t)
    return Phase(
        start,
        stop,
        x_start,
        x_stop,
        inputs,
        f!,
        jacobian,
        causes,
        resets,
        set_values,
    )
end

_throw_no_sensitivity(problem::String) =
    throw(IS.ConflictingInputsError("The simulation has no sensitivities: $problem."))

_check_recordable(::Perturbation) = nothing
_check_recordable(event::StateEvent) =
    applicable(event.action, 0.0) || _throw_no_sensitivity(
        "the action of a StateEvent uses the state. Use an action of the time only, `t -> ...`",
    )

const UNRECORDED_KWARGS = (
    :callback, :saveat, :save_everystep, :dense, :save_idxs, :save_on, :save_start,
    :save_end, :calck,
)

"""
Run the simulation and return its phases and its solution, which gives the state at each time.
"""
function _record_run(sim::Simulation, solver; kwargs...)
    for name in UNRECORDED_KWARGS
        haskey(kwargs, name) && throw(
            IS.ConflictingInputsError(
                "The sensitivities do not accept the option `$name` of the solver.",
            ),
        )
    end
    isempty(get_simulation_inputs(sim).delays) ||
        _throw_no_sensitivity("a device has a delay")
    sim.initialize_simulation ||
        _throw_no_sensitivity("it starts from the states that the user gives")
    foreach(_check_recordable, sim.perturbations)
    recorder = RunRecorder()
    sim.recorder = recorder
    try
        execute!(sim, solver; kwargs...)
    finally
        sim.recorder = nothing
    end
    sim.status == SIMULATION_FINALIZED || error(
        "The simulation failed, so it has no sensitivities. See $(joinpath(sim.simulation_folder, SIMULATION_LOG_FILENAME)).",
    )
    loss = get_loss_of_synchronism(sim.results)
    isnothing(loss) || _throw_no_sensitivity(
        "it stopped at $(loss.time) s, because $(join(loss.units, " and ")) lost synchronism",
    )
    isempty(recorder.problems) || _throw_no_sensitivity(first(recorder.problems))
    solution = sim.results.solution
    return _make_phases(sim, recorder.phases, solution), solution
end

function _make_phases(sim::Simulation, recorded::Vector{RecordedPhase}, solution)
    isempty(first(recorded).perturbations) ||
        _throw_no_sensitivity("a perturbation is at its start")
    stops = [[phase.first_event for phase in recorded[2:end]]; last(solution.t)]
    set_values = Set{Tuple{DataType, String, Symbol}}()
    phases = Phase[]
    for (phase, stop) in zip(recorded, stops)
        inputs = phase.inputs
        _check_held_values(inputs, phase.start)
        foreach(pert -> _add_set_value!(set_values, pert), phase.perturbations)
        x_start = solution(phase.start; continuity = :right)
        resets = isempty(phases) ? Int[] : _find_resets(last(phases), phase, x_start)
        push!(
            phases,
            _make_phase(
                inputs,
                x_start,
                phase.start,
                stop;
                x_stop = solution(stop; continuity = :left),
                causes = phase.causes,
                resets,
                set_values = copy(set_values),
            ),
        )
    end
    return phases
end

_add_set_value!(set_values, ::Perturbation) = nothing
_add_set_value!(
    set_values,
    (; device, signal)::Union{ControlReferenceChange, SourceBusVoltageChange},
) =
    push!(set_values, (typeof(device), PSY.get_name(device), signal))
_add_set_value!(set_values, (; device, signal)::LoadChange) =
    push!(set_values, (_load_key(device)..., _get_load_signals(device)[signal]))

# A block that holds a value of the state at an event needs the sensitivity of this value.
_holds_state(component, sides) = false
_holds_state(::PSY.DynamicInjection, (is_held, _, _)) = is_held
_holds_state(control::PSY.RECurrentControlB, sides) =
    sides.is_dip && !PSY.get_Q_Flag(control)
# This check also refuses each run with a hold of `T_hld` or `T_hld2`. Without it, their timers need
# the sign of `T_hld`, and one cause each if they end together.
_holds_state(::PSY.RECurrentControlD, logic) =
    any(!iszero, (logic.Iq_bl, logic.Ip_cmd, logic.Ip_max, logic.I_icv, logic.P_ord))

function _check_held_values(inputs::SimulationInputs, t)
    for (wrapper, component) in _get_switched_blocks(inputs)
        _holds_state(component, _get_sides(wrapper, component)) && _throw_no_sensitivity(
            "at $t s, the $(nameof(typeof(component))) of $(PSY.get_name(wrapper)) holds a value of the state",
        )
    end
    any(!iszero ∘ last, get_network_islands(inputs).held) &&
        _throw_no_sensitivity("at $t s, an island without a source holds states")
    return
end

_get_state_change(::SimulationInputs, ::Perturbation) = nothing
_get_state_change(inputs::SimulationInputs, pert::PerturbState) =
    (_get_state_index(inputs, pert.state), pert.is_absolute)

# A differential state that an event moves in another way than `PerturbState` or a trip
const MAX_STATE_JUMP = 1e-9

"""
Variables that the event at the start of a phase set to a constant: the states of the units that
tripped, those of a new island without a source, and those of an absolute `PerturbState`.
"""
function _find_resets(before::Phase, (; start, inputs, perturbations), x::Vector{Float64})
    resets = first.(get_network_islands(inputs).held)
    old_wrappers = get_dynamic_injectors(before.inputs)
    for (old, new) in zip(old_wrappers, get_dynamic_injectors(inputs))
        get_connection_status(old) == get_connection_status(new) ||
            append!(resets, get_ix_range(new))
    end
    shifts = Int[]
    for change in filter(!isnothing, _get_state_change.(Ref(inputs), perturbations))
        push!(last(change) ? resets : shifts, first(change))
    end
    jumps = findall(get_DAE_vector(inputs) .& (abs.(x .- before.x_stop) .> MAX_STATE_JUMP))
    others = setdiff(jumps, resets, shifts)
    isempty(others) || _throw_no_sensitivity(
        "the event at $start s moves $(_describe_equation(inputs, first(others)))",
    )
    return resets
end
