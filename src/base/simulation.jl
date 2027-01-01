# Name, type and state indexes of each part of the model, to check the given states in a new build
const StateLayout = Tuple{String, DataType, Base.ImmutableDict{Symbol, Int}}

# Options that select the dynamic branches. Each build uses them, because the System can change.
const DynamicBranchOptions =
    @NamedTuple{names::Vector{String}, all_lines::Bool, all_branches::Bool}

_read_dynamic_branch_options(kwargs) = DynamicBranchOptions((
    copy(get(kwargs, :dynamic_branches, String[])),
    get(kwargs, :all_lines_dynamic, false),
    get(kwargs, :all_branches_dynamic, false),
))

mutable struct Simulation{T <: SimulationModel}
    status::BUILD_STATUS
    problem::Union{Nothing, SciMLBase.AbstractDEProblem}
    tspan::NTuple{2, Float64}
    sys::PSY.System
    perturbations::Vector{<:Perturbation}
    initial_conditions::Vector{Float64}
    initialize_simulation::Bool
    state_layout::Vector{StateLayout}
    x0_init::Vector{Float64}
    initialized::Bool
    tstops::Vector{Float64}
    callbacks::Vector
    simulation_folder::String
    inputs::Union{Nothing, SimulationInputs}
    results::Union{Nothing, SimulationResults}
    console_level::Base.CoreLogging.LogLevel
    file_level::Base.CoreLogging.LogLevel
    multimachine::Bool
    frequency_reference::FrequencyReference
    power_flow::Union{Nothing, PF.PowerFlowData, String}
    use_constant_power_loads_in_pf::Bool
    dynamic_branches::DynamicBranchOptions
    sparse_jacobian::Bool
    event_queue::EventQueue
    # At the end of the last finished run
    final_states::Vector{Float64}
    recorder::Union{Nothing, RunRecorder}
end

get_system(sim::Simulation) = sim.sys
get_simulation_inputs(sim::Simulation) = sim.inputs
get_initial_conditions(sim::Simulation) = sim.x0_init
get_tspan(sim::Simulation) = sim.tspan

function Simulation(
    ::Type{T},
    sys::PSY.System;
    tspan,
    initial_conditions,
    initialize_simulation,
    perturbations,
    simulation_folder,
    console_level,
    file_level,
    frequency_reference,
    power_flow,
    use_constant_power_loads_in_pf,
    dynamic_branches,
    sparse_jacobian,
) where {T <: SimulationModel}
    _check_power_flow(power_flow)
    _check_loads_in_pf(sys, use_constant_power_loads_in_pf)
    _check_dynamic_models(sys)
    _check_sources(sys)
    # An option that does not fit the System throws here, before the build.
    get_dynamic_branches(sys, dynamic_branches...)
    return Simulation{T}(
        BUILD_INCOMPLETE,
        nothing,
        tspan,
        sys,
        perturbations,
        copy(initial_conditions),
        initialize_simulation,
        StateLayout[],
        copy(initial_conditions),
        !initialize_simulation,
        Vector{Float64}(),
        Vector{SciMLBase.AbstractDiscreteCallback}(),
        simulation_folder,
        nothing,
        nothing,
        console_level,
        file_level,
        false,
        frequency_reference,
        power_flow,
        use_constant_power_loads_in_pf,
        dynamic_branches,
        sparse_jacobian,
        EventQueue(),
        Float64[],
        nothing,
    )
end

function Simulation!(
    ::Type{T},
    system::PSY.System,
    simulation_folder::String,
    tspan::NTuple{2, Float64},
    perturbation::Perturbation;
    kwargs...,
) where {T <: SimulationModel}
    return Simulation!(T, system, simulation_folder, tspan, [perturbation]; kwargs...)
end

function Simulation(
    ::Type{T},
    system::PSY.System,
    simulation_folder::String,
    tspan::NTuple{2, Float64},
    perturbation::Perturbation;
    kwargs...,
) where {T <: SimulationModel}
    return Simulation(T, system, simulation_folder, tspan, [perturbation]; kwargs...)
end

"""
    function Simulation!
        ::SimulationModel
        system::[`PowerSystems.System`](@extref)
        simulation_folder::String
        tspan::NTuple{2, Float64},
        perturbations::Vector{<:Perturbation} = Vector{Perturbation}();
        kwargs...,
    end

Builds the simulation object and conducts the indexing process.

`Simulation!` works on `system` itself. It writes the set points of the initial equilibrium in the components, so a later simulation can start with `initialize_simulation = false`. Each new initialization replaces them, so they have no effect on it. All other data stays as it is, and [`Simulation`](@ref) does not change `system` at all. The set points are:

- `P_ref`, `Q_ref`, `V_ref` and `Pfa_ref` of the controls, `Vf` of an `AVRFixed` and `eq_p` of a `BaseMachine`
- `P_mw_set` of a `GGOV3`
- `torque_ref` and `B_shunt` of an induction machine
- the internal voltage and angle of a `Source`, and their bias in a `PeriodicVariableSource`
- `hysteresis_binary_logic` of a `PSS2C`, which also changes during the simulation
- the `Ke` of an `IEEET1`, `ESDC1A` or `ESDC2A` that has `Ke = 0`, and the `I_lr` of an `ST6B` whose field current limiter acts at the start, in the `ext` of the exciter. The parameters `Ke` and `I_lr` keep their data

# Arguments:
- `::SimulationModel` : Type of Simulation Model. [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref).
- `system`: [`PowerSystems.System`](@extref) — power system data
- `simulation_folder::String` : Folder directory
- `tspan::NTuple{2, Float64}` : Time span for simulation
- `perturbations::Vector{<:Perturbation}` : Vector of Perturbations for the Simulation. Default: No Perturbations
- `initialize_simulation::Bool` : Default `true`. Runs the initialization routine. If false, the simulation starts from `initial_conditions` and does not calculate the set points of the devices: `P_ref` and `V_ref` are the values in the components of the system, and `Q_ref` comes from the operating point. A `CSVGN1` gets its `V_ref` from the operating point, and so does an `AggregateDistributedGenerationA` if its `V_ref` is zero, or outside its dead band at the start. A `DynamicExponentialLoad` gets all its references from the operating point.
- `initial_conditions::Vector{Float64}` : Allows the user to pass a vector with the initial condition values desired in the simulation. If initialize_simulation = true, these values are used as a first guess and overwritten.
- `power_flow` : Default `nothing`. Gives the operating point to initialize from. There are three options available:
    - `nothing` solves an AC power flow of the system, with KLU as the linear solver.
    - A solved `PowerFlows.PowerFlowData` of the system is used without a new solve, and keeps its own linear solver. On macOS the default solver of PowerFlows does not always repeat its last bit; `PowerFlows.SolutionParameters(; linear_solver = "KLU")` does. The simulation starts from its first time step. The build fails if its voltages do not satisfy the network equations of the simulation, because the data then belongs to another system. The power flow must have the loads as `use_constant_power_loads_in_pf` gives them. By default, data with loads that depend on the voltage is solved again at constant power, with a warning. With `false`, data with these loads at constant power gives an error.
    - The path of a power flow outputs artifact, for example from `PowerFlows.write_outputs`, solves an AC power flow from the values in the artifact.
- `use_constant_power_loads_in_pf::Bool` : Default `true`. Sets how the power flow holds the loads that depend on the voltage. See [Loads in the power flow](@ref).
    - `true` holds them at constant power, with a warning. The dynamics use the model of each load, with its rated power at the solved voltage.
    - `false` uses the model of each load, with its rated power at 1.0 per unit, in the power flow and in the dynamics. The build fails if PowerFlows has no such model: it supports only the exponents 0, 1 and 2 of an `ExponentialLoad`, and it has no model of an induction machine.
- `frequency_reference` : Default [`ReferenceBus`](@ref). Determines which frequency model is used for the network. There are three options:
    - [`ConstantFrequency`](@ref) assumes that the network frequency is 1.0 per unit at all times.
    - [`ReferenceBus`](@ref) will use the frequency state of a Dynamic Generator (rotor speed) or Dynamic Inverter (virtual speed) connected to the Reference Bus (defined in the Power Flow data) as the network frequency. If multiple devices are connected to such bus, the device with larger base power will be used as a reference. If the system has a voltage source at any bus, then a [`ConstantFrequency`](@ref) model will be used.
    - [`CenterOfInertia`](@ref) uses the mean of the speeds of the units, with their inertia as the weight. It is the fastest one if the unit at the Reference Bus can trip. With a voltage source at any bus, or without a unit with inertia, a [`ConstantFrequency`](@ref) model will be used.
- `dynamic_branches::Vector{String}` : Default empty. Names of the lines and two-winding transformers that the simulation models with differential equations instead of the admittance matrix. See [Dynamic Branches](@ref). The `System` does not change.
- `all_lines_dynamic::Bool` : Default `false`. Adds all available lines to `dynamic_branches`.
- `all_branches_dynamic::Bool` : Default `false`. Adds all available AC branches to `dynamic_branches`. It gives an error if one of them has no dynamic model.
- `sparse_jacobian::Bool` : Default `true` for a [`ResidualModel`](@ref) and `false` for a [`MassMatrixModel`](@ref). Selects a sparse or a dense matrix for the Jacobian. The results are the same, and a large system is faster with a sparse one: see [Large Systems](@ref).
- `system_to_file::Bool` : Default `false`. Serializes the initialized system
- `console_level::Logging` : Default `Logging.Warn`. Sets the level of logging output to the console. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`. With `Logging.Error` the simulation prints only errors, for example in many parallel runs.
- `file_level::Logging` : Default `Logging.Info`. Sets the level of logging output to file. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`
- `disable_timer_outputs::Bool` : Default `false`. Allows the user to display timer information about the construction and initilization of the Simulation.
"""
function Simulation!(
    ::Type{T},
    system::PSY.System,
    simulation_folder::String,
    tspan::NTuple{2, Float64},
    perturbations::Vector{<:Perturbation} = Vector{Perturbation}();
    kwargs...,
) where {T <: SimulationModel}
    sim = _make_simulation(T, system, simulation_folder, tspan, perturbations; kwargs...)
    build!(sim; kwargs...)
    if get(kwargs, :system_to_file, false)
        _write_system(sim, system, "initialized_system.json"; kwargs...)
    end
    return sim
end

# The simulation before its build
function _make_simulation(
    ::Type{T},
    system::PSY.System,
    simulation_folder::String,
    tspan::NTuple{2, Float64},
    perturbations::Vector{<:Perturbation} = Vector{Perturbation}();
    kwargs...,
) where {T <: SimulationModel}
    return Simulation(
        T,
        system;
        tspan = tspan,
        initial_conditions = get(kwargs, :initial_conditions, Vector{Float64}()),
        initialize_simulation = get(kwargs, :initialize_simulation, true),
        simulation_folder = simulation_folder,
        perturbations = perturbations,
        console_level = get(kwargs, :console_level, Logging.Warn),
        file_level = get(kwargs, :file_level, Logging.Info),
        frequency_reference = get(kwargs, :frequency_reference, ReferenceBus()),
        power_flow = get(kwargs, :power_flow, nothing),
        use_constant_power_loads_in_pf = get(kwargs, :use_constant_power_loads_in_pf, true),
        dynamic_branches = _read_dynamic_branch_options(kwargs),
        sparse_jacobian = get(kwargs, :sparse_jacobian, _is_sparse_by_default(T)),
    )
end

"""
    function Simulation
        ::SimulationModel
        system::[`PowerSystems.System`](@extref)
        simulation_folder::String
        tspan::NTuple{2, Float64},
        perturbations::Vector{<:Perturbation} = Vector{Perturbation}();
        kwargs...,
    end

Builds the simulation object and conducts the indexing process. The original system is not modified and a copy its created and stored in the Simulation.

# Arguments:
- `::SimulationModel` : Type of Simulation Model. [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref).
- `system`: [`PowerSystems.System`](@extref) — power system data
- `simulation_folder::String` : Folder directory
- `tspan::NTuple{2, Float64}` : Time span for simulation
- `perturbations::Vector{<:Perturbation}` : Vector of Perturbations for the Simulation. Default: No Perturbations
- `initialize_simulation::Bool` : Default `true`. Runs the initialization routine. If false, the simulation starts from `initial_conditions` and does not calculate the set points of the devices: `P_ref` and `V_ref` are the values in the components of the system, and `Q_ref` comes from the operating point. A `CSVGN1` gets its `V_ref` from the operating point, and so does an `AggregateDistributedGenerationA` if its `V_ref` is zero, or outside its dead band at the start. A `DynamicExponentialLoad` gets all its references from the operating point.
- `initial_conditions::Vector{Float64}` : Allows the user to pass a vector with the initial condition values desired in the simulation. If initialize_simulation = true, these values are used as a first guess and overwritten.
- `power_flow` : Default `nothing`. Gives the operating point to initialize from. There are three options available:
    - `nothing` solves an AC power flow of the system, with KLU as the linear solver.
    - A solved `PowerFlows.PowerFlowData` of the system is used without a new solve, and keeps its own linear solver. On macOS the default solver of PowerFlows does not always repeat its last bit; `PowerFlows.SolutionParameters(; linear_solver = "KLU")` does. The simulation starts from its first time step. The build fails if its voltages do not satisfy the network equations of the simulation, because the data then belongs to another system. The power flow must have the loads as `use_constant_power_loads_in_pf` gives them. By default, data with loads that depend on the voltage is solved again at constant power, with a warning. With `false`, data with these loads at constant power gives an error.
    - The path of a power flow outputs artifact, for example from `PowerFlows.write_outputs`, solves an AC power flow from the values in the artifact.
- `use_constant_power_loads_in_pf::Bool` : Default `true`. Sets how the power flow holds the loads that depend on the voltage. See [Loads in the power flow](@ref).
    - `true` holds them at constant power, with a warning. The dynamics use the model of each load, with its rated power at the solved voltage.
    - `false` uses the model of each load, with its rated power at 1.0 per unit, in the power flow and in the dynamics. The build fails if PowerFlows has no such model: it supports only the exponents 0, 1 and 2 of an `ExponentialLoad`, and it has no model of an induction machine.
- `frequency_reference` : Default [`ReferenceBus`](@ref). Determines which frequency model is used for the network. There are three options:
    - [`ConstantFrequency`](@ref) assumes that the network frequency is 1.0 per unit at all times.
    - [`ReferenceBus`](@ref) will use the frequency state of a Dynamic Generator (rotor speed) or Dynamic Inverter (virtual speed) connected to the Reference Bus (defined in the Power Flow data) as the network frequency. If multiple devices are connected to such bus, the device with larger base power will be used as a reference. If the system has a voltage source at any bus, then a [`ConstantFrequency`](@ref) model will be used.
    - [`CenterOfInertia`](@ref) uses the mean of the speeds of the units, with their inertia as the weight. It is the fastest one if the unit at the Reference Bus can trip. With a voltage source at any bus, or without a unit with inertia, a [`ConstantFrequency`](@ref) model will be used.
- `dynamic_branches::Vector{String}` : Default empty. Names of the lines and two-winding transformers that the simulation models with differential equations instead of the admittance matrix. See [Dynamic Branches](@ref). The `System` does not change.
- `all_lines_dynamic::Bool` : Default `false`. Adds all available lines to `dynamic_branches`.
- `all_branches_dynamic::Bool` : Default `false`. Adds all available AC branches to `dynamic_branches`. It gives an error if one of them has no dynamic model.
- `sparse_jacobian::Bool` : Default `true` for a [`ResidualModel`](@ref) and `false` for a [`MassMatrixModel`](@ref). Selects a sparse or a dense matrix for the Jacobian. The results are the same, and a large system is faster with a sparse one: see [Large Systems](@ref).
- `system_to_file::Bool` : Default `false`. Serializes the initialized system
- `console_level::Logging` : Default `Logging.Warn`. Sets the level of logging output to the console. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`. With `Logging.Error` the simulation prints only errors, for example in many parallel runs.
- `file_level::Logging` : Default `Logging.Info`. Sets the level of logging output to file. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`
- `disable_timer_outputs::Bool` : Default `false`. Allows the user to display timer information about the construction and initilization of the Simulation.
"""
function Simulation(
    ::Type{T},
    system::PSY.System,
    simulation_folder::String,
    tspan::NTuple{2, Float64},
    perturbations::Vector{<:Perturbation} = Vector{Perturbation}();
    kwargs...,
) where {T <: SimulationModel}
    simulation_system = deepcopy(system)
    # Instantiates the Simulation object
    sim = Simulation(
        T,
        simulation_system;
        tspan = tspan,
        initial_conditions = get(kwargs, :initial_conditions, Vector{Float64}()),
        initialize_simulation = get(kwargs, :initialize_simulation, true),
        simulation_folder = simulation_folder,
        perturbations = perturbations,
        console_level = get(kwargs, :console_level, Logging.Warn),
        file_level = get(kwargs, :file_level, Logging.Info),
        frequency_reference = get(kwargs, :frequency_reference, ReferenceBus()),
        power_flow = get(kwargs, :power_flow, nothing),
        use_constant_power_loads_in_pf = get(kwargs, :use_constant_power_loads_in_pf, true),
        dynamic_branches = _read_dynamic_branch_options(kwargs),
        sparse_jacobian = get(kwargs, :sparse_jacobian, _is_sparse_by_default(T)),
    )
    build!(sim; kwargs...)
    if get(kwargs, :system_to_file, false)
        _write_system(sim, system, "input_system.json"; kwargs...)
    end
    return sim
end

function _write_system(sim::Simulation, system::PSY.System, file::String; kwargs...)
    logger = configure_logging(sim, "a"; kwargs...)
    try
        Logging.with_logger(logger) do
            PSY.to_file(system, joinpath(sim.simulation_folder, file))
        end
    finally
        close(logger)
    end
    return
end

function reset!(
    sim::Simulation;
    console_level = sim.console_level,
    file_level = sim.file_level,
)
    @info "Rebuilding the simulation after reset"
    sim.status = BUILD_INCOMPLETE
    # The next run starts as the first one, from the same states.
    sim.x0_init = copy(sim.initial_conditions)
    sim.initialized = !sim.initialize_simulation
    isnothing(sim.inputs) || _return_to_start_sides!(sim.inputs)
    build!(sim; console_level, file_level)
    @info "Simulation reset to status $(sim.status)"
    return
end

function configure_logging(sim::Simulation, file_mode; kwargs...)
    return IS.configure_logging(;
        console = true,
        console_stream = stderr,
        console_level = get(kwargs, :console_level, sim.console_level),
        file = true,
        filename = joinpath(sim.simulation_folder, SIMULATION_LOG_FILENAME),
        file_level = get(kwargs, :file_level, sim.file_level),
        file_mode = file_mode,
        tracker = nothing,
        set_global = false,
        progress = _prog_meter_enabled(),
    )
end

function _build_inputs!(sim::Simulation{T}) where {T <: SimulationModel}
    simulation_system = get_system(sim)
    # The user can change the System between two runs.
    _check_dynamic_models(simulation_system)
    _warn_ignored_models(simulation_system)
    _warn_other_frequency(simulation_system)
    _inform_other_base_powers(simulation_system)
    sim.use_constant_power_loads_in_pf && _warn_constant_power_loads(simulation_system)
    TimerOutputs.@timeit BUILD_TIMER "Power Flow solution" begin
        # A call that inference does not follow: only the power flow in use compiles. The first
        # build is 0.6 s faster, and the stored code is 18 MB smaller.
        op = Base.invokelatest(
            OperatingPoint,
            sim.power_flow,
            simulation_system,
            sim.use_constant_power_loads_in_pf,
        )::OperatingPoint
    end
    sim.inputs = SimulationInputs(
        T,
        simulation_system,
        sim.frequency_reference,
        op,
        get_dynamic_branches(simulation_system, sim.dynamic_branches...),
    )
    _update_islands!(sim.inputs, first(get_tspan(sim)))
    @debug "Simulation Inputs Created"
    return
end

function _get_flat_start(inputs::SimulationInputs)
    bus_count = get_bus_count(inputs)
    var_count = get_variable_count(inputs)
    initial_conditions = zeros(var_count)
    initial_conditions[1:bus_count] .= 1.0
    return initial_conditions
end

function _initialize_state_space(sim::Simulation{T}) where {T <: SimulationModel}
    simulation_inputs = get_simulation_inputs(sim)
    x0_init = sim.x0_init
    if isempty(x0_init) && sim.initialized
        @warn "Initial Conditions set to flat start"
        sim.x0_init = _get_flat_start(simulation_inputs)
    elseif isempty(x0_init) && !sim.initialized
        sim.x0_init = _get_flat_start(simulation_inputs)
    elseif !isempty(x0_init) && sim.initialized
        n_given, n_model = length(sim.x0_init), get_variable_count(simulation_inputs)
        if n_given != n_model
            throw(
                IS.ConflictingInputsError(
                    "The given initial_conditions have $n_given values, and the model has $n_model. The number depends on the version of PowerSimulationsDynamics and on the data, because a disabled block has no states. Run the first simulation again with the present version and data to get them.",
                ),
            )
        end
    elseif !isempty(x0_init) && !sim.initialized
        @warn "initial_conditions were provided with initialize_simulation. User's initial_conditions will be overwritten."
        if length(sim.x0_init) != get_variable_count(simulation_inputs)
            sim.x0_init = _get_flat_start(simulation_inputs)
        end
    else
        error(
            "No rule for the start of the simulation with $(length(x0_init)) given states and initialized = $(sim.initialized).",
        )
    end
    return
end

_get_state_layout(inputs::SimulationInputs) = StateLayout[
    [
        (PSY.get_name(w), typeof(get_device(w)), get_global_index(w)) for
        w in get_dynamic_injectors(inputs)
    ]
    [
        (PSY.get_name(w), typeof(get_branch(w)), get_global_index(w)) for
        w in get_dynamic_branches(inputs)
    ]
    [
        ("bus $number", PSY.ACBus, Base.ImmutableDict(:V => ix)) for
        (ix, number) in enumerate(_get_first_numbers(get_lookup(inputs)))
    ]
    _get_center_layout(get_inertia_center(inputs))
]

_get_center_layout(::Nothing) = StateLayout[]
_get_center_layout(center::InertiaCenter) =
    StateLayout[(
        "the center of inertia",
        InertiaCenter,
        Base.ImmutableDict(:ω => center.ix),
    )]

# A change of one part moves the states of the parts after it.
function _drop_position((name, type, index)::StateLayout)
    start = minimum(values(index); init = typemax(Int))
    return name, type, Dict(state => ix - start for (state, ix) in index)
end

# The states that the user gave have no names, so they fit only the devices of the first build.
function _check_given_states(sim::Simulation)
    isempty(sim.state_layout) && return
    layout = _get_state_layout(get_simulation_inputs(sim))
    moved = symdiff(sim.state_layout, layout)
    isempty(moved) && return
    changed = symdiff(_drop_position.(sim.state_layout), _drop_position.(layout))
    name = first(first(isempty(changed) ? moved : changed))
    throw(
        IS.ConflictingInputsError(
            "The given states do not fit $name after the change: it is new or not there any more, or its type or its states are not the same as in the first build. Make a new `Simulation` with the states of the new system.",
        ),
    )
end

function _pre_initialize_simulation!(sim::Simulation)
    _initialize_state_space(sim)
    if sim.initialized != true
        @info("Pre-Initializing Simulation States")
        sim.initialized = precalculate_initial_conditions!(sim.x0_init, sim)
        if !sim.initialized
            error(
                "The simulation failed to find an adequate initial guess for the initialization. Check the intialization routine.",
            )
        end
    else
        @warn("Using existing initial conditions value for simulation initialization")
        inputs = get_simulation_inputs(sim)
        for device in get_dynamic_injectors(inputs)
            _set_start_values!(device, inputs, sim.x0_init)
            _set_start_hold!(device, inputs, sim.x0_init)
        end
        sim.status = SIMULATION_INITIALIZED
    end
    return
end

# `IDA` factorizes a dense matrix unless the user selects KLU, which needs a sparse Jacobian. The
# solvers of a mass matrix model select their linear solver from the type of the matrix.
_is_sparse_by_default(::Type{ResidualModel}) = true
_is_sparse_by_default(::Type{MassMatrixModel}) = false

function _get_jacobian(sim::Simulation{T}) where {T <: SimulationModel}
    x0_init = get_initial_conditions(sim)
    return JacobianFunctionWrapper(
        T(get_simulation_inputs(sim), x0_init, JacobianCache),
        x0_init;
        is_sparse = sim.sparse_jacobian,
        perturbations = _get_possible_perturbations(sim),
    )
end

_get_sparse_option(::Type{MassMatrixModel}) = "`sparse_jacobian = true` in the Simulation"
_get_sparse_option(::Type{ResidualModel}) =
    "`sparse_jacobian = true` in the Simulation and the solver `IDA(; linear_solver = :KLU)`"

_recommend_sparse_jacobian(::Type, ::SparseArrays.SparseMatrixCSC) = nothing
function _recommend_sparse_jacobian(T::Type{<:SimulationModel}, J::Matrix)
    n = size(J, 1)
    if n >= LARGE_SYSTEM_SIZE
        @warn "The system has $n states, and a dense Jacobian is slow at this size. Use $(_get_sparse_option(T))."
    elseif n >= SPARSE_JACOBIAN_SIZE
        @info "The system has $n states and a dense Jacobian. A run can be faster with $(_get_sparse_option(T))."
    end
    return
end

# A search with many runs gives the advice about the solver only in its first run.
_is_solver_known() = get(task_local_storage(), :PSID_IS_SOLVER_KNOWN, false)
_without_solver_advice(f) = task_local_storage(f, :PSID_IS_SOLVER_KNOWN, true)

# The extension of Sundials has the method for the dense factors of `IDA`.
_recommend_linear_solver(solver, J) = nothing

# The extension of Sundials has the method for KLU.
_set_up_linear_solver!(solver, integrator) = nothing

function _build_perturbations!(
    sim::Simulation,
    model::SystemModel,
    jacobian::JacobianFunctionWrapper,
)
    @info "Attaching Perturbations"
    sim.event_queue = EventQueue()
    blocks = _get_switched_blocks(get_simulation_inputs(sim))
    if isempty(sim.perturbations) && isempty(blocks)
        @debug "The simulation has no perturbations"
        empty!(sim.tstops)
        empty!(sim.callbacks)
        return
    end
    events = [
        (time, affect, pert) for pert in sim.perturbations for
        (time, affect) in get_events(sim, pert)
    ]
    # Here and not in the affect, which a StateEvent makes more than once
    (; warned) = sim.event_queue
    for pert in _get_possible_perturbations(sim)
        _warn_double_elements(pert, get_simulation_inputs(sim), get_system(sim), warned)
        _warn_reference_trip(pert, get_simulation_inputs(sim), warned)
        _check_reference_change(
            pert,
            get_simulation_inputs(sim),
            get_initial_conditions(sim),
            warned,
        )
    end
    # A perturbation of an unavailable load has no affect function.
    filter!(((_, affect, _),) -> !isnothing(affect), events)
    sim.tstops = _get_event_times(Float64[first(e) for e in events], get_tspan(sim))
    # Events at almost the same time act together, in the order of the perturbations.
    for time in sim.tstops, (t, affect, pert) in events
        if _acts_at(t, time)
            push!(sim.event_queue.changes, (time, affect, pert))
        end
    end
    _check_branch_states(sim)
    crossing_callbacks = [
        _get_crossing_callback(sim, active, model, jacobian) for
        active in sim.event_queue.state_events
    ]
    sim.callbacks = [
        _get_event_callback(sim, model, jacobian)
        crossing_callbacks
    ]
    isempty(blocks) ||
        push!(sim.callbacks, _get_side_callback(sim, blocks, model, jacobian))
    return
end

_has_action(::Perturbation) = false
_has_action(::StateEvent) = true

function _check_branch_states(sim::Simulation)
    # An action can change the network between the planned events, so only the run can tell.
    any(_has_action, sim.perturbations) && return
    perts = last.(sim.event_queue.changes)
    for (ix, pert) in enumerate(perts)
        earlier = view(perts, 1:(ix - 1))
        _check_branch_state(pert, earlier, get_simulation_inputs(sim), get_system(sim))
    end
    return
end

"""
Whether the equations of a dynamic device contain the time. Add a method for a new device that
reads the time, or the Rosenbrock solvers get a time derivative of zero.
"""
_depends_on_time(::PSY.DynamicInjection) = false
_depends_on_time(::PSY.PeriodicVariableSource) = true
_depends_on_time(inputs::SimulationInputs) =
    !isempty(inputs.input_signals) ||
    any(d -> _depends_on_time(get_device(d)), get_dynamic_injectors(inputs))

"""
Derivative of the model with respect to time. The [`InputSignal`](@ref) functions and the devices
of `_depends_on_time` change with time, and a forward difference ignores a step that happened at `t`.
"""
function _time_gradient!(
    dT,
    model::SystemModel{MassMatrixModel, NoDelays},
    x,
    t,
    depends_on_time::Bool,
)
    fill!(dT, 0.0)
    depends_on_time || return
    h = _get_time_step(t)
    f0 = similar(dT)
    model(dT, x, nothing, t + h)
    model(f0, x, nothing, t)
    dT .= (dT .- f0) ./ h
    return
end

function _get_diffeq_problem(
    sim::Simulation,
    model::SystemModel{ResidualModel, NoDelays},
    jacobian::JacobianFunctionWrapper,
)
    x0 = get_initial_conditions(sim)
    simulation_inputs = get_simulation_inputs(sim)
    # The start can have states that move, such as the angle of the network frame. A start at rest
    # has a residual below the tolerance of the initialization.
    dx0 = _with_start_sides(simulation_inputs, x0) do
        _get_derivatives(
            model,
            x0,
            first(get_tspan(sim));
            tol = STRICT_NLSOLVE_F_TOLERANCE,
        )
    end
    sim.problem = SciMLBase.DAEProblem(
        SciMLBase.DAEFunction{true}(
            model;
            jac = jacobian,
            tgrad = (dT, u, p, t) -> dT .= false,
            jac_prototype = jacobian.Jv,
        ),
        dx0,
        x0,
        get_tspan(sim),
        simulation_inputs;
        differential_vars = get_DAE_vector(simulation_inputs),
    )
    sim.status = BUILT
    return
end

function _get_diffeq_problem(
    sim::Simulation,
    model::SystemModel{MassMatrixModel, NoDelays},
    jacobian::JacobianFunctionWrapper,
)
    simulation_inputs = get_simulation_inputs(sim)
    depends_on_time = _depends_on_time(simulation_inputs)
    sim.problem = SciMLBase.ODEProblem(
        SciMLBase.ODEFunction{true}(
            model;
            mass_matrix = get_mass_matrix(simulation_inputs),
            jac = jacobian,
            jac_prototype = jacobian.Jv,
            # Necessary to avoid unnecessary calculations in Rosenbrock methods
            tgrad = (dT, u, p, t) -> _time_gradient!(dT, model, u, t, depends_on_time),
        ),
        sim.x0_init,
        get_tspan(sim),
        simulation_inputs,
    )
    sim.status = BUILT
    return
end

function get_history_function(simulation_inputs::Simulation{MassMatrixModel})
    x0 = get_initial_conditions(simulation_inputs)
    h(p, t; idxs = nothing) = _get_past_states(x0, idxs)
    return h
end

function _get_diffeq_problem(
    sim::Simulation,
    model::SystemModel{MassMatrixModel, HasDelays},
    jacobian::JacobianFunctionWrapper,
)
    simulation_inputs = get_simulation_inputs(sim)
    h = get_history_function(sim)
    sim.problem = SciMLBase.DDEProblem(
        SciMLBase.DDEFunction{true}(
            model;
            mass_matrix = get_mass_matrix(simulation_inputs),
            jac = jacobian,
            jac_prototype = jacobian.Jv,
        ),
        sim.x0_init,
        h,
        get_tspan(sim),
        simulation_inputs;
        constant_lags = filter!(x -> x != 0, unique(simulation_inputs.delays)),
        # The order of the first derivative that jumps at the start. The history is the start
        # itself, so no derivative jumps, and the solver has no jump to repeat at each delay
        order_discontinuity_t0 = typemax(Int),
    )
    sim.status = BUILT

    return
end

# One Ctrl-C must stop all the simulations of a loop, and not only the one that runs now. So it goes
# on to the caller, and only the other exceptions count as a failed simulation.
_rethrow_interrupt(::InterruptException) = rethrow()
_rethrow_interrupt(_) = nothing

function _build!(sim::Simulation{T}; kwargs...) where {T <: SimulationModel}
    check_kwargs(kwargs, SIMULATION_ACCEPTED_KWARGS, "Simulation")
    # The results and the problem belong to the build before.
    sim.results = nothing
    sim.problem = nothing
    if get(kwargs, :disable_timer_outputs, false)
        TimerOutputs.disable_timer!(BUILD_TIMER)
    else
        TimerOutputs.enable_timer!(BUILD_TIMER)
        TimerOutputs.reset_timer!(BUILD_TIMER)
    end

    has_given_states = sim.initialized && !isempty(sim.x0_init)
    TimerOutputs.@timeit BUILD_TIMER "Build Simulation" begin
        try
            TimerOutputs.@timeit BUILD_TIMER "Build Simulation Inputs" begin
                _build_inputs!(sim)
                _check_given_states(sim)
                sim.multimachine =
                    get_global_vars_update_pointers(sim.inputs)[GLOBAL_VAR_SYS_FREQ_INDEX] !=
                    0
            end
            TimerOutputs.@timeit BUILD_TIMER "Pre-initialization" begin
                _pre_initialize_simulation!(sim)
            end
            if sim.status != BUILD_FAILED
                simulation_inputs = get_simulation_inputs(sim)
                TimerOutputs.@timeit BUILD_TIMER "Calculate Jacobian" begin
                    jacobian = _get_jacobian(sim)
                end
                _is_solver_known() || _recommend_sparse_jacobian(T, jacobian.Jv)
                TimerOutputs.@timeit BUILD_TIMER "Make Model Function" begin
                    model = T(simulation_inputs, get_initial_conditions(sim), SimCache)
                end
                TimerOutputs.@timeit BUILD_TIMER "Initial Condition refinement" begin
                    _with_idle_sides(simulation_inputs) do
                        refine_initial_condition!(sim, model, jacobian)
                    end
                end
                TimerOutputs.@timeit BUILD_TIMER "Build Perturbations" begin
                    _build_perturbations!(sim, model, jacobian)
                end
                if has_given_states
                    _warn_zero_states(sim)
                    _warn_inconsistent_states(sim, model)
                end
                TimerOutputs.@timeit BUILD_TIMER "Make DiffEq Problem" begin
                    _get_diffeq_problem(sim, model, jacobian)
                end
                if !sim.initialize_simulation && !isempty(sim.initial_conditions)
                    sim.state_layout = _get_state_layout(simulation_inputs)
                end
                @info "Simulations status = $(sim.status)"
            else
                @error "The simulation couldn't be initialized correctly. Simulations status = $(sim.status)"
            end
        catch e
            sim.status = BUILD_FAILED
            _rethrow_interrupt(e)
            bt = catch_backtrace()
            @error "$T failed to build" exception = e, bt
        end
    end
    return
end

function build!(sim; kwargs...)
    logger = configure_logging(sim, "w"; kwargs...)
    try
        Logging.with_logger(logger) do
            _build!(sim; kwargs...)
            string_buffer = IOBuffer()
            TimerOutputs.print_timer(
                string_buffer,
                BUILD_TIMER;
                sortby = :firstexec,
                compact = true,
            )
            @info "\n$(String(take!(string_buffer)))\n"
        end
    finally
        close(logger)
    end
    return sim.status
end

function simulation_pre_step!(sim::Simulation; kwargs...)
    if sim.status == SIMULATION_FINALIZED
        levels = filter(((key, _),) -> key in (:console_level, :file_level), kwargs)
        reset!(sim; levels...)
    end
    # The rebuild of a reset can fail too.
    sim.status == BUILT || error(
        "The Simulation status is $(sim.status). Can not continue, correct your inputs and make a new `Simulation`.",
    )
    return
end

function _prog_meter_enabled()
    return isa(stderr, Base.TTY) &&
           (get(ENV, "CI", nothing) != "true") &&
           (get(ENV, "RUNNING_PSID_TESTS", nothing) != "true")
end

function _filter_kwargs(kwargs)
    return Dict{Symbol, Any}(k => v for (k, v) in kwargs if in(k, DIFFEQ_SOLVE_KWARGS))
end

function _execute!(sim::Simulation, solver; kwargs...)
    @debug "status before execute" sim.status
    simulation_pre_step!(sim; kwargs...)
    _is_solver_known() || _recommend_linear_solver(solver, sim.problem.f.jac.Jv)
    sim.status = SIMULATION_STARTED
    time_log = Dict{Symbol, Any}()
    extra_callbacks =
        if get(kwargs, :auto_abstol, false)
            (AutoAbstol(true, get(kwargs, :abstol, 1e-9)),)
        else
            ()
        end
    # The stops and callbacks of the user go with those of the perturbations.
    solver_kwargs = _filter_kwargs(kwargs)
    tstops = append!(copy(sim.tstops), pop!(solver_kwargs, :tstops, Float64[]))
    loss = Ref{LossOfSynchronism}(nothing)
    callbacks = SciMLBase.CallbackSet(
        sim.callbacks...,
        extra_callbacks...,
        pop!(solver_kwargs, :callback, nothing),
        _get_synchronism_callback(sim, get(kwargs, :angle_limit, Inf), loss),
    )

    _hold_start_sides!(get_simulation_inputs(sim), sim.x0_init, first(get_tspan(sim)))
    _warn_start_islands(get_simulation_inputs(sim), first(get_tspan(sim)))
    _record_start!(sim.recorder, get_simulation_inputs(sim), first(get_tspan(sim)))
    start = @timed SciMLBase.init(
        sim.problem,
        solver;
        callback = callbacks,
        tstops = tstops,
        progress = get(kwargs, :enable_progress_bar, _prog_meter_enabled()),
        progress_steps = 1,
        advance_to_tstop = !isempty(sim.tstops),
        # The start is a solution already, and each event restarts the solver.
        initializealg = SciMLBase.NoInit(),
        # A state can leave its limit late at the default tolerances of the solvers.
        abstol = 1e-6,
        reltol = 1e-6,
        solver_kwargs...,
    )
    integrator = start.value
    _set_up_linear_solver!(solver, integrator)
    missed = nothing
    try
        run = @timed SciMLBase.solve!(integrator)
        time_log[:timed_solve_time] = start.time + run.time
        time_log[:solve_bytes_alloc] = start.bytes + run.bytes
        time_log[:sec_in_gc] = start.gctime + run.gctime
        missed = _get_missed_times(sim.event_queue, integrator.t)
    finally
        _release_sides!(get_simulation_inputs(sim))
        # The results before an error help to find its cause.
        sim.results = SimulationResults(
            get_simulation_inputs(sim),
            get_system(sim),
            time_log,
            _mark_failure(integrator.sol, missed),
            sim.perturbations,
            sim.event_queue.made,
            sim.event_queue.acted,
            loss[],
        )
    end
    if SciMLBase.successful_retcode(integrator.sol) && !isempty(missed)
        @error(
            "The solver did not stop at the perturbation times $missed, so they did not act"
        )
        sim.status = SIMULATION_FAILED
    elseif SciMLBase.successful_retcode(integrator.sol)
        sim.status = SIMULATION_FINALIZED
        sim.final_states = copy(integrator.u)
        if !isnothing(loss[])
            a, b = loss[].units
            @info "The run stopped at $(loss[].time) s, because $a and $b lost synchronism."
            return
        end
    else
        @error(
            "The simulation failed with return code $(integrator.sol.retcode)$(_explain_failure(sim, integrator))"
        )
        sim.status = SIMULATION_FAILED
    end
end

"""
Solution with the return code `Failure` if an error stopped the run, so `missed` is `nothing`, or
if it missed perturbations. The solver has no code for these. Its own failure codes stay.
"""
function _mark_failure(solution, missed)
    has_failed = isnothing(missed) || !isempty(missed)
    has_code =
        !(solution.retcode in (SciMLBase.ReturnCode.Success, SciMLBase.ReturnCode.Default))
    (!has_failed || has_code) && return solution
    return SciMLBase.solution_new_retcode(solution, SciMLBase.ReturnCode.Failure)
end

"""
What to do after an error of the KLU linear solver in Sundials or LinearSolve.
"""
function _explain_error(e::Exception, sim::Simulation)
    message = sprint(showerror, e)
    if startswith(message, "Sparsity Pattern")
        return ". An event added an entry to the Jacobian, and the KLU linear solver needs the same entries in the whole run. Use the dense solver, `IDA()`."
    elseif !sim.sparse_jacobian && occursin(r"nonzeros|nzval", message)
        return ". The KLU linear solver needs a sparse Jacobian. Use `sparse_jacobian = true` in the Simulation."
    end
    return ""
end

"""
    execute!(
        sim::Simulation,
        solver;
        kwargs...
    )

Solves the time-domain dynamic simulation model.

# Arguments
- **`sim`**: [`Simulation`](@ref) — initialized simulation object
- **`solver`**: solver used for numerical integration; must match the formulation (e.g. solvers for [`ResidualModel`](@ref) vs [`MassMatrixModel`](@ref))
- `enable_progress_bar::Bool` : Default: `true`. Enables progress bar for the integration routine.
- `console_level::Logging` : Default: the level of the [`Simulation`](@ref). Sets the level of logging output to the console.
- `auto_abstol::Bool` : Default: `false`. Scales `abstol` with the largest state during the run; it has no effect on the error control of `IDA`.
- `angle_limit::Float64` : Default: `Inf`. The run stops when the largest difference of the rotor angles in an island passes this limit, in rad, and [`get_loss_of_synchronism`](@ref) gives the time, which is the end of the step of the solver, and the units. The usual limit is `π`, 180 degrees. See [Loss of Synchronism](@ref).
- `abstol`, `reltol` : Default: `1e-6` each. At looser tolerances, a state can leave its limit late and give a large error.
- The options that all the solvers have in common, except `maxtime`, which the solvers ignore, and `save_idxs`, because the results need all the states. See [Common Solver Options](https://diffeq.sciml.ai/stable/basics/common_solver_opts/) in the `DifferentialEquations.jl` documentation for more details. Other options throw an `ArgumentError`.
"""
function execute!(sim::Simulation, solver; kwargs...)
    check_kwargs(kwargs, EXECUTE_ACCEPTED_KWARGS, "execute!")
    logger = configure_logging(sim, "a"; kwargs...)
    try
        Logging.with_logger(() -> _execute!(sim, solver; kwargs...), logger)
    catch e
        sim.status = SIMULATION_FAILED
        _rethrow_interrupt(e)
        Logging.with_logger(logger) do
            @error "Execution failed$(_explain_error(e, sim))" exception =
                (e, catch_backtrace())
        end
    finally
        close(logger)
    end
    return sim.status
end

"""
    read_results(sim::Simulation)

Return the [`SimulationResults`](@ref) stored in `sim` after [`execute!`](@ref) completes. A run that fails has the results up to the error, or `nothing` if it fails at its start.

# Arguments

- **`sim`**: [`Simulation`](@ref) to read from
"""
function read_results(sim::Simulation)
    return sim.results
end

"""
    get_final_operating_point(sim::Simulation)

Return the values of all the variables at the end of the run, as a new vector in the order of the solution. Use it as the `operating_point` of [`small_signal_analysis`](@ref) or [`linearize`](@ref). [`show_states_final_value`](@ref) prints them. A simulation without a finished run gives an error.

# Arguments

- **`sim`**: [`Simulation`](@ref) after [`execute!`](@ref)
"""
function get_final_operating_point(sim::Simulation)
    sim.status == SIMULATION_FINALIZED && return copy(sim.final_states)
    advice = if sim.status == BUILT
        "Run it with `execute!` first."
    else
        "`execute!` cannot run it, so correct the inputs and make a new `Simulation`."
    end
    throw(
        IS.ConflictingInputsError(
            "The simulation has no finished run, because its status is $(sim.status). $advice",
        ),
    )
end

function get_dynamic_wrapper(sim::Simulation, name::AbstractString)
    return get_dynamic_wrapper(get_simulation_inputs(sim), name)
end

"""
    get_setpoints(sim::Simulation)

Function that returns the references `P_ref`, `Q_ref`, `V_ref` and `ω_ref` of all the dynamic devices, in per unit, by the name of the device.

They are the values that the simulation has now: the setpoints of the start before a run, and those after each [`ControlReferenceChange`](@ref) after it. An [`InputSignal`](@ref) is not in them.
A device also has `Ke` or `I_lr` if the initialization replaced this parameter of its exciter: see [`Simulation!`](@ref).

# Arguments

- **`sim`**: [`Simulation`](@ref) — object that contains the initial condition and setpoints
"""
function get_setpoints(sim::Simulation)
    return get_setpoints(get_simulation_inputs(sim))
end
