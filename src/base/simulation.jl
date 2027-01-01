mutable struct Simulation{T <: SimulationModel}
    status::BUILD_STATUS
    problem::Union{Nothing, SciMLBase.AbstractDEProblem}
    tspan::NTuple{2, Float64}
    sys::PSY.System
    perturbations::Vector{<:Perturbation}
    # States and option of the user, for each new run
    initial_conditions::Vector{Float64}
    initialize_simulation::Bool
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
    frequency_reference::Union{ConstantFrequency, ReferenceBus}
    power_flow::Union{Nothing, PF.PowerFlowData, String}
    use_constant_power_loads_in_pf::Bool
    dynamic_branches::Vector{PSY.Line}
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
) where {T <: SimulationModel}
    _check_power_flow(power_flow)
    _check_loads_in_pf(sys, use_constant_power_loads_in_pf)
    _check_dynamic_models(sys)
    return Simulation{T}(
        BUILD_INCOMPLETE,
        nothing,
        tspan,
        sys,
        perturbations,
        copy(initial_conditions),
        initialize_simulation,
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
- `torque_ref` and `B_shunt` of an induction machine
- the internal voltage and angle of a `Source`, and their bias in a `PeriodicVariableSource`
- `hysteresis_binary_logic` of a `PSS2C`, which also changes during the simulation
- the `I_lr` of an `ST6B` whose field current limiter acts at the start, in the `ext` of the exciter. The parameter `I_lr` keeps its data

# Arguments:
- `::SimulationModel` : Type of Simulation Model. [`ResidualModel`](@ref) or [`MassMatrixModel`](@ref).
- `system`: [`PowerSystems.System`](@extref) — power system data
- `simulation_folder::String` : Folder directory
- `tspan::NTuple{2, Float64}` : Time span for simulation
- `perturbations::Vector{<:Perturbation}` : Vector of Perturbations for the Simulation. Default: No Perturbations
- `initialize_simulation::Bool` : Default `true`. Runs the initialization routine. If false, the simulation starts from `initial_conditions` and does not calculate the set points of the devices: `P_ref` and `V_ref` are the values in the components of the system, and `Q_ref` comes from the operating point. A `CSVGN1` gets its `V_ref` from the operating point, and so does an `AggregateDistributedGenerationA` if its `V_ref` is zero, or outside its dead band at the start.
- `initial_conditions::Vector{Float64}` : Allows the user to pass a vector with the initial condition values desired in the simulation. If initialize_simulation = true, these values are used as a first guess and overwritten.
- `frequency_reference` : Default [`ReferenceBus`](@ref). Determines which frequency model is used for the network. Currently there are two options available:
    - [`ConstantFrequency`](@ref) assumes that the network frequency is 1.0 per unit at all times.
    - [`ReferenceBus`](@ref) will use the frequency state of a Dynamic Generator (rotor speed) or Dynamic Inverter (virtual speed) connected to the Reference Bus (defined in the Power Flow data) as the network frequency. If multiple devices are connected to such bus, the device with larger base power will be used as a reference. If the system has a Voltage Source at any bus, then a [`ConstantFrequency`](@ref) model will be used.
- `power_flow` : Default `nothing`. Gives the operating point to initialize from. There are three options available:
    - `nothing` solves an AC power flow of the system, with KLU as the linear solver.
    - A solved `PowerFlows.PowerFlowData` of the system is used without a new solve, and keeps its own linear solver. On macOS the default solver of PowerFlows does not always repeat its last bit; `PowerFlows.SolutionParameters(; linear_solver = "KLU")` does. The simulation starts from its first time step. The build fails if its voltages do not satisfy the network equations of the simulation, because the data then belongs to another system. The power flow must have the loads as `use_constant_power_loads_in_pf` gives them. By default, data with loads that depend on the voltage is solved again at constant power, with a warning. With `false`, data with these loads at constant power gives an error.
    - The path of a power flow outputs artifact, for example from `PowerFlows.write_outputs`, solves an AC power flow from the values in the artifact.
- `use_constant_power_loads_in_pf::Bool` : Default `true`. Sets how the power flow holds the loads that depend on the voltage. See [Loads in the power flow](@ref).
    - `true` holds them at constant power, with a warning. The dynamics use the model of each load, with its rated power at the solved voltage.
    - `false` uses the model of each load, with its rated power at 1.0 per unit, in the power flow and in the dynamics. The build fails if PowerFlows has no such model: it supports only the exponents 0, 1 and 2 of an `ExponentialLoad`, and it has no model of an induction machine.
- `dynamic_branches::Vector{String}` : Default empty. Names of the lines that the simulation models with differential equations instead of the admittance matrix. The system does not change.
- `all_lines_dynamic::Bool` : Default `false`. Adds all available lines to `dynamic_branches`.
- `all_branches_dynamic::Bool` : Default `false`. Adds all available AC branches to `dynamic_branches`. It gives an error if one of them is not a line.
- `system_to_file::Bool` : Default `false`. Serializes the initialized system
- `console_level::Logging` : Default `Logging.Warn`. Sets the level of logging output to the console. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`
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
    # Instantiates the Simulation object
    sim = Simulation(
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
        dynamic_branches = get_dynamic_branches(
            system,
            get(kwargs, :dynamic_branches, String[]),
            get(kwargs, :all_lines_dynamic, false),
            get(kwargs, :all_branches_dynamic, false),
        ),
    )

    build!(sim; kwargs...)
    if get(kwargs, :system_to_file, false)
        _write_system(sim, system, "initialized_system.json"; kwargs...)
    end
    return sim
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
- `initialize_simulation::Bool` : Default `true`. Runs the initialization routine. If false, the simulation starts from `initial_conditions` and does not calculate the set points of the devices: `P_ref` and `V_ref` are the values in the components of the system, and `Q_ref` comes from the operating point. A `CSVGN1` gets its `V_ref` from the operating point, and so does an `AggregateDistributedGenerationA` if its `V_ref` is zero, or outside its dead band at the start.
- `initial_conditions::Vector{Float64}` : Allows the user to pass a vector with the initial condition values desired in the simulation. If initialize_simulation = true, these values are used as a first guess and overwritten.
- `frequency_reference` : Default [`ReferenceBus`](@ref). Determines which frequency model is used for the network. Currently there are two options available:
    - [`ConstantFrequency`](@ref) assumes that the network frequency is 1.0 per unit at all times.
    - [`ReferenceBus`](@ref) will use the frequency state of a Dynamic Generator (rotor speed) or Dynamic Inverter (virtual speed) connected to the Reference Bus (defined in the Power Flow data) as the network frequency. If multiple devices are connected to such bus, the device with larger base power will be used as a reference. If the system has a Voltage Source at any bus, then a [`ConstantFrequency`](@ref) model will be used.
- `power_flow` : Default `nothing`. Gives the operating point to initialize from. There are three options available:
    - `nothing` solves an AC power flow of the system, with KLU as the linear solver.
    - A solved `PowerFlows.PowerFlowData` of the system is used without a new solve, and keeps its own linear solver. On macOS the default solver of PowerFlows does not always repeat its last bit; `PowerFlows.SolutionParameters(; linear_solver = "KLU")` does. The simulation starts from its first time step. The build fails if its voltages do not satisfy the network equations of the simulation, because the data then belongs to another system. The power flow must have the loads as `use_constant_power_loads_in_pf` gives them. By default, data with loads that depend on the voltage is solved again at constant power, with a warning. With `false`, data with these loads at constant power gives an error.
    - The path of a power flow outputs artifact, for example from `PowerFlows.write_outputs`, solves an AC power flow from the values in the artifact.
- `use_constant_power_loads_in_pf::Bool` : Default `true`. Sets how the power flow holds the loads that depend on the voltage. See [Loads in the power flow](@ref).
    - `true` holds them at constant power, with a warning. The dynamics use the model of each load, with its rated power at the solved voltage.
    - `false` uses the model of each load, with its rated power at 1.0 per unit, in the power flow and in the dynamics. The build fails if PowerFlows has no such model: it supports only the exponents 0, 1 and 2 of an `ExponentialLoad`, and it has no model of an induction machine.
- `dynamic_branches::Vector{String}` : Default empty. Names of the lines that the simulation models with differential equations instead of the admittance matrix. The system does not change.
- `all_lines_dynamic::Bool` : Default `false`. Adds all available lines to `dynamic_branches`.
- `all_branches_dynamic::Bool` : Default `false`. Adds all available AC branches to `dynamic_branches`. It gives an error if one of them is not a line.
- `system_to_file::Bool` : Default `false`. Serializes the initialized system
- `console_level::Logging` : Default `Logging.Warn`. Sets the level of logging output to the console. Can be set to `Logging.Error`, `Logging.Warn`, `Logging.Info` or `Logging.Debug`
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
        dynamic_branches = get_dynamic_branches(
            simulation_system,
            get(kwargs, :dynamic_branches, String[]),
            get(kwargs, :all_lines_dynamic, false),
            get(kwargs, :all_branches_dynamic, false),
        ),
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
        op = OperatingPoint(
            sim.power_flow,
            simulation_system,
            sim.use_constant_power_loads_in_pf,
        )
    end
    sim.inputs = SimulationInputs(
        T,
        simulation_system,
        sim.frequency_reference,
        op,
        sim.dynamic_branches,
    )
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
                    "The given initial_conditions have $n_given values, and the model has $n_model. Some device models have more states than in older versions of PowerSimulationsDynamics, so states saved with one of them can be too short. Run the first simulation again to get them.",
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
        for device in get_dynamic_injectors(get_simulation_inputs(sim))
            _set_start_values!(device, sim.x0_init)
        end
        sim.status = SIMULATION_INITIALIZED
    end
    return
end

function _get_jacobian(sim::Simulation{ResidualModel})
    inputs = get_simulation_inputs(sim)
    x0_init = get_initial_conditions(sim)
    return JacobianFunctionWrapper(
        ResidualModel(inputs, x0_init, JacobianCache),
        x0_init,
        # sparse_retrieve_loop = 0,
    )
end

function _get_jacobian(sim::Simulation{MassMatrixModel})
    inputs = get_simulation_inputs(sim)
    x0_init = get_initial_conditions(sim)
    return JacobianFunctionWrapper(
        MassMatrixModel(inputs, x0_init, JacobianCache),
        x0_init,
    )
end

function _build_perturbations!(sim::Simulation)
    @info "Attaching Perturbations"
    inputs = get_simulation_inputs(sim)
    perturbations = sim.perturbations
    perturbations_count = length(perturbations)
    callback_vector = Vector{SciMLBase.DiscreteCallback}(undef, perturbations_count)
    tstops = Float64[]
    for (ix, pert) in enumerate(perturbations)
        _add_callback!(tstops, callback_vector, ix, pert, sim, inputs)
    end
    sim.tstops = tstops
    sim.callbacks = callback_vector
    for wrapper in get_dynamic_injectors(inputs)
        _has_output_switch(get_device(wrapper)) || continue
        push!(sim.callbacks, _get_output_switch_callback(wrapper, inputs))
    end
    return
end

# State of the output of a PSS2C: on from a power of PSSON, off from a power of PSSOFF, and the
# present state between them
function _get_output_switch(pss::PSY.PSS2C, power::Float64, present::Int)
    PSSOFF, PSSON = PSY.get_PSS_Hysteresis_param(pss)
    power >= PSSON && return 1
    power <= PSSOFF && return 0
    return present
end

_has_output_switch(::PSY.DynamicInjection) = false
_has_output_switch(generator::PSY.DynamicGenerator) =
    _has_output_switch(PSY.get_power_system_stabilizer_dynamics(generator))
_has_output_switch(::PSY.PowerSystemStabilizerDynamics) = false
# A negative PSSON disables the switch. It needs its state only between two different limits.
function _has_output_switch(pss::PSY.PSS2C)
    PSSOFF, PSSON = PSY.get_PSS_Hysteresis_param(pss)
    return PSSON >= 0.0 && PSSOFF < PSSON
end

function _get_electric_power(wrapper::DynamicWrapper, inputs::SimulationInputs, x)
    states = x[get_ix_range(wrapper)]
    bus_ix = get_bus_ix(wrapper)
    inner_vars = zeros(GEN_INNER_VARS_SIZE)
    inner_vars[VR_gen_var] = x[bus_ix]
    inner_vars[VI_gen_var] = x[bus_ix + get_bus_count(inputs)]
    mdl_machine_ode!(
        states,
        similar(states),
        inner_vars,
        [0.0],
        [0.0],
        wrapper,
        nothing,
        0.0,
    )
    return inner_vars[τe_var] * x[get_global_index(wrapper)[:ω]]
end

# Turn the output after an accepted step, so a trial step of the solver cannot turn it.
function _get_output_switch_callback(wrapper::DynamicWrapper, inputs::SimulationInputs)
    pss = PSY.get_power_system_stabilizer_dynamics(wrapper)
    present() = PSY.get_hysteresis_binary_logic(pss)
    get_switch(x) =
        _get_output_switch(pss, _get_electric_power(wrapper, inputs, x), present())
    must_turn(x, t, integrator) =
        get_connection_status(wrapper) == 1 && get_switch(x) != present()
    turn!(integrator) = PSY.set_hysteresis_binary_logic!(pss, 1 - present())
    return SciMLBase.DiscreteCallback(must_turn, turn!; save_positions = (false, false))
end

# Call `f` with the output of each PSS2C as the power at `x` asks. Between the limits it is on, as
# at the start of a simulation.
function _with_output_switches(f, inputs::SimulationInputs, x::Vector{Float64})
    wrappers = filter(_has_output_switch ∘ get_device, get_dynamic_injectors(inputs))
    stabilizers = PSY.get_power_system_stabilizer_dynamics.(wrappers)
    present = PSY.get_hysteresis_binary_logic.(stabilizers)
    try
        for (wrapper, pss) in zip(wrappers, stabilizers)
            power = _get_electric_power(wrapper, inputs, x)
            PSY.set_hysteresis_binary_logic!(pss, _get_output_switch(pss, power, 1))
        end
        return f()
    finally
        PSY.set_hysteresis_binary_logic!.(stabilizers, present)
    end
end

function _add_callback!(
    tstops::Vector{Float64},
    callback_vector::Vector{SciMLBase.DiscreteCallback},
    ix::Int,
    pert::T,
    sim::Simulation,
    inputs::SimulationInputs,
) where {T <: Perturbation}
    @debug pert
    t_start = first(get_tspan(sim))
    if !(pert.time > t_start)
        throw(
            IS.ConflictingInputsError(
                "The time of a perturbation is $(pert.time), and it must be later than the start of the simulation at $t_start.",
            ),
        )
    end
    condition = (x, t, integrator) -> t in [pert.time]
    affect = get_affect(inputs, get_system(sim), pert)
    callback_vector[ix] = SciMLBase.DiscreteCallback(condition, affect)
    push!(tstops, pert.time)
    return
end

function _get_diffeq_problem(
    sim::Simulation,
    model::SystemModel{ResidualModel, NoDelays},
    jacobian::JacobianFunctionWrapper,
)
    x0 = get_initial_conditions(sim)
    dx0 = zeros(length(x0))
    simulation_inputs = get_simulation_inputs(sim)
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

"""
Whether the model reads the time. A model with an equation that does must be here, or the
Rosenbrock solvers get a time derivative of zero.
"""
_depends_on_time(::PSY.DynamicInjection) = false
_depends_on_time(::PSY.PeriodicVariableSource) = true
_depends_on_time(inputs::SimulationInputs) =
    any(d -> _depends_on_time(get_device(d)), get_dynamic_injectors(inputs))

"""
Derivative of the model with respect to time, by a forward difference.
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
    h = 1e-6 * max(1.0, abs(t))
    f0 = similar(dT)
    model(dT, x, nothing, t + h)
    model(f0, x, nothing, t)
    dT .= (dT .- f0) ./ h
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
    h(p, t; idxs = nothing) = typeof(idxs) <: Number ? x0[idxs] : x0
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
    # A run that fails must not leave the results of the run before it.
    sim.results = nothing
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
                TimerOutputs.@timeit BUILD_TIMER "Make Model Function" begin
                    model = T(simulation_inputs, get_initial_conditions(sim), SimCache)
                end
                TimerOutputs.@timeit BUILD_TIMER "Initial Condition NLsolve refinement" begin
                    refine_initial_condition!(sim, model, jacobian)
                end
                TimerOutputs.@timeit BUILD_TIMER "Build Perturbations" begin
                    _build_perturbations!(sim)
                end
                if has_given_states
                    _warn_zero_states(sim)
                    _warn_inconsistent_states(sim, model)
                end
                TimerOutputs.@timeit BUILD_TIMER "Make DiffEq Problem" begin
                    _get_diffeq_problem(sim, model, jacobian)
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
    callbacks = SciMLBase.CallbackSet(
        sim.callbacks...,
        extra_callbacks...,
        pop!(solver_kwargs, :callback, nothing),
    )

    solution,
    time_log[:timed_solve_time],
    time_log[:solve_bytes_alloc],
    time_log[:sec_in_gc] = @timed SciMLBase.solve(
        sim.problem,
        solver;
        callback = callbacks,
        tstops = tstops,
        progress = get(kwargs, :enable_progress_bar, _prog_meter_enabled()),
        progress_steps = 1,
        advance_to_tstop = !isempty(sim.tstops),
        initializealg = SciMLBase.NoInit(),
        solver_kwargs...,
    )
    sim.results = SimulationResults(
        get_simulation_inputs(sim),
        get_system(sim),
        time_log,
        solution,
        sim.perturbations,
    )
    if SciMLBase.successful_retcode(solution)
        sim.status = SIMULATION_FINALIZED
    else
        @error("The simulation failed with return code $(solution.retcode)")
        sim.status = SIMULATION_FAILED
    end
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
- `abstol`, `reltol` : Default: the values of the solver. At loose tolerances, a state can leave its limit late and give a large error.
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
            @error "Execution failed" exception = (e, catch_backtrace())
        end
    finally
        close(logger)
    end
    return sim.status
end

"""
    read_results(sim::Simulation)

Return the [`SimulationResults`](@ref) stored in `sim` after [`execute!`](@ref) completes, or `nothing` before it.

# Arguments

- **`sim`**: [`Simulation`](@ref) to read from
"""
function read_results(sim::Simulation)
    return sim.results
end

function get_dynamic_wrapper(sim::Simulation, name::AbstractString)
    return get_dynamic_wrapper(get_simulation_inputs(sim), name)
end

"""
    get_setpoints(sim::Simulation)

Function that returns the references `P_ref`, `Q_ref`, `V_ref` and `ω_ref` of all the dynamic devices, in per unit, by the name of the device.

They are the values that the simulation has now: the setpoints of the start before a run, and those after each [`ControlReferenceChange`](@ref) after it.
A device also has `I_lr` if the initialization replaced this parameter of its exciter: see [`Simulation!`](@ref).

# Arguments

- **`sim`**: [`Simulation`](@ref) — object that contains the initial condition and setpoints
"""
function get_setpoints(sim::Simulation)
    return get_setpoints(get_simulation_inputs(sim))
end
