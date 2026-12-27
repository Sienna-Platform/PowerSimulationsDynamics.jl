function get_flat_start(inputs::SimulationInputs)
    bus_count = get_bus_count(inputs)
    var_count = get_variable_count(inputs)
    initial_conditions = zeros(var_count)
    initial_conditions[1:bus_count] .= 1.0
    return initial_conditions
end

function initialize_voltages!(
    initial_guess::Vector{Float64},
    inputs::SimulationInputs,
    sys::PSY.System,
)
    op = get_operating_point(inputs)
    bus_size = get_bus_count(inputs)
    for bus in PSY.get_components(PSY.get_available, PSY.ACBus, sys)
        bus_ix = get_lookup(inputs)[PSY.get_number(bus)]
        Vm, θ = get_voltage(op, bus)
        initial_guess[bus_ix] = Vm * cos(θ)
        initial_guess[bus_ix + bus_size] = Vm * sin(θ)
        @debug "$(PSY.get_name(bus)) V_r = $(initial_guess[bus_ix]), V_i = $(initial_guess[bus_ix + bus_size])"
    end
    return
end

# An operating point outside a limit is not a steady state.
function check_start_limits(device, variable, value, limits)
    low, high = limits
    low - BOUNDS_TOLERANCE <= value <= high + BOUNDS_TOLERANCE && return
    error(
        "The operating point of $(PSY.get_name(device)) is outside a limit: $variable = $value, with limits ($low, $high). Change the operating point or the limits.",
    )
end

function initialize_static_injection!(inputs::SimulationInputs)
    @debug "Updating Source internal voltage magnitude and angle"
    static_injection_devices = get_static_injectors(inputs)
    if !isempty(static_injection_devices)
        try
            for s in static_injection_devices
                initialize_static_device!(s, get_operating_point(inputs))
            end
        catch e
            _rethrow_interrupt(e)
            bt = catch_backtrace()
            @error "Static Injection Failed to Initialize" exception = e, bt
            return BUILD_FAILED
        end
    end
    return BUILD_INCOMPLETE
end

function _initialization_debug(
    dynamic_device,
    static,
    op::OperatingPoint,
    x0_device::Vector{Float64},
)
    residual = similar(x0_device)
    Vm, θ = get_voltage(op, PSY.get_bus(static))
    device!(
        x0_device,
        residual,
        Vm * cos(θ),
        Vm * sin(θ),
        zeros(10),
        zeros(10),
        [1.0],
        zeros(100),
        dynamic_device,
        nothing,
        REST_TIME,
    )
    for (ix, state) in enumerate(PSY.get_states(dynamic_device))
        @debug state residual[ix]
    end
    return
end

function initialize_dynamic_injection!(
    initial_guess::Vector{Float64},
    inputs::SimulationInputs,
    system::PSY.System,
)
    @debug "Updating Dynamic Injection Component Initial Guess"
    initial_inner_vars = zeros(get_inner_vars_count(inputs))
    op = get_operating_point(inputs)
    try
        for dynamic_device in get_dynamic_injectors(inputs)
            static = PSY.get_component(
                dynamic_device.static_type,
                system,
                PSY.get_name(dynamic_device),
            )
            @debug "Initializing $(PSY.get_name(dynamic_device)) - $(typeof(dynamic_device.device))"
            n_states = PSY.get_n_states(dynamic_device)
            _inner_vars = @view initial_inner_vars[get_inner_vars_index(dynamic_device)]
            x0_device = initialize_dynamic_device!(dynamic_device, static, op, _inner_vars)
            IS.@assert_op length(x0_device) == n_states
            ix_range = get_ix_range(dynamic_device)
            initial_guess[ix_range] = x0_device
            @debug _initialization_debug(dynamic_device, static, op, x0_device)
        end
    catch e
        _rethrow_interrupt(e)
        bt = catch_backtrace()
        @error "Dynamic Injection Failed to Initialize" exception = e, bt
        return BUILD_FAILED
    end
    return BUILD_INCOMPLETE
end

function initialize_dynamic_branches!(
    initial_guess::Vector{Float64},
    inputs::SimulationInputs,
)
    try
        @debug "Initializing Dynamic Branches"
        for br in get_dynamic_branches(inputs)
            @debug "$(PSY.get_name(br)) -  $(typeof(br))"
            n_states = PSY.get_n_states(br)
            x0_branch = initialize_dynamic_device!(br, get_operating_point(inputs))
            IS.@assert_op length(x0_branch) == n_states
            ix_range = get_ix_range(br)
            initial_guess[ix_range] = x0_branch
        end
    catch e
        _rethrow_interrupt(e)
        bt = catch_backtrace()
        @error "Dynamic Branches Failed to Initialize" exception = e, bt
        return BUILD_FAILED
    end
    return BUILD_INCOMPLETE
end

function check_valid_values(initial_guess::Vector{Float64}, inputs::SimulationInputs)
    invalid_initial_guess = String[]
    for i in get_bus_range(inputs)
        if initial_guess[i] > 1.3 || initial_guess[i] < -1.3
            push!(invalid_initial_guess, "Voltage entry $i")
        end
    end

    for device in get_dynamic_injectors(inputs)
        device_index = get_global_index(device)
        if haskey(device_index, :ω)
            dev_freq = initial_guess[device_index[:ω]]
            if dev_freq > 1.2 || dev_freq < 0.8
                push!(invalid_initial_guess, "$(PSY.get_name(device)) - :ω")
            end
        end
        for (state, ix) in device_index
            isfinite(initial_guess[ix]) && continue
            push!(invalid_initial_guess, "$(PSY.get_name(device)) - $(repr(state))")
        end
    end

    if !isempty(invalid_initial_guess)
        @error("Invalid initial condition values $invalid_initial_guess")
        return BUILD_FAILED
    end

    return BUILD_IN_PROGRESS
end

function _initialize_devices!(
    x0_init::Vector{Float64},
    inputs::SimulationInputs,
    system::PSY.System,
)
    initialize_voltages!(x0_init, inputs, system)
    TimerOutputs.@timeit BUILD_TIMER "Initialize Static Injectors" begin
        status = initialize_static_injection!(inputs)
    end
    status == BUILD_FAILED && return status
    TimerOutputs.@timeit BUILD_TIMER "Initialize Dynamic Injectors" begin
        status = initialize_dynamic_injection!(x0_init, inputs, system)
    end
    status == BUILD_FAILED && return status
    TimerOutputs.@timeit BUILD_TIMER "Initialize Dynamic Branches" begin
        status = initialize_dynamic_branches!(x0_init, inputs)
    end
    center = get_inertia_center(inputs)
    isnothing(center) || (x0_init[center.ix] = _get_center_speed(center, x0_init))
    return status
end

# Default implementation for both models. This implementation is to future proof if there is
# a divergence between the required build methods
function _calculate_initial_guess!(x0_init::Vector{Float64}, sim::Simulation)
    inputs = get_simulation_inputs(sim)
    IS.@assert_op sim.status == BUILD_INCOMPLETE
    @debug "Start state intialization routine"
    sim.status = _initialize_devices!(sim.x0_init, inputs, get_system(sim))
    sim.status == BUILD_FAILED && return
    sim.status = check_valid_values(sim.x0_init, inputs)
    return
end

function precalculate_initial_conditions!(x0_init::Vector{Float64}, sim::Simulation)
    _calculate_initial_guess!(x0_init, sim)
    sim.status == BUILD_FAILED && return false
    for device in get_dynamic_injectors(get_simulation_inputs(sim))
        x0_device = view(sim.x0_init, get_ix_range(device))
        _set_start_time!(device, x0_device, first(get_tspan(sim)))
    end
    return true
end

"""
Returns a Dictionary with the resulting initial conditions of the simulation
"""
function read_initial_conditions(sim::Simulation)
    system = get_system(sim)
    simulation_inputs = get_simulation_inputs(sim)
    bus_size = get_bus_count(simulation_inputs)
    V_R = Dict{Int, Float64}()
    V_I = Dict{Int, Float64}()
    Vm = Dict{Int, Float64}()
    θ = Dict{Int, Float64}()
    for bus in PSY.get_components(PSY.get_available, PSY.Bus, system)
        bus_n = PSY.get_number(bus)
        bus_ix = get_lookup(simulation_inputs)[bus_n]
        V_R[bus_n] = get_initial_conditions(sim)[bus_ix]
        V_I[bus_n] = get_initial_conditions(sim)[bus_ix + bus_size]
        Vm[bus_n] = sqrt(
            get_initial_conditions(sim)[bus_ix]^2 +
            get_initial_conditions(sim)[bus_ix + bus_size]^2,
        )
        θ[bus_n] = atan(
            get_initial_conditions(sim)[bus_ix + bus_size],
            get_initial_conditions(sim)[bus_ix],
        )
    end
    results = Dict{String, Any}("V_R" => V_R, "V_I" => V_I, "Vm" => Vm, "θ" => θ)
    for device in get_dynamic_injectors(simulation_inputs)
        states = PSY.get_states(device)
        name = PSY.get_name(device)
        global_index = get_global_index(device)
        x0_device = Dict{Symbol, Float64}()
        for s in states
            x0_device[s] = get_initial_conditions(sim)[global_index[s]]
        end
        results[name] = x0_device
    end
    dyn_branches = get_dynamic_branches(simulation_inputs)
    if !isempty(dyn_branches)
        for br in dyn_branches
            states = PSY.get_states(br)
            name = PSY.get_name(br)
            global_index = get_global_index(br)
            x0_br = Dict{Symbol, Float64}()
            for s in states
                x0_br[s] = get_initial_conditions(sim)[global_index[s]]
            end
            printed_name = "Line " * name
            results[printed_name] = x0_br
        end
    end
    return results
end

function set_operating_point!(
    x0_init::Vector{Float64},
    inputs::SimulationInputs,
    system::PSY.System,
)
    if _initialize_devices!(x0_init, inputs, system) == BUILD_FAILED
        error("Failed to find operating point")
    end
    return
end
