"""
    struct LinearModel
        A::Matrix{Float64}
        B::Matrix{Float64}
        C::Matrix{Float64}
        D::Matrix{Float64}
        states::Vector{Tuple{String, Symbol}}
        inputs::Vector{ControlInput}
        outputs::Vector{ControlOutput}
        operating_point::@NamedTuple{x::Vector{Float64}, y::Vector{Float64}}
    end

Linear model of the system around an operating point, from [`linearize`](@ref):

```math
\\begin{align}
\\Delta \\dot{x} &= A \\Delta x + B \\Delta u \\\\
\\Delta y &= C \\Delta x + D \\Delta u
\\end{align}
```

Time is in seconds, so the eigenvalues of `A` are in 1/s. [`ControlInput`](@ref) and [`ControlOutput`](@ref) give the
units of the inputs and the outputs. `states` names the rows of `A` as `(component, state)`; a bus voltage that
is a state is `("V_i", :R)` or `("V_i", :I)`, with `i` the index of the bus. `operating_point` has the values of
the states and the outputs around which the model holds.

Read it with [`get_state_matrix`](@ref), [`get_input_matrix`](@ref), [`get_output_matrix`](@ref),
[`get_feedthrough_matrix`](@ref), [`get_states`](@ref), [`get_inputs`](@ref), [`get_outputs`](@ref) and
[`get_operating_point`](@ref).
"""
struct LinearModel
    A::Matrix{Float64}
    B::Matrix{Float64}
    C::Matrix{Float64}
    D::Matrix{Float64}
    states::Vector{Tuple{String, Symbol}}
    inputs::Vector{ControlInput}
    outputs::Vector{ControlOutput}
    operating_point::@NamedTuple{x::Vector{Float64}, y::Vector{Float64}}
end

"""
    get_state_matrix(model::LinearModel)

The matrix `A`, in 1/s.
"""
get_state_matrix(m::LinearModel) = m.A

"""
    get_input_matrix(model::LinearModel)

The matrix `B`. Its rows follow `get_states` and its columns follow `get_inputs`.
"""
get_input_matrix(m::LinearModel) = m.B

"""
    get_output_matrix(model::LinearModel)

The matrix `C`. Its rows follow `get_outputs` and its columns follow `get_states`.
"""
get_output_matrix(m::LinearModel) = m.C

"""
    get_feedthrough_matrix(model::LinearModel)

The matrix `D`. Its rows follow `get_outputs` and its columns follow `get_inputs`.
"""
get_feedthrough_matrix(m::LinearModel) = m.D

"""
    get_states(model::LinearModel)

The `(component, state)` of each row of the state matrix. A bus voltage that is a state is
`("V_i", :R)` or `("V_i", :I)`, with `i` the index of the bus.
"""
get_states(m::LinearModel) = m.states

"""
    get_inputs(model::LinearModel)

The [`ControlInput`](@ref) of each input.
"""
get_inputs(m::LinearModel) = m.inputs

"""
    get_outputs(model::LinearModel)

The [`ControlOutput`](@ref) of each output.
"""
get_outputs(m::LinearModel) = m.outputs

"""
    get_operating_point(model::LinearModel)

The values `x` of the states and `y` of the outputs around which the model holds.
"""
get_operating_point(m::LinearModel) = m.operating_point

function Base.show(io::IO, m::LinearModel)
    print(
        io,
        "LinearModel with $(length(m.states)) states, $(length(m.inputs)) inputs and $(length(m.outputs)) outputs",
    )
end

"""
Name every variable of the system as `(component, state)`.
"""
function _variable_names(inputs::SimulationInputs)
    n_buses = get_bus_count(inputs)
    names = Vector{Tuple{String, Symbol}}(undef, get_variable_count(inputs))
    for ix in 1:n_buses
        names[ix] = ("V_$ix", :R)
        names[ix + n_buses] = ("V_$ix", :I)
    end
    for (component, states) in make_global_state_map(inputs), (state, ix) in states
        names[ix] = (component, state)
    end
    return names
end

"""
Dead band of each control signal that has one in the model of the device, as `(lower, upper)`.
"""
_dead_bands(::PSY.DynamicInjection) = (;)
_dead_bands(device::PSY.AggregateDistributedGenerationA) =
    (V_ref = PSY.get_dbd_pnts(device), ω_ref = PSY.get_fdbd_pnts(device))
function _dead_bands(device::PSY.DynamicInverter)
    outer_control = get_outer_control(device)
    return merge(
        _dead_bands(get_active_power_control(outer_control)),
        _dead_bands(get_reactive_power_control(outer_control)),
    )
end
_dead_bands(device::PSY.DynamicGenerator) =
    _dead_bands(PSY.get_turbine_governor_dynamics(device))
_dead_bands(::PSY.TurbineGovernorDynamics) = (;)
_dead_bands(tg::GeneralGovernor) = (P_ref = (-PSY.get_db(tg), PSY.get_db(tg)),)
_dead_bands(tg::HydroGovernor) = (ω_ref = (-PSY.get_db(tg), PSY.get_db(tg)),)
_dead_bands(::PSY.ActivePowerControl) = (;)
_dead_bands(::PSY.ReactivePowerControl) = (;)
_dead_bands(control::PSY.ActiveRenewableControllerAB) =
    _has_plant_control(control) ? (ω_ref = PSY.get_fdbd_pnts(control),) : (;)
# Its flags choose which of the two references passes the dead band
function _dead_bands(control::PSY.ReactiveRenewableControllerAB)
    _has_plant_control(control) || return (;)
    return (V_ref = PSY.get_dbd_pnts(control), Q_ref = PSY.get_dbd_pnts(control))
end

"""
Dead band that hides a signal at the operating point, or `nothing`. The signal must act outside it.
"""
function _get_dead_band(
    wrapper::DynamicWrapper,
    inputs::SimulationInputs,
    x0::Vector{Float64},
    signal::Symbol,
)
    lower, upper = get(_dead_bands(get_device(wrapper)), signal, (0.0, 0.0))
    step = _first_effective_step(wrapper, inputs, x0, signal, (2 * lower, 2 * upper))
    return isnothing(step) ? nothing : (lower, upper)
end

"""
States and inputs of a device where the slope of its equations differs between the two sides of
the operating point, and inputs that a saturated limiter hides from a small step.

It does not see a limit more than about 1e-4 away from the operating point, or a saturated limiter
that no control input can move, because the slope is then the same on both sides.
"""
function _find_active_limits(
    wrapper::DynamicWrapper,
    inputs::SimulationInputs,
    x0::Vector{Float64},
)
    function equations_at_state(ix, step)
        x = copy(x0)
        x[ix] += step
        device = _evaluate_device(wrapper, inputs, x; t = REST_TIME)
        return vcat(device.ode, device.current)
    end
    equations_at_input(signal, step) =
        _with_input_offset(wrapper, signal, step) do
            device = _evaluate_device(wrapper, inputs, x0; t = REST_TIME)
            return vcat(device.ode, device.current)
        end
    # The slope change of a smooth function shrinks with the step; that of a limiter does not
    function has_slope_change(equations, scale)
        slope_change(h) =
            abs.(equations(h) .- 2 .* equations(0.0) .+ equations(-h)) ./ h
        wide, narrow = slope_change(1e-3 * scale), slope_change(1e-4 * scale)
        return any(@. (narrow > 1e-5) & (narrow > wide / 2))
    end

    limits = Symbol[]
    for (state, ix) in get_global_index(wrapper)
        scale = max(1.0, abs(x0[ix]))
        has_slope_change(h -> equations_at_state(ix, h), scale) && push!(limits, state)
    end
    bus_ix = get_bus_ix(wrapper)
    for ix in (bus_ix, bus_ix + get_bus_count(inputs))
        has_slope_change(h -> equations_at_state(ix, h), 1.0) && push!(limits, :Vm)
    end
    for signal in CONTROL_SIGNALS
        step = _first_effective_step(wrapper, inputs, x0, signal)
        isnothing(step) && continue
        # A signal in its dead band does not show a limiter
        is_hidden =
            abs(step) > 1e-2 && isnothing(_get_dead_band(wrapper, inputs, x0, signal))
        if is_hidden || has_slope_change(h -> equations_at_input(signal, h), 1.0)
            push!(limits, signal)
        end
    end
    return unique(limits)
end

function _warn_active_limits(inputs::SimulationInputs, x0::Vector{Float64})
    for wrapper in get_dynamic_injectors(inputs)
        limits = _find_active_limits(wrapper, inputs, x0)
        isempty(limits) && continue
        @warn "$(PSY.get_name(wrapper)) is at a limiter or at the edge of a dead band at the operating point, seen from $(join(repr.(limits), ", ")). The linear model does not hold when the limiter acts or releases."
    end
    return
end

"""
Warn about an input that the device uses, but that changes nothing around the operating point.
"""
function _warn_input_without_effect(
    wrapper::DynamicWrapper,
    inputs::SimulationInputs,
    x0::Vector{Float64},
    signal::Symbol,
)
    step = _first_effective_step(wrapper, inputs, x0, signal)
    abs(step) > INPUT_DIFFERENCE_STEP || return
    dead_band = _get_dead_band(wrapper, inputs, x0, signal)
    reason = if isnothing(dead_band)
        "a limiter hides it"
    else
        "it is inside its dead band $dead_band"
    end
    @warn "The input $(repr(signal)) of $(PSY.get_name(wrapper)) has no effect at the operating point, because $reason. Its column of B and D is zero."
    return
end

"""
    linearize(
        sim::Simulation;
        inputs::Vector{ControlInput},
        outputs::Vector{ControlOutput},
        operating_point = nothing,
    )

Linearize the system around an equilibrium and return a [`LinearModel`](@ref).

The matrix `A` comes from the Jacobian of [`small_signal_analysis`](@ref), so both have the same eigenvalues.
The state variables with a time constant of zero and the bus voltages without a dynamic line are algebraic, and
the model eliminates them, together with the states that a block without time constants ties to its input. A system without an infinite source has a zero eigenvalue, because only the angle
differences matter.

A warning names each device that is at a limiter, and each of the `inputs` that has no effect at the operating
point, for example inside a dead band. The limiter check compares the slopes of the model of the device on both
sides of the operating point. It does not see a limit more than about 1e-4 per unit away, or a saturated limiter
that no control input of the device can move.

A run changes the simulation, and the linear model always uses the network and the devices at its end.
For the model after a run that ends at rest, use `operating_point = get_final_operating_point(sim)`.
States from the middle of a run do not fit if a later event changed the system.

# Arguments

- **`sim`**: [`Simulation`](@ref) for a system **without** time delays
- **`inputs`**: See [`ControlInput`](@ref) for the signals and units
- **`outputs`**: See [`ControlOutput`](@ref) for the signals and units
- `operating_point` : Default `nothing`, which is the start of the simulation, without an [`InputSignal`](@ref). Values of all the variables of the system, in the order of the solution. An error says if they are not at rest

# Example

```julia
model = linearize(
    sim;
    inputs = [ControlInput("generator-102-1", :V_ref)],
    outputs = [ControlOutput("BUS 2", :Vm), ControlOutput("generator-102-1", :ω)],
)
```
"""
function linearize(
    sim::Simulation{T};
    inputs::Vector{ControlInput},
    outputs::Vector{ControlOutput},
    operating_point::Union{Nothing, Vector{Float64}} = nothing,
) where {T <: SimulationModel}
    _check_analysis(sim)
    return _at_operating_point(sim, operating_point) do x0, motion
        isnothing(motion) || throw(
            IS.ConflictingInputsError(
                "The given `operating_point` is not an equilibrium of the system, so it has no linear model. $motion",
            ),
        )
        return _linearize(sim, x0, inputs, outputs)
    end
end

function _linearize(
    sim::Simulation{T},
    x0::Vector{Float64},
    inputs::Vector{ControlInput},
    outputs::Vector{ControlOutput},
) where {T <: SimulationModel}
    sim_inputs = get_simulation_inputs(sim)
    cache = SimCache(system_mass_matrix!, sim_inputs)
    function equations()
        dx = zeros(length(x0))
        system_mass_matrix!(dx, x0, nothing, sim_inputs, cache, REST_TIME)
        return dx
    end

    wrappers = [_get_input_device(sim_inputs, x0, input) for input in inputs]
    output_functions = [_output_function(sim, x0, output) for output in outputs]
    evaluate_outputs(x::Vector{U}) where {U} = U[f(x) for f in output_functions]
    _warn_active_limits(sim_inputs, x0)
    for (wrapper, input) in zip(wrappers, inputs)
        _warn_input_without_effect(wrapper, sim_inputs, x0, input.signal)
    end

    # Jacobian blocks: J and F for the equations, H and G for the outputs, by variables and inputs
    J = get_jacobian(T, sim_inputs, x0, false).Jv
    _check_voltage_equations(J, sim_inputs)
    H = ForwardDiff.jacobian(evaluate_outputs, x0)
    F = zeros(length(x0), length(inputs))
    G = zeros(length(outputs), length(inputs))
    h = INPUT_DIFFERENCE_STEP
    for (k, (wrapper, input)) in enumerate(zip(wrappers, inputs))
        (f_up, y_up), (f_down, y_down) = map((h, -h)) do step
            _with_input_offset(wrapper, input.signal, step) do
                (equations(), evaluate_outputs(x0))
            end
        end
        F[:, k] .= (f_up .- f_down) ./ 2h
        G[:, k] .= (y_up .- y_down) ./ 2h
    end

    names = _variable_names(sim_inputs)
    mass = LinearAlgebra.diag(get_mass_matrix(sim_inputs))
    system = _reduce_linear_system(J, F, H, mass, names)
    H_alg = H[:, system.alg]
    return LinearModel(
        system.A,
        system.B,
        H[:, system.diff] + H_alg * system.dy_dx,
        G + H_alg * system.dy_du,
        names[system.diff],
        inputs,
        outputs,
        (x = x0[system.diff], y = evaluate_outputs(x0)),
    )
end

"""
    frequency_response(m::LinearModel, ω::AbstractVector{Float64})

Return the transfer function ``C (jωI - A)^{-1} B + D`` of the model at the frequencies `ω`, in rad/s.
The element `[i, j, k]` goes from input `j` to output `i` at `ω[k]`, in the units of the output over the
units of the input. Multiply a frequency in Hz by `2π` first.

The response is not finite or is very large at `ω = 0` if the model has a zero eigenvalue.
"""
function frequency_response(m::LinearModel, ω::AbstractVector{Float64})
    # The Hessenberg form makes each shifted solve O(n^2)
    A = LinearAlgebra.hessenberg(m.A)
    response = Array{ComplexF64, 3}(undef, size(m.D)..., length(ω))
    for (k, ω_k) in enumerate(ω)
        response[:, :, k] .= m.D .- m.C * ((A - im * ω_k * LinearAlgebra.I) \ m.B)
    end
    return response
end

_dead_bands(reactive::PSY.ReactiveOuterBESSController) =
    if PSY.get_FL_Q(reactive) == 2
        (V_ref = (-PSY.get_db_q(reactive), PSY.get_db_q(reactive)),)
    else
        (;)
    end

_dead_bands(control::PSY.ActiveRenewableControllerAD) =
    _uses_plant(control) ? (ω_ref = PSY.get_fdbd_pnts(control),) : (;)

function _dead_bands(control::PSY.ReactiveRenewableControllerAD)
    _uses_plant(control) || return (;)
    return (V_ref = PSY.get_dbd_pnts(control), Q_ref = PSY.get_dbd_pnts(control))
end
