# Evaluation of one device on its own, with its inputs and outputs

"""
    struct ControlInput
        device::String
        signal::Symbol
    end

A control signal of a dynamic device, used as an input by [`InputSignal`](@ref) and [`linearize`](@ref).
For a vector `v` of tuples `(device, signal)`, `ControlInput.(v)` gives the vector of inputs.

# Arguments:

- `device::String` : Name of the dynamic device
- `signal::Symbol` : Any of the signals below that the controls of the device use. All are in per unit.
    - `:V_ref`: Voltage reference. The field voltage when the AVR is `AVRFixed`.
    - `:P_ref`: Active power reference, on the base power of the device. `DEGOV1`, `SteamTurbineGov1` and `HydroTurbineGov` compare it with the speed, so there it is the power times the droop. For `IEEETurbineGov1` it is a valve position: the power divided by `K1 + K3 + K5 + K7`. `GeneralGovModel` and `GGOV3` compare it with the speed too: it is the droop signal of `Rselect` times the droop `R`, on the rating of the turbine. For `HYG3`, `HYGOV4` and `HYGOVR` it is the gate or the power times the droop.
    - `:Q_ref`: Reactive power reference, on the base power of the device.
    - `:ω_ref`: Frequency reference, on the system frequency.
    - `:τm`: Mechanical torque after the turbine governor, on the base power of the device.
    - `:V_pss`: Output of the power system stabilizer.
    - `:Vf`: Field voltage after the AVR.
"""
struct ControlInput
    device::String
    signal::Symbol
end
ControlInput(input::Tuple{AbstractString, Symbol}) = ControlInput(input...)

"""
    struct ControlOutput
        component::String
        signal::Symbol
    end

An output of the linear model of [`linearize`](@ref), or the condition of a [`StateEvent`](@ref).
For a vector `v` of tuples `(component, signal)`, `ControlOutput.(v)` gives the vector of outputs.

# Arguments:

- `component::String` : Name of a dynamic device, a branch or a bus
- `signal::Symbol` : Signal of the component. All are in per unit, except the angles, in rad.
    - Any state of a dynamic device or dynamic branch, in the units of its model.
    - `:Vm`, `:θ`: Voltage magnitude and angle of a bus. The angle is in the network frame, which turns at the frequency of the system. [`linearize`](@ref) gives `NaN` for a bus without voltage, because they have no slope at zero.
    - `:Im`: Current magnitude in the series element of a static or dynamic branch, on the system base power. With a tap ratio, it is the current at the `to` bus. [`linearize`](@ref) gives zeros for a tripped branch, and `NaN` for another branch without current, because the magnitude has no slope at zero.
    - `:P`, `:Q`: Power that a dynamic device injects, on the system base power.
    - `:Vf`, `:τm`: Field voltage and mechanical torque that the machine and the shaft of a generator receive, with the inputs `:Vf` and `:τm` included.
    - `:ω`: Speed of a generator, or frequency of the outer control of an inverter.
"""
struct ControlOutput
    component::String
    signal::Symbol
end
ControlOutput(output::Tuple{AbstractString, Symbol}) = ControlOutput(output...)
Base.convert(::Type{ControlOutput}, output::Tuple) = ControlOutput(output)

function _with_input_offset(f, wrapper::DynamicWrapper, signal::Symbol, step::Float64)
    offsets = get_input_offsets(wrapper)
    value = getproperty(offsets, signal)
    setproperty!(offsets, signal, value + step)
    try
        return f()
    finally
        setproperty!(offsets, signal, value)
    end
end

"""
Evaluate the model of one device at the state vector `x` of the system. Returns the state
equations, the current injection in system per unit and the inner variables. `inputs` are the inputs
or the results of the simulation. A model with a delay reads its `history` before the time `t`.
"""
function _evaluate_device(
    wrapper::DynamicWrapper,
    inputs,
    x::AbstractVector{T};
    history = (p, t; idxs) -> x[idxs],
    t = 0.0,
) where {T <: ACCEPTED_REAL_TYPES}
    ω_ix = get_global_vars_update_pointers(inputs)[GLOBAL_VAR_SYS_FREQ_INDEX]
    global_vars = [iszero(ω_ix) ? one(T) : x[ω_ix]]
    ix_range = get_ix_range(wrapper)
    bus_ix = get_bus_ix(wrapper)
    ode = zeros(T, length(ix_range))
    current_r, current_i = zeros(T, 1), zeros(T, 1)
    inner_vars = zeros(T, length(get_inner_vars_index(wrapper)))
    device!(
        view(x, ix_range),
        ode,
        x[bus_ix],
        x[bus_ix + get_bus_count(inputs)],
        current_r,
        current_i,
        global_vars,
        inner_vars,
        wrapper,
        history,
        t,
    )
    return (ode = ode, current = [current_r[1], current_i[1]], inner_vars = inner_vars)
end

# Step of the central differences of `linearize`, in per unit
const INPUT_DIFFERENCE_STEP = 1e-4

# The large steps leave a dead band or the saturated region of a limiter
const INPUT_PROBE_STEPS =
    (INPUT_DIFFERENCE_STEP, -INPUT_DIFFERENCE_STEP, 1e-2, -1e-2, 1.0, -1.0, 1e2, -1e2)

"""
First of `steps` in a signal that changes the equations of the device, or `nothing`
if none does.
"""
function _first_effective_step(
    wrapper::DynamicWrapper,
    inputs::SimulationInputs,
    x::Vector{Float64},
    signal::Symbol,
    steps = INPUT_PROBE_STEPS,
)
    base = _evaluate_device(wrapper, inputs, x)
    for step in steps
        moved = _with_input_offset(wrapper, signal, step) do
            _evaluate_device(wrapper, inputs, x)
        end
        moved.ode == base.ode && moved.current == base.current || return step
    end
    return nothing
end

function _check_not_tripped(wrapper::DynamicWrapper)
    get_connection_status(wrapper) < 1.0 || return
    throw(
        IS.ConflictingInputsError(
            "$(PSY.get_name(wrapper)) tripped during the run, so it has no inputs and outputs. Remove it from the `inputs` and `outputs`.",
        ),
    )
end

function _get_input_device(
    inputs::SimulationInputs,
    x::Vector{Float64},
    input::ControlInput,
)
    wrappers = get_dynamic_injectors(inputs)
    ix = findfirst(w -> PSY.get_name(w) == input.device, wrappers)
    if isnothing(ix)
        names = join(PSY.get_name.(wrappers), ", ")
        throw(
            IS.ConflictingInputsError(
                "Dynamic device $(input.device) not found. The dynamic devices are: $names",
            ),
        )
    end
    wrapper = wrappers[ix]
    _check_not_tripped(wrapper)
    is_used(signal) = !isnothing(_first_effective_step(wrapper, inputs, x, signal))
    if input.signal ∉ CONTROL_SIGNALS || !is_used(input.signal)
        valid = join(repr.(filter(is_used, CONTROL_SIGNALS)), ", ")
        throw(
            IS.ConflictingInputsError(
                "$(input.device) does not use the input $(repr(input.signal)), or a saturated controller hides it. Its valid inputs are: $valid",
            ),
        )
    end
    return wrapper
end

_inner_outputs(::PSY.DynamicInjection, inner_vars) = (;)
_inner_outputs(::PSY.DynamicGenerator, inner_vars) =
    (Vf = inner_vars[Vf_var], τm = inner_vars[τm_var])

# Outer controls without a frequency leave ω_oc_var at zero
function _inner_outputs(::PSY.DynamicInverter, inner_vars)
    ω = inner_vars[ω_oc_var]
    return iszero(ω) ? (;) : (ω = ω,)
end

function _device_outputs(wrapper::DynamicWrapper, inputs::SimulationInputs, x)
    device = _evaluate_device(wrapper, inputs, x)
    bus_ix = get_bus_ix(wrapper)
    V_R, V_I = x[bus_ix], x[bus_ix + get_bus_count(inputs)]
    I_R, I_I = device.current
    return (
        P = V_R * I_R + V_I * I_I,
        Q = V_I * I_R - V_R * I_I,
        _inner_outputs(get_device(wrapper), device.inner_vars)...,
    )
end
