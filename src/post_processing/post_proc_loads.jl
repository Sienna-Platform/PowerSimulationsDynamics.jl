"""
Function to obtain the output current time series of a 5th Order Induction Machine model out of the DAE Solution. 
It receives the simulation inputs, the dynamic device and bus voltage. 

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.SingleCageInductionMachine,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    #Obtain Data
    sys = get_system(res)
    name = PSY.get_name(dynamic_device)
    Sbase = PSY.get_base_power(sys)
    basepower = PSY.get_base_power(dynamic_device)
    base_power_ratio = basepower / Sbase

    #Get parameters
    X_ls = PSY.get_X_ls(dynamic_device)
    X_lr = PSY.get_X_lr(dynamic_device)
    X_ad = PSY.get_X_ad(dynamic_device)
    X_aq = PSY.get_X_aq(dynamic_device)
    B_sh = PSY.get_B_shunt(dynamic_device)

    #voltages in Stator
    v_qs = V_I
    v_ds = V_R

    # Read states
    ts, ψ_qs = post_proc_state_series(res, (name, :ψ_qs), dt, unique_timestamps)
    _, ψ_ds = post_proc_state_series(res, (name, :ψ_ds), dt, unique_timestamps)
    _, ψ_qr = post_proc_state_series(res, (name, :ψ_qr), dt, unique_timestamps)
    _, ψ_dr = post_proc_state_series(res, (name, :ψ_dr), dt, unique_timestamps)

    #Additional Fluxes 
    ψ_mq = X_aq * (ψ_qs / X_ls + ψ_qr / X_lr) # (4.14-15) in Krause
    ψ_md = X_ad * (ψ_ds / X_ls + ψ_dr / X_lr) # (4.14-16) in Krause

    # Stator motor currents in QD 
    i_qs = 1 / X_ls * (ψ_qs - ψ_mq) # (4.14-1) in Krause
    i_ds = 1 / X_ls * (ψ_ds - ψ_md) # (4.14-2) in Krause

    I_R = -base_power_ratio * (i_ds - v_qs * B_sh)
    I_I = -base_power_ratio * (i_qs + v_ds * B_sh)

    return ts, I_R, I_I
end

"""
Function to obtain the output current time series of a 3th Order Induction Machine model out of the DAE Solution. 
It receives the simulation inputs, the dynamic device and bus voltage. 

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.SimplifiedSingleCageInductionMachine,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    #Obtain Data
    sys = get_system(res)
    name = PSY.get_name(dynamic_device)
    Sbase = PSY.get_base_power(sys)
    basepower = PSY.get_base_power(dynamic_device)
    base_power_ratio = basepower / Sbase

    # Get Parameters
    R_s = PSY.get_R_s(dynamic_device)
    X_m = PSY.get_X_m(dynamic_device)
    B_sh = PSY.get_B_shunt(dynamic_device)
    X_rr = PSY.get_X_rr(dynamic_device)
    X_p = PSY.get_X_p(dynamic_device)

    # Read states
    ts, ψ_qr = post_proc_state_series(res, (name, :ψ_qr), dt, unique_timestamps)
    _, ψ_dr = post_proc_state_series(res, (name, :ψ_dr), dt, unique_timestamps)

    # voltages in QD 
    v_qs = V_I
    v_ds = V_R

    # Stator currents in QD, with the reactances at nominal frequency
    i_qs =
        1 / (R_s^2 + X_p^2) * (
            (R_s * v_qs - X_p * v_ds) -
            (R_s * X_m / X_rr * ψ_dr + X_p * X_m / X_rr * ψ_qr)
        )
    i_ds =
        1 / (R_s^2 + X_p^2) * (
            (R_s * v_ds + X_p * v_qs) -
            (-R_s * X_m / X_rr * ψ_qr + X_p * X_m / X_rr * ψ_dr)
        )

    I_R = -base_power_ratio * (i_ds - v_qs * B_sh)
    I_I = -base_power_ratio * (i_qs + v_ds * B_sh)

    return ts, I_R, I_I
end

"""
Function to obtain the output current time series of an ActiveConstantPowerLoad.

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.ActiveConstantPowerLoad,
    ::Vector{Float64},
    ::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(dynamic_device)
    ratio = PSY.get_base_power(dynamic_device) / PSY.get_base_power(get_system(res))
    ts, ir_filter = post_proc_state_series(res, (name, :ir_filter), dt, unique_timestamps)
    _, ii_filter = post_proc_state_series(res, (name, :ii_filter), dt, unique_timestamps)
    return ts, -ratio * ir_filter, -ratio * ii_filter
end

"""
Function to obtain the output current time series of a DynamicExponentialLoad.

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.DynamicExponentialLoad,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(dynamic_device)
    system = get_system(res)
    ts, x_p = post_proc_state_series(res, (name, :x_p), dt, unique_timestamps)
    _, x_q = post_proc_state_series(res, (name, :x_q), dt, unique_timestamps)
    device = PSY.get_component(PSY.StaticInjection, system, name)
    start = _get_load_references(device, get_operating_point(res))
    P0, Q0, V0 = (
        _reference_series(res, name, signal, start[signal], ts) for
        signal in (:P_ref, :Q_ref, :V_ref)
    )
    currents =
        _exponential_load_current.(
            Ref(dynamic_device),
            P0,
            Q0,
            V0,
            x_p,
            x_q,
            V_R,
            V_I,
        )
    ratio = PSY.get_base_power(dynamic_device) / PSY.get_base_power(system)
    return ts, -ratio .* first.(currents), -ratio .* last.(currents)
end

"""
Function to obtain the output current time series of a CSVGN1.

"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.CSVGN1,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(dynamic_device)
    ts, thy = post_proc_state_series(res, (name, :thy), dt, unique_timestamps)
    Sbase = PSY.get_base_power(get_system(res))
    Mbase = PSY.get_base_power(dynamic_device)
    # The output of the thyristor block of the model
    y_r = clamp.(thy, PSY.get_Rmin(dynamic_device) / Mbase, 1.0)
    Y = (PSY.get_CBase(dynamic_device) .- y_r .* Mbase) ./ Sbase
    return ts, Y .* V_I, -Y .* V_R
end

_is_load_event(::Perturbation, ::PSY.ElectricLoad) = false
_is_load_event(pert::Union{LoadChange, LoadTrip}, ld::PSY.ElectricLoad) =
    _load_key(pert.device) == _load_key(ld)

_get_term_container(wrapper::StaticLoadWrapper, ::PSY.ElectricLoad) = wrapper
_get_term_container(wrapper::StaticLoadWrapper, ::PSY.ExponentialLoad) =
    only(get_exp_params(wrapper))

# Apply an event to the wrapper of one load, and return if the load is connected after it.
_apply_load_event!(::StaticLoadWrapper, ::LoadTrip, ::PSY.System) = false
function _apply_load_event!(wrapper::StaticLoadWrapper, pert::LoadChange, sys::PSY.System)
    term = _get_load_signals(pert.device)[pert.signal]
    container = _get_term_container(wrapper, pert.device)
    setproperty!(container, term, _get_new_value(pert, sys))
    return true
end

"""
Function to obtain the current time series that a static load takes from its bus. It uses the load
model of the simulation, with the same reference voltage and the [`LoadChange`](@ref) and
[`LoadTrip`](@ref) of the load.

"""
function compute_output_current(
    res::SimulationResults,
    device::Union{ConstantPowerLoads, ZIPLoads, PSY.ExponentialLoad},
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, _ = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)
    I_R, I_I = zero(V_R), zero(V_I)
    bus = PSY.get_bus(device)
    bus_ix = _get_bus_index(res, PSY.get_number(bus))
    loads = PSY.ElectricLoad[device]
    wrapper = StaticLoadWrapper(bus, loads, get_operating_point(res), bus_ix)
    events = filter(((_, pert),) -> _is_load_event(pert, device), get_changes(res))
    first_ixs = [1; [_first_index_after(ts, time) for (time, _) in events]; length(ts) + 1]
    is_connected = true
    for n in 1:(length(events) + 1)
        if n > 1
            is_connected = _apply_load_event!(wrapper, last(events[n - 1]), get_system(res))
        end
        is_connected || continue
        for k in first_ixs[n]:(first_ixs[n + 1] - 1)
            # A load in a dead island has no current, also with constant power.
            iszero(V_R[k]) && iszero(V_I[k]) && continue
            mdl_zip_load!(V_R[k], V_I[k], view(I_R, k:k), view(I_I, k:k), wrapper)
        end
    end
    # The model gives the current into the network.
    return ts, .-I_R, .-I_I
end

"""
Function to obtain the current time series that a SwitchedAdmittance takes from its bus.

"""
function compute_output_current(
    res::SimulationResults,
    device::PSY.SwitchedAdmittance,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    n_buses = length(get_bus_lookup(res))
    ts, _, _ = post_proc_voltage_series(res.solution, 1, n_buses, dt, unique_timestamps)
    P, Q = _get_shunt_power(device)
    return ts, P .* V_R .+ Q .* V_I, P .* V_I .- Q .* V_R
end

"""
Function to obtain the current time series that a FixedAdmittance takes from its bus. After a
[`NetworkSwitch`](@ref), it counts as it is in the `System`.

"""
function compute_output_current(
    res::SimulationResults,
    device::PSY.FixedAdmittance,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    ts, _ = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)
    G, B = reim(PSY.get_Y(device))
    return ts, G .* V_R .- B .* V_I, G .* V_I .+ B .* V_R
end
