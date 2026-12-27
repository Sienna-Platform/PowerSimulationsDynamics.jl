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

_apply_event!(terms, ::LoadTrip, ixs, ::Float64) =
    foreach(series -> series[ixs] .= 0.0, values(terms))
_apply_event!(terms, pert::LoadChange, ixs, base_power_conversion::Float64) =
    terms[_load_signals(pert.device)[pert.signal]][ixs] .=
        pert.ref_value * base_power_conversion

# Terms of a load at the times `ts` in per unit on the system base, with its LoadChange and
# LoadTrip.
function _get_load_term_series(res::SimulationResults, ld::PSY.ElectricLoad, ts)
    base_power_conversion = PSY.get_base_power(ld) / PSY.get_base_power(get_system(res))
    connected = PSY.get_available(ld)
    terms = Dict(
        term => fill(connected ? value * base_power_conversion : 0.0, length(ts)) for
        (term, value) in _load_terms(ld)
    )
    for pert in _get_events(pert -> _is_load_event(pert, ld), res)
        ixs = _first_index_after(ts, pert.time):length(ts)
        _apply_event!(terms, pert, ixs, base_power_conversion)
    end
    return terms
end

"""
Function to obtain the output current time series of a constant power load.

"""
function compute_output_current(
    res::SimulationResults,
    device::ConstantPowerLoads,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    #TODO: We should dispatch this using the ZipLoad model that we have, but that would
    #      require to properly have access to it in the SimResults.
    ts, _ = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)

    V_mag = sqrt.(V_R .^ 2 + V_I .^ 2)
    terms = _get_load_term_series(res, device, ts)
    P, Q = terms[:P_power], terms[:Q_power]
    I_R = similar(V_mag)
    I_I = similar(V_mag)

    # Constant Power
    I_R = (P .* V_R + Q .* V_I) ./ V_mag .^ 2
    I_I = (P .* V_I - Q .* V_R) ./ V_mag .^ 2

    return ts, I_R, I_I
end

"""
Function to obtain the output current time series of a ExponentialLoad model. 

"""
function compute_output_current(
    res::SimulationResults,
    device::PSY.ExponentialLoad,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    #TODO: We should dispatch this using the ZipLoad model that we have, but that would
    #      require to properly have access to it in the SimResults.
    ts, _ = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)

    V0 = get_load_V_ref(res.operating_point, PSY.get_bus(device))
    V_mag = sqrt.(V_R .^ 2 + V_I .^ 2)
    terms = _get_load_term_series(res, device, ts)
    P, Q = terms[:P_power], terms[:Q_power]
    α = PSY.get_alpha(device)
    β = PSY.get_beta(device)

    I_R =
        P .* V_R .* (V_mag .^ (α - 2.0) ./ V0^α) + Q .* V_I .* (V_mag .^ (β - 2.0) ./ V0^β)
    I_I =
        P .* V_I .* (V_mag .^ (α - 2.0) ./ V0^α) - Q .* V_R .* (V_mag .^ (β - 2.0) ./ V0^β)

    return ts, I_R, I_I
end

"""
Function to obtain the output current time series of a load with constant power, current and impedance.

"""
function compute_output_current(
    res::SimulationResults,
    device::ZIPLoads,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    #TODO: We should dispatch this using the ZipLoad model that we have, but that would
    #      require to properly have access to it in the SimResults.
    ts, _ = _post_proc_state_series(res.solution, 1, dt, unique_timestamps)

    V0 = get_load_V_ref(res.operating_point, PSY.get_bus(device))
    V_mag = sqrt.(V_R .^ 2 + V_I .^ 2)
    terms = _get_load_term_series(res, device, ts)
    P_power, Q_power = terms[:P_power], terms[:Q_power]
    P_current, Q_current = terms[:P_current], terms[:Q_current]
    P_impedance, Q_impedance = terms[:P_impedance], terms[:Q_impedance]

    I_R_impedance = (1.0 / V0)^2 .* (P_impedance .* V_R + Q_impedance .* V_I)
    I_I_impedance = (1.0 / V0)^2 .* (P_impedance .* V_I - Q_impedance .* V_R)
    I_R_current = (1.0 / V0) .* (P_current .* V_R + Q_current .* V_I) ./ V_mag
    I_I_current = (1.0 / V0) .* (P_current .* V_I - Q_current .* V_R) ./ V_mag
    I_R_power = (P_power .* V_R + Q_power .* V_I) ./ V_mag .^ 2
    I_I_power = (P_power .* V_I - Q_power .* V_R) ./ V_mag .^ 2

    I_R = I_R_power + I_R_current + I_R_impedance
    I_I = I_I_power + I_I_current + I_I_impedance

    return ts, I_R, I_I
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
Function to obtain the current time series that a FixedAdmittance takes from its bus.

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
