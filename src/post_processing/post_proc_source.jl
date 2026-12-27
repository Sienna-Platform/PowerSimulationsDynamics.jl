_check_source(::PSY.Source, ::String) = nothing
_check_source(::PSY.StaticInjection, name::String) =
    error("Device $(name) is not a Source.")
_check_source(::Nothing, name::String) = error("Device $(name) not found in the system")

_new_source_value(::Perturbation, ::String, ::Symbol) = nothing
_new_source_value(pert::SourceBusVoltageChange, name::String, signal::Symbol) =
    PSY.get_name(pert.device) == name && pert.signal === signal ? pert.ref_value : nothing

# `initial_value`, then the value of each SourceBusVoltageChange of the source
function _source_reference_series(res::SimulationResults, name, signal, initial_value, ts)
    series = fill(initial_value, length(ts))
    for (time, pert) in get_changes(res)
        value = _new_source_value(pert, name, signal)
        isnothing(value) || (series[_first_index_after(ts, time):end] .= value)
    end
    return series
end

"""
Function to obtain voltage and output currents for a source. It receives the simulation resutls and 
    an optional argument of the time step of the results.
"""
function post_proc_source_voltage_current_series(
    res::SimulationResults,
    name::String,
    dt = nothing,
    unique_timestamps = true,
)
    system = get_system(res)
    bus_lookup = get_bus_lookup(res)
    n_buses = length(bus_lookup)
    solution = res.solution
    device = PSY.get_component(PSY.StaticInjection, system, name)
    _check_source(device, name)

    base_conversion = PSY.get_base_power(system) / PSY.get_base_power(device)
    R_th = PSY.get_R_th(device, u"CU") * base_conversion
    X_th = PSY.get_X_th(device, u"CU") * base_conversion
    Z_sq = R_th^2 + X_th^2

    bus_ix = _get_bus_index(res, PSY.get_number(PSY.get_bus(device)))

    ts, Vb_R, Vb_I =
        post_proc_voltage_series(
            solution,
            bus_ix,
            n_buses,
            _sample_times(dt),
            unique_timestamps,
        )

    V0, θ0 = PSY.get_internal_voltage(device, u"CU"), PSY.get_internal_angle(device)
    Vt = _source_reference_series(res, name, :V_ref, V0, ts)
    θt = _source_reference_series(res, name, :θ_ref, θ0, ts)
    Vs_R, Vs_I = Vt .* cos.(θt), Vt .* sin.(θt)

    I_R = R_th * (Vs_R .- Vb_R) / Z_sq + X_th * (Vs_I .- Vb_I) / Z_sq
    I_I = R_th * (Vs_I .- Vb_I) / Z_sq - X_th * (Vs_R .- Vb_R) / Z_sq

    return ts, Vs_R, Vs_I, I_R, I_I
end

"""
Function to obtain output real current for a source. It receives the simulation results,
the Source name and an optional argument of the time step of the results.

"""
function get_source_real_current_series(
    res::SimulationResults,
    name::String,
    dt = nothing,
    unique_timestamps = true,
)
    ts, _, _, I_R, _ =
        post_proc_source_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, I_R
end

"""
Function to obtain output imaginary current for a source. It receives the simulation results,
the Source name and an optional argument of the time step of the results.

"""
function get_source_imaginary_current_series(
    res::SimulationResults,
    name::String,
    dt = nothing,
    unique_timestamps = true,
)
    ts, _, _, _, I_I =
        post_proc_source_voltage_current_series(res, name, dt, unique_timestamps)
    return ts, I_I
end

"""
Function to obtain the output current time series of a PeriodicVariableSource model out of the DAE Solution. It receives the simulation inputs,
the dynamic device and bus voltage. It is dispatched for device type to compute the specific current.
compute_output_current(::SimulationResults, ::PeriodicVariableSource, ::Vector{Float64}, ::Vector{Float64}, ::Nothing)
"""
function compute_output_current(
    res::SimulationResults,
    dynamic_device::PSY.PeriodicVariableSource,
    V_R::Vector{Float64},
    V_I::Vector{Float64},
    dt::Union{Nothing, Float64, Vector{Float64}},
    unique_timestamps::Bool,
)
    name = PSY.get_name(dynamic_device)
    ts, Vt_internal = post_proc_state_series(res, (name, :Vt), dt, unique_timestamps)
    _, θt_internal = post_proc_state_series(res, (name, :θt), dt, unique_timestamps)

    Vr_internal = Vt_internal .* cos.(θt_internal)
    Vi_internal = Vt_internal .* sin.(θt_internal)

    base_conversion =
        PSY.get_base_power(get_system(res)) / PSY.get_base_power(dynamic_device)
    R_th = PSY.get_R_th(dynamic_device) * base_conversion
    X_th = PSY.get_X_th(dynamic_device) * base_conversion
    Z_sq = R_th^2 + X_th^2

    I_R = R_th * (Vr_internal .- V_R) / Z_sq + X_th * (Vi_internal .- V_I) / Z_sq
    I_I = R_th * (Vi_internal .- V_I) / Z_sq - X_th * (Vr_internal .- V_R) / Z_sq

    return ts, I_R, I_I
end
