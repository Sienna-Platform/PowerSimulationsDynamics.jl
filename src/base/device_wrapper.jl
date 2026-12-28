get_inner_vars_count(::PSY.DynamicGenerator) = GEN_INNER_VARS_SIZE
get_inner_vars_count(::PSY.DynamicInverter) = INV_INNER_VARS_SIZE
get_inner_vars_count(::PSY.PeriodicVariableSource) = 0
get_inner_vars_count(::PSY.SingleCageInductionMachine) = 0
get_inner_vars_count(::PSY.SimplifiedSingleCageInductionMachine) = 0
get_inner_vars_count(::PSY.CSVGN1) = 0
get_inner_vars_count(::PSY.AggregateDistributedGenerationA) = 0
get_inner_vars_count(::PSY.ActiveConstantPowerLoad) = 0
get_inner_vars_count(::PSY.DynamicExponentialLoad) = 0

index(::Type{<:PSY.TurbineGovernorDynamics}) = 1
index(::Type{<:PSY.PowerSystemStabilizerDynamics}) = 2
index(::Type{<:PSY.SynchronousMachineDynamics}) = 3
index(::Type{<:PSY.Shaft}) = 4
index(::Type{<:PSY.ExcitationSystemDynamics}) = 5

index(::Type{<:PSY.DCSource}) = 1
index(::Type{<:PSY.ReferenceFrameRotation}) = 2
index(::Type{<:OuterControl}) = 3
index(::Type{<:PSY.InnerControl}) = 4
index(::Type{<:PSY.Converter}) = 5
index(::Type{<:PSY.Filter}) = 6

get_delays(::PSY.DynamicInjection) = nothing
get_delays(
    dynamic_injector::PSY.DynamicGenerator{M, S, A, PSY.DEGOV, P},
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    P <: PSY.PowerSystemStabilizerDynamics,
} =
    Float64[PSY.get_Td(PSY.get_turbine_governor_dynamics(dynamic_injector))]
# Without a delay, these also work with a ResidualModel and in the small signal analysis.
function get_delays(
    dynamic_injector::PSY.DynamicGenerator{M, S, A, TG, P},
) where {
    M <: PSY.SynchronousMachineDynamics,
    S <: PSY.Shaft,
    A <: PSY.ExcitationSystemDynamics,
    TG <: Union{PSY.DEGOV1, PSY.GeneralGovModel},
    P <: PSY.PowerSystemStabilizerDynamics,
}
    delay = _get_delay(PSY.get_turbine_governor_dynamics(dynamic_injector))
    return iszero(delay) ? nothing : Float64[delay]
end
_get_delay(tg::PSY.DEGOV1) = PSY.get_Td(tg)
_get_delay(tg::PSY.GeneralGovModel) = PSY.get_T_eng(tg)

"""
Values added to the control signals of a device. One field for each entry of `CONTROL_SIGNALS`.
"""
Base.@kwdef mutable struct InputOffsets
    V_ref::Float64 = 0.0
    ω_ref::Float64 = 0.0
    P_ref::Float64 = 0.0
    Q_ref::Float64 = 0.0
    τm::Float64 = 0.0
    V_pss::Float64 = 0.0
    Vf::Float64 = 0.0
end

"""
Hold of the measured frequency of a device while the voltage of its bus is too low and for a delay
after it, with the held frequency in per unit. `end_time` is the end of the delay, and `Inf` without
a delay.
"""
Base.@kwdef mutable struct FrequencyHold
    is_active::Bool = false
    ω::Float64 = 1.0
    end_time::Float64 = Inf
end

"""
An [`InputSignal`](@ref) of the simulation, with the offset that it sets and the number of its
jumps that already happened.
"""
mutable struct ActiveSignal
    const offsets::InputOffsets
    const signal::Symbol
    const f::Function
    const times::Vector{Float64}
    n_jumps::Int
end

# Until its event, a jump keeps the value before it, also when a solver step ends at its time
function _signal_value(active::ActiveSignal, t)
    next = active.n_jumps + 1
    if next <= length(active.times) && t >= active.times[next]
        return active.f(prevfloat(active.times[next]))
    end
    # The event of a jump can come earlier by a rounding error
    if next > 1 && 0.0 < active.times[next - 1] - t <= EVENT_TIME_TOLERANCE
        return active.f(active.times[next - 1])
    end
    return active.f(t)
end

"""
Wraps [`PowerSystems.DynamicInjection`](@extref) devices from [`PowerSystems.jl`](https://sienna-platform.github.io/PowerSystems.jl/stable/) to handle changes in controls and connection
status, and allocate the required indexes of the state space.
"""
struct DynamicWrapper{T <: PSY.DynamicInjection}
    device::T
    system_base_power::Float64
    system_base_frequency::Float64
    static_type::Type{<:PSY.StaticInjection}
    bus_category::Type{<:BusCategory}
    connection_status::Base.RefValue{Float64}
    V_ref::Base.RefValue{Float64}
    ω_ref::Base.RefValue{Float64}
    P_ref::Base.RefValue{Float64}
    Q_ref::Base.RefValue{Float64}
    input_offsets::InputOffsets
    frequency_hold::FrequencyHold
    voltage_lag_time::Float64
    inner_vars_index::Vector{Int}
    ix_range::Vector{Int}
    ode_range::Vector{Int}
    bus_ix::Int
    global_index::Base.ImmutableDict{Symbol, Int}
    component_state_mapping::Base.ImmutableDict{Int, Vector{Int}}
    input_port_mapping::Base.ImmutableDict{Int, Vector{Int}}
    ext::Dict{String, Any}

    function DynamicWrapper(
        device::T,
        system_base_power::Float64,
        system_base_frequency::Float64,
        static_type::Type{<:PSY.StaticInjection},
        bus_category::Type{<:BusCategory},
        connection_status::Base.RefValue{Float64},
        V_ref::Base.RefValue{Float64},
        ω_ref::Base.RefValue{Float64},
        P_ref::Base.RefValue{Float64},
        Q_ref::Base.RefValue{Float64},
        inner_vars_index,
        ix_range,
        ode_range,
        bus_ix::Int,
        global_index::Base.ImmutableDict{Symbol, Int},
        component_state_mapping::Base.ImmutableDict{Int, Vector{Int}},
        input_port_mapping::Base.ImmutableDict{Int, Vector{Int}},
        ext::Dict{String, Any},
    ) where {T <: PSY.DynamicInjection}
        is_valid(device)
        _check_measurement_time(device)

        new{T}(
            device,
            system_base_power,
            system_base_frequency,
            static_type,
            bus_category,
            connection_status,
            V_ref,
            ω_ref,
            P_ref,
            Q_ref,
            InputOffsets(),
            FrequencyHold(),
            _read_lag_time(device),
            Vector{Int}(inner_vars_index),
            Vector{Int}(ix_range),
            Vector{Int}(ode_range),
            bus_ix,
            global_index,
            component_state_mapping,
            input_port_mapping,
            ext,
        )
    end
end

get_outer_control(d::PSY.DynamicInverter) =
    OuterControl(PSY.get_active_power_control(d), PSY.get_reactive_power_control(d))

_get_modeled_components(::PSY.DynamicInjection) = ()
_get_modeled_components(d::PSY.DynamicGenerator) = PSY.get_dynamic_components(d)
_get_modeled_components(d::PSY.DynamicInverter) = (
    PSY.get_converter(d),
    get_outer_control(d),
    PSY.get_inner_control(d),
    PSY.get_dc_source(d),
    PSY.get_reference_frame_rotation(d),
    PSY.get_filter(d),
)

function state_port_mappings(
    dynamic_device::T,
    device_states,
) where {T <: Union{PSY.DynamicGenerator, PSY.DynamicInverter}}
    component_state_mapping = Dict{Int, Vector{Int}}()
    input_port_mapping = Dict{Int, Vector{Int}}()
    for c in _get_modeled_components(dynamic_device)
        ix = index(typeof(c))
        component_state_mapping[ix] = _index_local_states(c, device_states)
        input_port_mapping[ix] = _index_port_mapping!(c, device_states)
    end
    return (component_state_mapping, input_port_mapping)
end

function state_port_mappings(dynamic_device::PSY.DynamicInjection, device_states)
    component_state_mapping = Dict{Int, Vector{Int}}()
    input_port_mapping = Dict{Int, Vector{Int}}()
    return (component_state_mapping, input_port_mapping)
end

"""
Wrapper of the same device with set points of its own, without input signals and not tripped.
"""
_copy_with_connection(wrapper::DynamicWrapper) = DynamicWrapper(
    wrapper.device,
    wrapper.system_base_power,
    wrapper.system_base_frequency,
    wrapper.static_type,
    wrapper.bus_category,
    Ref(1.0),
    Ref(wrapper.V_ref[]),
    Ref(wrapper.ω_ref[]),
    Ref(wrapper.P_ref[]),
    Ref(wrapper.Q_ref[]),
    wrapper.inner_vars_index,
    wrapper.ix_range,
    wrapper.ode_range,
    wrapper.bus_ix,
    wrapper.global_index,
    wrapper.component_state_mapping,
    wrapper.input_port_mapping,
    wrapper.ext,
)

function DynamicWrapper(
    device::T,
    dynamic_device::D,
    op::OperatingPoint,
    bus_ix::Int,
    ix_range,
    ode_range,
    inner_var_range,
    sys_base_power,
    sys_base_freq,
) where {T <: PSY.StaticInjection, D <: PSY.DynamicInjection}
    device_states = _get_states(dynamic_device)

    component_state_mapping, input_port_mapping =
        state_port_mappings(dynamic_device, device_states)

    ω_ref = _frequency_ref_pu(dynamic_device, sys_base_freq)

    return DynamicWrapper(
        dynamic_device,
        sys_base_power,
        sys_base_freq,
        T,
        BUS_MAP[PSY.get_bustype(PSY.get_bus(device))],
        Base.Ref(1.0),
        Base.Ref(_start_V_ref(dynamic_device, device, op, sys_base_power)),
        Base.Ref(ω_ref),
        Base.Ref(_start_P_ref(dynamic_device, device, op)),
        Base.Ref(_start_Q_ref(dynamic_device, device, op, ω_ref)),
        inner_var_range,
        ix_range,
        ode_range,
        bus_ix,
        Base.ImmutableDict(
            sort!(device_states .=> ix_range; by = x -> x.second, rev = true)...,
        ),
        if isempty(component_state_mapping)
            Base.ImmutableDict{Int, Vector{Int}}()
        else
            Base.ImmutableDict(component_state_mapping...)
        end,
        if isempty(input_port_mapping)
            Base.ImmutableDict{Int, Vector{Int}}()
        else
            Base.ImmutableDict(input_port_mapping...)
        end,
        Dict{String, Any}(),
    )
end

function DynamicWrapper(
    device::PSY.ThermalStandard,
    dynamic_device::PSY.AggregateDistributedGenerationA,
    op::OperatingPoint,
    bus_ix::Int,
    ix_range,
    ode_range,
    inner_var_range,
    sys_base_power,
    sys_base_freq,
)
    device_states = _get_states(dynamic_device)

    component_state_mapping, input_port_mapping =
        state_port_mappings(dynamic_device, device_states)
    @warn "Under/over voltage tripping and under/over frequency tripping are not yet implemented for AggregateDistributedGenerationA!"
    _warn_measurement_range(dynamic_device, sys_base_freq)

    return DynamicWrapper(
        dynamic_device,
        sys_base_power,
        sys_base_freq,
        PSY.ThermalStandard,
        BUS_MAP[PSY.get_bustype(PSY.get_bus(device))],
        Base.Ref(1.0),
        Base.Ref(_start_V_ref(dynamic_device, device, op, sys_base_power)),
        Base.Ref(_frequency_ref_pu(dynamic_device, sys_base_freq)),
        Base.Ref(PSY.get_P_ref(dynamic_device)),
        Base.Ref(last(get_model_power(op, device))),
        inner_var_range,
        ix_range,
        ode_range,
        bus_ix,
        Base.ImmutableDict(
            sort!(device_states .=> ix_range; by = x -> x.second, rev = true)...,
        ),
        if isempty(component_state_mapping)
            Base.ImmutableDict{Int, Vector{Int}}()
        else
            Base.ImmutableDict(component_state_mapping...)
        end,
        if isempty(input_port_mapping)
            Base.ImmutableDict{Int, Vector{Int}}()
        else
            Base.ImmutableDict(input_port_mapping...)
        end,
        Dict{String, Any}(),
    )
end

function DynamicWrapper(
    device::PSY.Source,
    dynamic_device::D,
    op::OperatingPoint,
    bus_ix::Int,
    ix_range,
    ode_range,
    inner_var_range,
    sys_base_power,
    sys_base_freq,
) where {D <: PSY.DynamicInjection}
    device_states = _get_states(dynamic_device)
    static_base = PSY.get_base_power(device)
    dynamic_base = PSY.get_base_power(dynamic_device)
    IS.@assert_op PSY.get_X_th(dynamic_device) / dynamic_base ≈
                  PSY.get_X_th(device, u"CU") / static_base
    IS.@assert_op PSY.get_R_th(dynamic_device) / dynamic_base ≈
                  PSY.get_R_th(device, u"CU") / static_base

    return DynamicWrapper(
        dynamic_device,
        sys_base_power,
        sys_base_freq,
        PSY.Source,
        BUS_MAP[PSY.get_bustype(PSY.get_bus(device))],
        Base.Ref(1.0),
        Base.Ref(_start_V_ref(dynamic_device, device, op, sys_base_power)),
        Base.Ref(0.0),
        Base.Ref(0.0),
        Base.Ref(0.0),
        collect(inner_var_range),
        collect(ix_range),
        collect(ode_range),
        bus_ix,
        Base.ImmutableDict(Dict(device_states .=> ix_range)...),
        Base.ImmutableDict{Int, Vector{Int}}(),
        Base.ImmutableDict{Int, Vector{Int}}(),
        Dict{String, Any}(),
    )
end

function _index_local_states(component::PSY.DynamicComponent, device_states::Vector{Symbol})
    component_state_index = Vector{Int}(undef, PSY.get_n_states(component))
    component_states = PSY.get_states(component)
    for (ix, s) in enumerate(component_states)
        component_state_index[ix] = findfirst(x -> x == s, device_states)
    end
    return component_state_index
end

function _index_port_mapping!(
    component::PSY.DynamicComponent,
    device_states::Vector{Symbol},
)
    ports = Ports(component)
    index_component_inputs = Vector{Int}()
    for i in ports[:states]
        tmp = [(ix, var) for (ix, var) in enumerate(device_states) if var == i]
        isempty(tmp) && continue
        push!(index_component_inputs, tmp[1][1])
    end
    return index_component_inputs
end

get_device(wrapper::DynamicWrapper) = wrapper.device
get_bus_category(wrapper::DynamicWrapper) = wrapper.bus_category
get_inner_vars_index(wrapper::DynamicWrapper) = wrapper.inner_vars_index
get_ix_range(wrapper::DynamicWrapper) = wrapper.ix_range
get_ode_ouput_range(wrapper::DynamicWrapper) = wrapper.ode_range
get_bus_ix(wrapper::DynamicWrapper) = wrapper.bus_ix
get_global_index(wrapper::DynamicWrapper) = wrapper.global_index
get_ext(wrapper::DynamicWrapper) = wrapper.ext
get_input_offsets(wrapper::DynamicWrapper) = wrapper.input_offsets
get_frequency_hold(wrapper::DynamicWrapper) = wrapper.frequency_hold

get_system_base_power(wrapper::DynamicWrapper) = wrapper.system_base_power
get_system_base_frequency(wrapper::DynamicWrapper) = wrapper.system_base_frequency
get_voltage_lag_time(wrapper::DynamicWrapper) = wrapper.voltage_lag_time

get_P_ref(wrapper::DynamicWrapper) = wrapper.P_ref[] + wrapper.input_offsets.P_ref
get_Q_ref(wrapper::DynamicWrapper) = wrapper.Q_ref[] + wrapper.input_offsets.Q_ref
get_V_ref(wrapper::DynamicWrapper) = wrapper.V_ref[] + wrapper.input_offsets.V_ref
get_ω_ref(wrapper::DynamicWrapper) = wrapper.ω_ref[] + wrapper.input_offsets.ω_ref

set_P_ref(wrapper::DynamicWrapper, val::Float64) = wrapper.P_ref[] = val
set_Q_ref(wrapper::DynamicWrapper, val::Float64) = wrapper.Q_ref[] = val
set_V_ref(wrapper::DynamicWrapper, val::Float64) = wrapper.V_ref[] = val
set_ω_ref(wrapper::DynamicWrapper, val::Float64) = wrapper.ω_ref[] = val

# PSY overloads for the wrapper
PSY.get_name(wrapper::DynamicWrapper) = PSY.get_name(wrapper.device)
PSY.get_ext(wrapper::DynamicWrapper) = PSY.get_ext(wrapper.device)
PSY.get_states(wrapper::DynamicWrapper) = _get_states(wrapper.device)
PSY.get_n_states(wrapper::DynamicWrapper) = length(wrapper.ix_range)
PSY.get_base_power(wrapper::DynamicWrapper) = PSY.get_base_power(wrapper.device)

PSY.get_synchronous_machine_dynamics(wrapper::DynamicWrapper{<:PSY.DynamicGenerator}) =
    PSY.get_synchronous_machine_dynamics(wrapper.device)
PSY.get_shaft(wrapper::DynamicWrapper{<:PSY.DynamicGenerator}) =
    PSY.get_shaft(wrapper.device)
PSY.get_excitation_system_dynamics(wrapper::DynamicWrapper{<:PSY.DynamicGenerator}) =
    PSY.get_excitation_system_dynamics(wrapper.device)
PSY.get_turbine_governor_dynamics(wrapper::DynamicWrapper{<:PSY.DynamicGenerator}) =
    PSY.get_turbine_governor_dynamics(wrapper.device)
PSY.get_power_system_stabilizer_dynamics(wrapper::DynamicWrapper{<:PSY.DynamicGenerator}) =
    PSY.get_power_system_stabilizer_dynamics(wrapper.device)

PSY.get_converter(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_converter(wrapper.device)
get_outer_control(wrapper::DynamicWrapper{T}) where {T <: PSY.DynamicInverter} =
    get_outer_control(wrapper.device)
PSY.get_active_power_control(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_active_power_control(wrapper.device)
PSY.get_reactive_power_control(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_reactive_power_control(wrapper.device)
PSY.get_inner_control(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_inner_control(wrapper.device)
PSY.get_dc_source(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_dc_source(wrapper.device)
PSY.get_reference_frame_rotation(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_reference_frame_rotation(wrapper.device)
PSY.get_filter(wrapper::DynamicWrapper{<:PSY.DynamicInverter}) =
    PSY.get_filter(wrapper.device)
PSY.get_current_limitation(wrapper::DynamicWrapper{T}) where {T <: PSY.DynamicInverter} =
    PSY.get_current_limitation(wrapper.device)

# PSY overloads of specific Dynamic Injectors

PSY.get_V_ref(wrapper::PSY.SingleCageInductionMachine) = 1.0
PSY.get_V_ref(wrapper::PSY.SimplifiedSingleCageInductionMachine) = 1.0
PSY.get_P_ref(wrapper::PSY.SingleCageInductionMachine) = PSY.get_torque_ref(wrapper)
PSY.get_P_ref(wrapper::PSY.SimplifiedSingleCageInductionMachine) =
    PSY.get_torque_ref(wrapper)

# PowerSystems stores these frequencies in Hz; the models use per unit.
_frequency_ref_pu(d::PSY.DynamicInjection, base_frequency::Float64) =
    _frequency_pu(d, "frequency_ref", PSY.get_frequency_ref(d), base_frequency)

_fixed_frequency_pu(d::PSY.DynamicInverter, base_frequency::Float64) =
    _frequency_pu(d, "FixedFrequency.frequency", _get_fixed_frequency(d), base_frequency)

_get_fixed_frequency(d::PSY.DynamicInverter) =
    PSY.get_frequency(PSY.get_reference_frame_rotation(d))

function _frequency_pu(d, field, frequency::Float64, base_frequency::Float64)
    frequency > 0.5 * base_frequency && return frequency / base_frequency
    throw(
        IS.ConflictingInputsError(
            "Device $(PSY.get_name(d)) has $field = $frequency Hz in a system of $base_frequency Hz. This value is in Hz and not in per unit. For the frequency of the system, use $base_frequency, or correct the frequency of the System.",
        ),
    )
end
# These models have no frequency reference.
_frequency_ref_pu(
    ::Union{
        PSY.CSVGN1,
        PSY.PeriodicVariableSource,
        PSY.DynamicExponentialLoad,
        PSY.SingleCageInductionMachine,
        PSY.SimplifiedSingleCageInductionMachine,
    },
    ::Float64,
) = 1.0

# Voltage reference of a simulation without initialization. A component without this data needs
# the operating point.
_start_V_ref(dynamic_device::PSY.DynamicInjection, device, op, Sbase) =
    PSY.get_V_ref(dynamic_device)

_start_V_ref(::PSY.PeriodicVariableSource, device, op, Sbase) = 0.0

function _start_V_ref(svc::PSY.CSVGN1, device, op, Sbase)
    # TODO: V_abs is the voltage magnitude on the high side of generator step-up transformer, if present.
    V_abs, _ = get_voltage(op, PSY.get_bus(device))
    Q = last(get_power(op, device)) * PSY.get_base_power(device) / Sbase
    ΔY = PSY.get_CBase(svc) / Sbase - Q / V_abs^2
    return V_abs - ΔY * Sbase / (PSY.get_K(svc) * PSY.get_base_power(svc))
end

# See Note 2 on PSSE Documentation
function _start_V_ref(dera::PSY.AggregateDistributedGenerationA, device, op, Sbase)
    V_ref = PSY.get_V_ref(dera)
    V_abs, _ = get_voltage(op, PSY.get_bus(device))
    dbd1, dbd2 = PSY.get_dbd_pnts(dera)
    in_dead_band = dbd1 <= (V_ref - V_abs) * PSY.get_K_qv(dera) <= dbd2
    return !iszero(V_ref) && in_dead_band ? V_ref : V_abs
end

_start_V_ref(::PSY.DynamicExponentialLoad, device, op, Sbase) =
    _get_load_references(device, op).V_ref

_start_P_ref(dynamic_device::PSY.DynamicInjection, device, op) =
    PSY.get_P_ref(dynamic_device)
_start_P_ref(::PSY.DynamicExponentialLoad, device, op) =
    _get_load_references(device, op).P_ref

# Reactive power reference at the start. With a filter, the control measures at its capacitor.
_start_Q_ref(dynamic_device::PSY.DynamicInjection, device, op, ω_ref) =
    last(get_model_power(op, device))
_start_Q_ref(inverter::PSY.DynamicInverter, device, op, ω_ref) =
    _start_Q_ref(PSY.get_reactive_power_control(inverter), inverter, device, op, ω_ref)
_start_Q_ref(::PSY.ReactivePowerControl, inverter, device, op, ω_ref) =
    _start_Q_ref(PSY.get_filter(inverter), device, op, ω_ref)
_start_Q_ref(::PSY.Filter, device, op, ω_ref) = last(get_model_power(op, device))

function _start_Q_ref(filter::PSY.LCLFilter, device, op, ω_ref)
    V, I = _get_terminal_phasors(device, op)
    V_filter = V + complex(PSY.get_rg(filter), ω_ref * PSY.get_lg(filter)) * I
    return imag(V_filter * conj(I))
end

# The renewable plant control measures the current of the converter, and not that of the grid.
function _start_Q_ref(::PSY.ReactiveRenewableControllerAB, inverter, device, op, ω_ref)
    V_filter, I_cnv = _converter_phasors(
        PSY.get_filter(inverter),
        PSY.get_converter(inverter),
        _get_terminal_phasors(device, op)...,
        ω_ref,
    )
    return imag(V_filter * conj(I_cnv))
end

# Voltage that the controls measure and current of the converter
_converter_phasors(::PSY.Filter, ::PSY.Converter, V, I, ω_ref) = (V, I)

function _converter_phasors(filter::PSY.LCLFilter, ::PSY.Converter, V, I, ω_ref)
    V_filter = V + complex(PSY.get_rg(filter), ω_ref * PSY.get_lg(filter)) * I
    return V_filter, I + im * ω_ref * PSY.get_cf(filter) * V_filter
end

function _converter_phasors(
    filter::PSY.RLFilter,
    converter::PSY.RenewableEnergyConverterTypeA,
    V,
    I,
    ω_ref,
)
    V_cnv = V + complex(PSY.get_rf(filter), PSY.get_lf(filter)) * I
    Z_source = complex(PSY.get_R_source(converter), PSY.get_X_source(converter))
    return V, I + V_cnv / Z_source
end

_start_Q_ref(::PSY.DynamicExponentialLoad, device, op, ω_ref) =
    _get_load_references(device, op).Q_ref

# The reference of this load is the current of its converter on the q axis of the PLL.
function _start_Q_ref(load::PSY.ActiveConstantPowerLoad, device, op, ω_ref)
    V, I = _get_terminal_phasors(device, op)
    V_filter = V - complex(PSY.get_rg(load), PSY.get_lg(load)) * I
    I_cnv = I - im * PSY.get_cf(load) * V_filter
    return imag(I_cnv * conj(V_filter)) / abs(V_filter)
end

# Voltage and current of the operating point, on the base of the dynamic model
function _get_terminal_phasors(device, op)
    V_abs, θ = get_voltage(op, PSY.get_bus(device))
    V = V_abs * cis(θ)
    return V, conj(complex(get_model_power(op, device)...) / V)
end

function get_local_state_ix(
    wrapper::DynamicWrapper,
    ::Type{T},
) where {T <: PSY.DynamicComponent}
    return wrapper.component_state_mapping[index(T)]
end

function get_input_port_ix(
    wrapper::DynamicWrapper,
    ::Type{T},
) where {T <: PSY.DynamicComponent}
    return wrapper.input_port_mapping[index(T)]
end

function get_local_state_ix(wrapper::DynamicWrapper, ::T) where {T <: PSY.DynamicComponent}
    return get_local_state_ix(wrapper, T)
end

function get_input_port_ix(wrapper::DynamicWrapper, ::T) where {T <: PSY.DynamicComponent}
    return get_input_port_ix(wrapper, T)
end

struct StaticWrapper{T <: PSY.StaticInjection, V}
    device::T
    system_base_power::Float64
    connection_status::Base.RefValue{Float64}
    V_ref::Base.RefValue{Float64}
    θ_ref::Base.RefValue{Float64}
    P_ref::Base.RefValue{Float64}
    Q_ref::Base.RefValue{Float64}
    bus_ix::Int
    ext::Dict{String, Any}
end

function StaticWrapper(
    device::T,
    op::OperatingPoint,
    bus_ix::Int,
    sys_base_power::Float64,
) where {T <: PSY.Source}
    bus = PSY.get_bus(device)
    active_power, reactive_power = get_power(op, device)
    return StaticWrapper{T, BUS_MAP[PSY.get_bustype(bus)]}(
        device,
        sys_base_power,
        Base.Ref(1.0),
        Base.Ref(PSY.get_internal_voltage(device, u"CU")),
        Base.Ref(PSY.get_internal_angle(device)),
        Base.Ref(active_power),
        Base.Ref(reactive_power),
        bus_ix,
        Dict{String, Any}(),
    )
end

# get_bustype is already exported in PSY. So this is named this way to avoid name collisions
get_bus_category(::StaticWrapper{<:PSY.StaticInjection, U}) where {U} = U

# TODO: something smart to forward fields
get_device(wrapper::StaticWrapper) = wrapper.device
get_bus_ix(wrapper::StaticWrapper) = wrapper.bus_ix
get_system_base_power(wrapper::StaticWrapper) = wrapper.system_base_power
get_ext(wrapper::StaticWrapper) = wrapper.ext

get_P_ref(wrapper::StaticWrapper) = wrapper.P_ref[]
get_Q_ref(wrapper::StaticWrapper) = wrapper.Q_ref[]
get_V_ref(wrapper::StaticWrapper) = wrapper.V_ref[]
get_θ_ref(wrapper::StaticWrapper) = wrapper.θ_ref[]

set_P_ref(wrapper::StaticWrapper, val::Float64) = wrapper.P_ref[] = val
set_Q_ref(wrapper::StaticWrapper, val::Float64) = wrapper.Q_ref[] = val
set_V_ref(wrapper::StaticWrapper, val::Float64) = wrapper.V_ref[] = val
set_θ_ref(wrapper::StaticWrapper, val::Float64) = wrapper.θ_ref[] = val

PSY.get_bus(wrapper::StaticWrapper) = PSY.get_bus(wrapper.device)
PSY.get_name(wrapper::StaticWrapper) = PSY.get_name(wrapper.device)
PSY.get_ext(wrapper::StaticWrapper) = PSY.get_ext(wrapper.device)

mutable struct ExpLoadParams
    P_exp::Float64
    P_coeff::Float64
    Q_exp::Float64
    Q_coeff::Float64
end

mutable struct StaticLoadWrapper
    bus::PSY.Bus
    V_ref::Float64
    θ_ref::Float64
    P_power::Float64
    P_current::Float64
    P_impedance::Float64
    Q_power::Float64
    Q_current::Float64
    Q_impedance::Float64
    exp_params::Vector{ExpLoadParams}
    exp_names::Dict{String, Int}
    loads::Vector{PSY.ElectricLoad}
    bus_ix::Int
end

# Terms of a load at its reference voltage magnitude, in per unit on the system base.
_zip_load_terms(ld::PSY.ElectricLoad, V_ref::Float64) = throw(
    IS.ConflictingInputsError(
        "The simulation has no model for $(typeof(ld)) $(PSY.get_name(ld)). Replace it by another load, or make it unavailable.",
    ),
)

# The wrapper keeps the terms of an exponential load apart.
function _zip_load_terms(::PSY.ExponentialLoad, V_ref::Float64)
    return (
        P_power = 0.0,
        P_current = 0.0,
        P_impedance = 0.0,
        Q_power = 0.0,
        Q_current = 0.0,
        Q_impedance = 0.0,
    )
end

function _zip_load_terms(ld::ConstantPowerLoads, V_ref::Float64)
    return (
        P_power = PSY.get_active_power(ld, u"SU"),
        P_current = 0.0,
        P_impedance = 0.0,
        Q_power = PSY.get_reactive_power(ld, u"SU"),
        Q_current = 0.0,
        Q_impedance = 0.0,
    )
end

function _zip_load_terms(ld::ZIPLoads, V_ref::Float64)
    return (
        P_power = PSY.get_constant_active_power(ld, u"SU"),
        P_current = PSY.get_current_active_power(ld, u"SU"),
        P_impedance = PSY.get_impedance_active_power(ld, u"SU"),
        Q_power = PSY.get_constant_reactive_power(ld, u"SU"),
        Q_current = PSY.get_current_reactive_power(ld, u"SU"),
        Q_impedance = PSY.get_impedance_reactive_power(ld, u"SU"),
    )
end

function _zip_load_terms(ld::PSY.SwitchedAdmittance, V_ref::Float64)
    active_power, reactive_power = _get_shunt_power(ld)
    return (
        P_power = 0.0,
        P_current = 0.0,
        P_impedance = active_power * V_ref^2,
        Q_power = 0.0,
        Q_current = 0.0,
        Q_impedance = reactive_power * V_ref^2,
    )
end

_is_exponential(::PSY.ElectricLoad) = false
_is_exponential(::PSY.ExponentialLoad) = true

function StaticLoadWrapper(
    bus::PSY.Bus,
    loads::Vector{PSY.ElectricLoad},
    op::OperatingPoint,
    bus_ix::Int,
)
    P_power = 0.0
    P_current = 0.0
    P_impedance = 0.0
    Q_power = 0.0
    Q_current = 0.0
    Q_impedance = 0.0
    _, voltage_angle = get_voltage(op, bus)
    V_ref = get_load_V_ref(op, bus)

    # Add ZIP Loads
    for ld in loads
        terms = _zip_load_terms(ld, V_ref)
        P_power += terms.P_power
        P_current += terms.P_current
        P_impedance += terms.P_impedance
        Q_power += terms.Q_power
        Q_current += terms.Q_current
        Q_impedance += terms.Q_impedance
    end

    # Add Exponential Loads
    exp_loads = filter(x -> _is_exponential(x) && PSY.get_available(x), loads)
    exp_params = Vector{ExpLoadParams}(undef, length(exp_loads))
    dict_names = Dict{String, Int}()
    if !isempty(exp_loads)
        for (ix, ld) in enumerate(exp_loads)
            dict_names[PSY.get_name(ld)] = ix
            exp_params[ix] = ExpLoadParams(
                PSY.get_active_power(ld, u"SU"),
                PSY.get_alpha(ld),
                PSY.get_reactive_power(ld, u"SU"),
                PSY.get_beta(ld),
            )
        end
    end

    return StaticLoadWrapper(
        bus,
        V_ref,
        voltage_angle,
        P_power,
        P_current,
        P_impedance,
        Q_power,
        Q_current,
        Q_impedance,
        exp_params,
        dict_names,
        loads,
        bus_ix,
    )
end

PSY.get_bus(wrapper::StaticLoadWrapper) = wrapper.bus
PSY.get_name(wrapper::StaticLoadWrapper) = PSY.get_name(wrapper.bus)

get_V_ref(wrapper::StaticLoadWrapper) = wrapper.V_ref
get_θ_ref(wrapper::StaticLoadWrapper) = wrapper.θ_ref
get_P_power(wrapper::StaticLoadWrapper) = wrapper.P_power
get_P_current(wrapper::StaticLoadWrapper) = wrapper.P_current
get_P_impedance(wrapper::StaticLoadWrapper) = wrapper.P_impedance
get_Q_power(wrapper::StaticLoadWrapper) = wrapper.Q_power
get_Q_current(wrapper::StaticLoadWrapper) = wrapper.Q_current
get_Q_impedance(wrapper::StaticLoadWrapper) = wrapper.Q_impedance
get_exp_params(wrapper::StaticLoadWrapper) = wrapper.exp_params
get_exp_names(wrapper::StaticLoadWrapper) = wrapper.exp_names
get_loads(wrapper::StaticLoadWrapper) = wrapper.loads
get_bus_ix(wrapper::StaticLoadWrapper) = wrapper.bus_ix

set_V_ref!(wrapper::StaticLoadWrapper, val::Float64) = wrapper.V_ref = val
set_θ_ref!(wrapper::StaticLoadWrapper, val::Float64) = wrapper.θ_ref = val

function set_connection_status(wrapper::Union{StaticWrapper, DynamicWrapper}, val::Int)
    if val == 0
        @debug "Generator $(PSY.get_name(wrapper)) status set to off"
    elseif val == 1
        @debug "Generator $(PSY.get_name(wrapper)) status set to on"
    else
        error("Invalid status $val. It can only take values 1 or 0")
    end
    wrapper.connection_status[] = Float64(val)
end

get_connection_status(wrapper::Union{StaticWrapper, DynamicWrapper}) =
    wrapper.connection_status[]

# The set point of the reactive power is the one of the last initialization.
_start_Q_ref(control::PSY.ReactiveRenewableControllerAD, _, _, _, _) =
    PSY.get_Q_ref(control)

# Without initialization, the start uses the references of the component, as `Q_ref` can be zero.
_start_Q_ref(control::PSY.ReactiveGridFormingControllerA, _, _, _, _) =
    PSY.get_Q_ref(control)

# Without initialization, the start uses the references of the component, as `Q_ref` can be zero.
_start_Q_ref(device::PSY.REGFMB1, static, op, ω_ref) = PSY.get_Q_ref(device)
