# The voltages of the bus records are the operating point of the reference results. The parser
# takes the setpoint from the generator record, so a bus with only a `Source` has none.
function _use_bus_record_voltages!(sys::PSY.System, pm_data)
    magnitudes = Dict(bus["bus_i"] => bus["vm"] for bus in values(pm_data.data["bus"]))
    for bus in get_components(ACBus, sys)
        get_bustype(bus) == ACBusTypes.PQ && continue
        PSY.set_voltage_setpoint!(bus, magnitudes[get_number(bus)])
    end
    return sys
end

"""
Read a PSS/E case. `kwargs` go to the parser.
"""
function load_case(
    raw::AbstractString,
    dyr::Union{Nothing, AbstractString} = nothing;
    # Some headers say 50 Hz, and the reference results have 60 Hz.
    base_frequency = 60.0,
    kwargs...,
)
    pm_data = PowerFlowFileParser.PowerModelsData(raw)
    pm_data.data["base_frequency"] = base_frequency
    dynamic_data = isnothing(dyr) ? (;) : (; dyr = PowerFlowFileParser.parse_dyr(dyr))
    document = PowerFlowFileParser.write_power_flow_case(
        joinpath(mktempdir(), "case"),
        pm_data;
        dynamic_data...,
        kwargs...,
    )
    sys = PSB.system_from_document(document; base_power = Float64(pm_data.data["baseMVA"]))
    return _use_bus_record_voltages!(sys, pm_data)
end

"""
Build a case of `PSIDTestSystems` that comes from one raw file.
"""
function load_psid_case(name::String)
    catalog = PSB.SystemCatalog(PSB.SYSTEM_CATALOG)
    raw = PSB.get_raw_data(PSB.get_system_descriptor(PSIDTestSystems, catalog, name))
    sys = build_system(PSIDTestSystems, name; force_build = true, frequency = 60.0)
    return _use_bus_record_voltages!(sys, PowerFlowFileParser.PowerModelsData(raw))
end

function add_source_to_ref(sys::PSY.System, X_th::Float64 = 5e-6)
    for g in PSY.get_components(StaticInjection, sys)
        isa(g, ElectricLoad) && continue
        g.bus.bustype == ACBusTypes.REF &&
            error("A device is already attached to the REF bus")
    end

    slack_bus =
        [b for b in PSY.get_components(ACBus, sys) if b.bustype == ACBusTypes.REF][1]
    inf_source = Source(;
        name = "InfBus", #name
        available = true, #availability
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        bus = slack_bus, #bus
        R_th = 0.0,
        X_th = X_th, #Xth
        active_power_limits = (min = -1e6, max = 1e6),
        reactive_power_limits = (min = -1e6, max = 1e6),
        base_voltage = PSY.get_base_voltage(slack_bus),
        input_basis = u"CU",
    )
    PSY.add_component!(sys, inf_source)
    return
end

"""
Ybus of the branches of `sys` without the branch `name`.
"""
function get_ybus_without_branch(sys::PSY.System, name::String)
    branches = filter!(x -> get_name(x) != name, collect(get_components(Branch, sys)))
    return PSID.build_ybus_from_branches(
        branches,
        sort!(collect(get_components(ACBus, sys)); by = get_number);
        base_power = PSY.get_base_power(sys),
    )[:, :]
end

get_ybus_fault_threebus_sys(sys::PSY.System) =
    get_ybus_without_branch(sys, "BUS 1-BUS 3-i_1")

function add_degov_to_omib!(omib_sys)
    gen = get_component(ThermalStandard, omib_sys, "generator-102-1")
    dyn_gen = get_component(DynamicGenerator, omib_sys, "generator-102-1")
    new_gov = PSY.DEGOV(;
        T1 = 0.0,
        T2 = 0.0,
        T3 = 0.0,
        K = 18.0,
        T4 = 12.0,
        T5 = 5.0,
        T6 = 0.2,
        Td = 0.5,
        P_ref = 0.0,
    )
    dyn_gen_new = DynamicGenerator(;
        name = get_name(dyn_gen),
        frequency_ref = get_frequency_ref(dyn_gen),
        synchronous_machine_dynamics = get_synchronous_machine_dynamics(dyn_gen),
        shaft = get_shaft(dyn_gen),
        excitation_system_dynamics = get_excitation_system_dynamics(dyn_gen),
        turbine_governor_dynamics = new_gov,
        power_system_stabilizer_dynamics = get_power_system_stabilizer_dynamics(dyn_gen),
        base_power = get_base_power(dyn_gen),
    )
    remove_component!(omib_sys, dyn_gen)
    add_component!(omib_sys, dyn_gen_new, gen)
end
