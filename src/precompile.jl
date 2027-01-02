# PrecompileTools runs a small simulation when the package precompiles, and stores the compiled
# code. The first simulation of a session is then fast.

_workload_generator(name::String) = PSY.DynamicGenerator(;
    name,
    frequency_ref = 60.0,
    synchronous_machine_dynamics = PSY.OneDOneQMachine(;
        R = 0.0,
        Xd = 1.3,
        Xq = 1.25,
        Xd_p = 0.18,
        Xq_p = 0.25,
        Td0_p = 5.9,
        Tq0_p = 0.6,
    ),
    shaft = PSY.SingleMass(; H = 3.0, D = 2.0),
    excitation_system_dynamics = PSY.AVRTypeI(;
        Ka = 20.0,
        Ke = 0.01,
        Kf = 0.063,
        Ta = 0.2,
        Te = 0.314,
        Tf = 0.35,
        Tr = 0.001,
        Va_lim = (min = -5.0, max = 5.0),
        Ae = 0.0039,
        Be = 1.555,
    ),
    turbine_governor_dynamics = PSY.TGTypeII(;
        R = 0.05,
        T1 = 1.0,
        T2 = 2.0,
        tau_limits = (min = 0.1, max = 1.5),
    ),
    power_system_stabilizer_dynamics = PSY.PSSFixed(0.0),
    base_power = 100.0,
)

_workload_inverter(name::String) = PSY.DynamicInverter(;
    name,
    frequency_ref = 60.0,
    converter = PSY.AverageConverter(; rated_voltage = 138.0, rated_current = 100.0),
    active_power_control = PSY.VirtualInertia(; Ta = 2.0, kd = 400.0, k_frequency = 20.0),
    reactive_power_control = PSY.ReactivePowerDroop(;
        kq = 0.2,
        reactive_power_filter_frequency = 160.0,
    ),
    inner_control = PSY.VoltageModeControl(;
        kpv = 0.59,
        kiv = 736.0,
        kffv = 0.0,
        rv = 0.0,
        lv = 0.2,
        kpc = 1.27,
        kic = 14.3,
        kffi = 0.0,
        active_damping_filter_frequency = 8.0,
        kad = 0.2,
    ),
    dc_source = PSY.FixedDCSource(; voltage = 600.0),
    reference_frame_rotation = PSY.KauraPLL(;
        frequency_lp = 80.0,
        kp_pll = 0.084,
        ki_pll = 4.69,
    ),
    filter = PSY.LCLFilter(; lf = 0.08, rf = 0.003, cf = 0.074, lg = 0.2, rg = 0.01),
)

# A source, two lines, a load, a generator and an inverter
function _build_workload_system(folder::String)
    sys = PSY.System(100.0; frequency = 60.0, time_series_directory = folder)
    from, to = map((1, 2), (PSY.ACBusTypes.REF, PSY.ACBusTypes.PV)) do number, bustype
        bus = PSY.ACBus(;
            number,
            name = "bus-$number",
            available = true,
            bustype,
            voltage_limits = (min = 0.8, max = 1.2),
            base_voltage = 230.0,
            voltage_setpoint = 1.0,
            input_basis = u"CU",
        )
        PSY.add_component!(sys, bus)
        return bus
    end
    for name in ("line-1", "line-2")
        line = PSY.Line(;
            name,
            available = true,
            arc = PSY.Arc(; from, to),
            r = 0.01,
            x = 0.1,
            b = (from = 0.01, to = 0.01),
            rating = 5.0,
            angle_limits = (min = -1.0, max = 1.0),
            input_basis = u"CU",
        )
        PSY.add_component!(sys, line)
    end
    source = PSY.Source(;
        name = "source",
        available = true,
        active_power_setpoint = 0.0,
        reactive_power_setpoint = 0.0,
        bus = from,
        R_th = 0.0,
        X_th = 1e-3,
        active_power_limits = (min = -10.0, max = 10.0),
        reactive_power_limits = (min = -10.0, max = 10.0),
        input_basis = u"CU",
    )
    PSY.add_component!(sys, source)
    load = PSY.StandardLoad(;
        name = "load",
        available = true,
        bus = to,
        base_power = 100.0,
        impedance_active_power = 0.5,
        impedance_reactive_power = 0.1,
        input_basis = u"CU",
    )
    PSY.add_component!(sys, load)
    for dynamic_device in (_workload_generator("generator"), _workload_inverter("inverter"))
        unit = PSY.ThermalStandard(;
            name = PSY.get_name(dynamic_device),
            available = true,
            status = PSY.OperationalStates.ONLINE,
            bus = to,
            active_power_setpoint = 0.4,
            reactive_power_setpoint = 0.0,
            rating = 5.0,
            active_power_limits = (min = 0.0, max = 5.0),
            reactive_power_limits = (min = -5.0, max = 5.0),
            ramp_limits = nothing,
            operation_cost = PSY.ThermalGenerationCost(nothing),
            base_power = 100.0,
            input_basis = u"CU",
        )
        PSY.add_component!(sys, unit)
        PSY.add_component!(sys, dynamic_device, unit)
    end
    return sys
end

"""
Call `f` with the example simulation of the precompile workload. It logs only errors, and all
its files are in a temporary folder.
"""
function _with_workload_simulation(f, ::Type{T}) where {T <: SimulationModel}
    return Logging.with_logger(Logging.NullLogger()) do
        return mktempdir() do folder
            sim = Simulation(
                T,
                _build_workload_system(folder),
                folder,
                (0.0, 0.2),
                BranchTrip(0.1, PSY.Line, "line-1");
                console_level = Logging.Error,
            )
            sim.status == BUILT || error("The example simulation does not build.")
            return f(sim)
        end
    end
end

# The solvers are other packages, so call the functions that they need.
function _evaluate_workload((; x0_init, inputs, problem)::Simulation{ResidualModel})
    (; f, jac) = problem.f
    dx = zero(x0_init)
    f(similar(x0_init), dx, x0_init, inputs, 0.0)
    jac(copy(jac.Jv), dx, x0_init, inputs, 1.0, 0.0)
    return
end
function _evaluate_workload((; x0_init, inputs, problem)::Simulation{MassMatrixModel})
    (; f, jac) = problem.f
    f(similar(x0_init), x0_init, inputs, 0.0)
    jac(copy(jac.Jv), x0_init, inputs, 0.0)
    return
end

function _run_workload()
    _with_workload_simulation(_evaluate_workload, ResidualModel)
    _with_workload_simulation(_evaluate_workload, MassMatrixModel)
    return
end

# The package also works without the stored code, so an error must not stop its installation.
function _try_workload(run_workload)
    try
        run_workload()
    catch e
        _rethrow_interrupt(e)
        @warn "PowerSimulationsDynamics could not store compiled code. The package works, but the first simulation of each session is slow. Please report this message in an issue." exception =
            e
    end
    return
end

PrecompileTools.@compile_workload begin
    _try_workload(_run_workload)
end
