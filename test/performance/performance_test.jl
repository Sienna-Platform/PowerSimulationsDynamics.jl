precompile = @timed using PowerSimulationsDynamics

using PowerSimulationsDynamics
const PSID = PowerSimulationsDynamics
using Sundials
using PowerSystems
using PowerSystems: @u_str
const PSY = PowerSystems
import PowerFlowFileParser
using PowerSystemCaseBuilder
const PSB = PowerSystemCaseBuilder
using OrdinaryDiffEq
using OrdinaryDiffEqRosenbrock
using Logging

open("precompile_time.txt", "a") do io
    write(io, "| $(ARGS[1]) | $(precompile.time) |\n")
end
include("../utils/get_results.jl")
include("../utils/data_utils.jl")

const DATA_DIR = joinpath(@__DIR__, "..", "data_tests")

function build_wecc_240()
    raw = joinpath(DATA_DIR, "240busWECC_2018_PSS32_fixed_shunts.raw")
    sys = load_case(
        raw,
        joinpath(DATA_DIR, "240busWECC_2018_PSS.dyr");
        bus_name_formatter = x -> string(x["name"]) * "-" * string(x["index"]),
    )

    # The raw file gives the load terms at 1 per unit. A simulation needs them at the
    # voltage of the operating point.
    buses = values(PowerFlowFileParser.PowerModelsData(raw).data["bus"])
    magnitudes = Dict(bus["bus_i"] => bus["vm"] for bus in buses)
    for l in get_components(PSY.StandardLoad, sys)
        V = magnitudes[get_number(get_bus(l))]
        P =
            get_constant_active_power(l, u"SU") +
            V * get_current_active_power(l, u"SU") +
            V^2 * get_impedance_active_power(l, u"SU")
        Q =
            get_constant_reactive_power(l, u"SU") +
            V * get_current_reactive_power(l, u"SU") +
            V^2 * get_impedance_reactive_power(l, u"SU")
        transform_load_to_constant_impedance(l)
        set_impedance_active_power!(l, P * u"SU")
        set_impedance_reactive_power!(l, Q * u"SU")
    end

    # The shunts are fixed in this study, and a simulation has no switched shunts.
    for shunt in collect(get_components(PSY.SwitchedAdmittance, sys))
        remove_component!(sys, shunt)
        fixed_shunt = PSY.FixedAdmittance(;
            name = get_name(shunt),
            available = true,
            bus = get_bus(shunt),
            Y = im * PSY.get_admittance_setting(shunt),
        )
        add_component!(sys, fixed_shunt)
    end

    for g in get_components(PSY.ThermalStandard, sys)
        PSY.set_available!(g, true)
        PSY.set_status!(g, PSY.OperationalStates.ONLINE)
    end
    return sys
end

sys = build_wecc_240()

# First runs
try
    for m in [ResidualModel, MassMatrixModel]
        Simulation(
            m,
            sys,
            pwd(),
            (0.0, 20.0), #time span
            BranchTrip(1.0, Line, "CORONADO    -1101-PALOVRDE    -1401-i_1");
            console_level = Logging.Error,
        )
    end
catch e
    @error exception = (e, catch_backtrace())
end

try
    sim_ida, time_build_ida, _, _ = @timed Simulation(
        ResidualModel,
        sys,
        pwd(),
        (0.0, 20.0), #time span
        BranchTrip(1.0, Line, "CORONADO    -1101-PALOVRDE    -1401-i_1"),
        console_level = Logging.Error,
    )
    status = execute!(sim_ida, IDA(); dtmax = 0.01, enable_progress_bar = false)
    if status == PSID.SIMULATION_FINALIZED
        res_ida = read_results(sim_ida)
        solve_time = res_ida.time_log[:timed_solve_time]
        open("execute_time.txt", "a") do io
            write(io, "| $(ARGS[1])-Build ResidualModel | $(time_build_ida) |\n")
            write(io, "| $(ARGS[1])-Execute ResidualModel | $(solve_time) |\n")
        end
    else
        error("FAILED TO SOLVE")
    end
catch e
    @error exception = (e, catch_backtrace())
    open("execute_time.txt", "a") do io
        write(io, "| $(ARGS[1])- ResidualModel | FAILED TO TEST |\n")
    end
end

try
    sim_rodas, time_build_rodas, _, _ = @timed Simulation(
        MassMatrixModel,
        sys, #system
        pwd(),
        (0.0, 20.0), #time span
        BranchTrip(1.0, Line, "CORONADO    -1101-PALOVRDE    -1401-i_1"), #Type of Fault
    )
    status = execute!(sim_rodas, Rodas4())
    if status == PSID.SIMULATION_FINALIZED
        res_rodas = read_results(sim_rodas)
        solve_time = res_rodas.time_log[:timed_solve_time]
        open("execute_time.txt", "a") do io
            write(io, "| $(ARGS[1])-Build MassMatrixModel | $(time_build_rodas) |\n")
            write(io, "| $(ARGS[1])-Execute MassMatrixModel | $(solve_time) |\n")
        end
    else
        error("FAILED TO SOLVE")
    end
catch e
    @error exception = (e, catch_backtrace())
    open("execute_time.txt", "a") do io
        write(io, "| $(ARGS[1])-MassMatrixModel | FAILED TO TEST |\n")
    end
end
