"""
Test systems where a branch without impedance joins buses. PowerNetworkMatrices merges them, so
each case must have the results of the same case without the branch.
"""

const JOINED_TIGHT = (abstol = 1e-9, reltol = 1e-9)
const PQ = ACBusTypes.PQ

get_bus_of(sys, number) = only(get_components(b -> get_number(b) == number, ACBus, sys))

"""
Add the bus `number` and the line "joint `number`" without impedance between it and the bus `to`.
The first bus of the line stays in the network, so `keeps = true` removes the bus `to`.
"""
function add_joined_bus!(sys, number; to, type = PQ, charging = 0.0, keeps = false)
    old = get_bus_of(sys, to)
    bus = ACBus(;
        number,
        name = "BUS $number",
        available = true,
        bustype = type,
        voltage_limits = (min = 0.9, max = 1.1),
        base_voltage = get_base_voltage(old),
        input_basis = u"CU",
    )
    add_component!(sys, bus)
    PSY.set_voltage_setpoint!(bus, 1.04)
    add_line!(sys, "joint $number", keeps ? (bus, old) : (old, bus); x = 1e-5, charging)
    return bus
end

add_line!(sys, name, (from, to); x, r = 0.0, charging = 0.0) = add_component!(
    sys,
    Line(;
        name,
        available = true,
        arc = Arc(; from, to),
        r,
        x,
        b = (from = charging, to = charging),
        rating = 1.0,
        angle_limits = (min = -1.0, max = 1.0),
        input_basis = u"CU",
    ),
)

add_load!(sys, number) = add_component!(
    sys,
    StandardLoad(;
        name = "load",
        available = true,
        bus = get_bus_of(sys, number),
        base_power = 100.0,
        constant_active_power = 0.1,
        constant_reactive_power = 0.02,
        input_basis = u"CU",
    ),
)

"""
The machine at bus 102 against the infinite bus 101, with two parallel lines, after `make!(sys)`.
Bus 102 is a PQ bus, so the buses that join it can have any type.
"""
function build_joined_case(make! = identity)
    sys = PSB.build_system(PSB.PSIDTestSystems, "psid_test_omib"; force_build = true)
    PSY.set_voltage_setpoint!(get_bus_of(sys, 101), 1.05)
    PSY.set_voltage_setpoint!(get_bus_of(sys, 102), 1.04)
    PSY.set_bustype!(get_bus_of(sys, 102), PQ)
    unit = only(get_components(ThermalStandard, sys))
    PSY.set_reactive_power_setpoint!(unit, 0.1 * u"SU")
    add_line!(sys, "second", (get_bus_of(sys, 101), get_bus_of(sys, 102)); r = 0.01, x = 0.1)
    make!(sys)
    return sys
end

function run_case(
    make! = identity;
    model = MassMatrixModel,
    solver = Rodas5P(),
    events = sys -> [BranchTrip(1.0, Line, "second")],
    kwargs...,
)
    sys = build_joined_case(make!)
    sim = Simulation(model, sys, mktempdir(), (0.0, 3.0), events(sys); kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(sim, solver; JOINED_TIGHT..., saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return sim
end

machine_name(sim) = PSY.get_name(only(get_components(ThermalStandard, sim.sys)))
get_angles(sim) = last(get_state_series(read_results(sim), (machine_name(sim), :δ)))

"""
Test that the two simulations have the same equations. The buses in `joined` have one index.
The Ybus is in single precision, so the shunts of a merged branch need a larger `atol`.
"""
function test_same_case(a, b, joined; atol = 1e-8)
    lookup = PSID.get_lookup(b.inputs)
    @test allequal(lookup[number] for number in joined)
    @test PSID.get_variable_count(a.inputs) == PSID.get_variable_count(b.inputs)
    δ = get_angles(a)
    # The buses can have another order, which changes the rounding.
    @test isapprox(δ, get_angles(b); atol, norm = v -> maximum(abs, v))
    @test maximum(δ) - minimum(δ) > 1e-3
    return
end

@testset "A load at a merged bus" begin
    a = run_case(sys -> add_load!(sys, 102))
    b = run_case(sys -> (add_joined_bus!(sys, 900; to = 102); add_load!(sys, 900)))
    test_same_case(a, b, (102, 900))
end

@testset "A machine at a merged bus" begin
    a = run_case(sys -> add_load!(sys, 102))
    b = run_case(
        sys -> (add_joined_bus!(sys, 900; to = 102, keeps = true); add_load!(sys, 900)),
    )
    test_same_case(a, b, (102, 900))
end

@testset "A chain of merged buses" begin
    a = run_case(sys -> add_load!(sys, 102))
    b = run_case() do sys
        add_joined_bus!(sys, 900; to = 102)
        add_joined_bus!(sys, 901; to = 900)
        add_load!(sys, 901)
    end
    test_same_case(a, b, (102, 900, 901))
end

@testset "An infinite bus at a merged bus" begin
    a = run_case()
    b = run_case() do sys
        # The power flow needs the reference at the bus of the source.
        PSY.set_bustype!(get_bus_of(sys, 101), PQ)
        bus = add_joined_bus!(sys, 900; to = 101, type = ACBusTypes.REF)
        PSY.set_voltage_setpoint!(bus, 1.05)
        source = only(get_components(Source, sys))
        remove_component!(sys, source)
        PSY.set_bus!(source, bus)
        add_component!(sys, source)
    end
    test_same_case(a, b, (101, 900))
end

@testset "A given power flow with merged buses" begin
    sys = build_joined_case() do sys
        add_joined_bus!(sys, 900; to = 102)
        add_load!(sys, 900)
    end
    data = PowerFlows.PowerFlowData(PowerFlows.ACPowerFlow(), sys)
    @test PowerFlows.solve_power_flow!(data)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 1.0); power_flow = data)
    @test sim.status == PSID.BUILT
end

@testset "Merged buses with a ResidualModel" begin
    a = run_case(
        sys -> add_load!(sys, 102);
        model = ResidualModel,
        solver = IDA(),
    )
    b = run_case(
        sys -> (add_joined_bus!(sys, 900; to = 102); add_load!(sys, 900));
        model = ResidualModel,
        solver = IDA(),
    )
    test_same_case(a, b, (102, 900))
end

@testset "A NetworkSwitch with merged buses" begin
    function switch(sys)
        line = PSY.get_component(Line, sys, "second")
        PSY.set_available!(line, false)
        ybus = PNM.Ybus(sys; include_constant_impedance_loads = false)
        PSY.set_available!(line, true)
        return [NetworkSwitch(1.0, ybus)]
    end
    a = run_case(sys -> add_load!(sys, 102); events = switch)
    b = run_case(
        sys -> (add_joined_bus!(sys, 900; to = 102); add_load!(sys, 900));
        events = switch,
    )
    test_same_case(a, b, (102, 900))
end

add_shunt!(sys, number, y) = add_component!(
    sys,
    FixedAdmittance(; name = "shunt", available = true, bus = get_bus_of(sys, number), Y = y),
)

@testset "The charging of a merged branch stays after a trip" begin
    a = run_case(sys -> add_shunt!(sys, 102, 0.1im))
    b = run_case(sys -> add_joined_bus!(sys, 900; to = 102, charging = 0.05))
    test_same_case(a, b, (102, 900); atol = 1e-6)
    @test isapprox(
        PSID.get_ybus(a.inputs),
        PSID.get_ybus(b.inputs);
        atol = 1e-5,
    )
end

"""
Test that the build fails, and that the log has all the `parts` of the message.
"""
function test_build_error(sys, parts...; events = PSID.Perturbation[], kwargs...)
    folder = mktempdir()
    sim = Simulation(
        MassMatrixModel,
        sys,
        folder,
        (0.0, 2.0),
        events;
        console_level = Logging.AboveMaxLevel,
        kwargs...,
    )
    @test sim.status == PSID.BUILD_FAILED
    log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
    for part in parts
        @test occursin(part, log)
    end
    return
end

@testset "Events on a merged branch are an error" begin
    sys = build_joined_case(sys -> add_joined_bus!(sys, 900; to = 102))
    message = ("joint 900", "one bus of the network")
    test_build_error(sys, message...; events = [BranchTrip(1.0, Line, "joint 900")])
    test_build_error(
        sys,
        message...;
        events = [BranchImpedanceChange(1.0, Line, "joint 900", 2.0)],
    )
end

@testset "A merged branch stays static" begin
    for reactance in (1e-5, 0.0), options in (
        (all_lines_dynamic = true,),
        (dynamic_branches = ["joint 900", "second"],),
    )
        sys = build_joined_case(sys -> add_joined_bus!(sys, 900; to = 102))
        PSY.set_x!(PSY.get_component(Line, sys, "joint 900"), reactance * u"CU")
        folder = mktempdir()
        sim = Simulation(MassMatrixModel, sys, folder, (0.0, 1.0); options...)
        @test sim.status == PSID.BUILT
        names = PSY.get_name.(PSID.get_dynamic_branches(sim.inputs))
        @test "second" in names
        @test !("joint 900" in names)
        log = read(joinpath(folder, PSID.SIMULATION_LOG_FILENAME), String)
        @test occursin(r"joint 900.*static", log)
    end
end

@testset "A dynamic line at a merged bus" begin
    add_third!(sys, number) =
        add_line!(sys, "third", (get_bus_of(sys, 101), get_bus_of(sys, number)); x = 0.2)
    options = (dynamic_branches = ["third"],)
    a = run_case(sys -> add_third!(sys, 102); options...)
    b = run_case(; options...) do sys
        add_joined_bus!(sys, 900; to = 102)
        add_third!(sys, 900)
    end
    test_same_case(a, b, (102, 900))
end

@testset "A joint at a bus with only dynamic lines" begin
    # The voltage of the bus 103 comes from the derivative of its current balance.
    function add_middle_bus!(sys, number)
        add_joined_bus!(sys, 103; to = 102)
        joint = PSY.get_component(Line, sys, "joint 103")
        PSY.set_x!(joint, 0.05 * u"CU")
        number == 103 || add_joined_bus!(sys, number; to = 103)
        ends = (get_bus_of(sys, number), get_bus_of(sys, 101))
        return add_line!(sys, "third", ends; r = 0.01, x = 0.2)
    end
    options = (dynamic_branches = ["third", "joint 103"],)
    a = run_case(sys -> add_middle_bus!(sys, 103); options...)
    b = run_case(sys -> add_middle_bus!(sys, 900); options...)
    test_same_case(a, b, (103, 900))
    @test length(PSID.get_differentiated_buses(a.inputs)) == 1
    @test length(PSID.get_differentiated_buses(b.inputs)) == 1
end

@testset "A fault at a merged bus" begin
    make!(sys) = add_joined_bus!(sys, 900; to = 102)
    fault(number) = _ -> [BusFault(1.0, 1.1, number; x = 0.1)]
    a = run_case(make!; events = fault(102))
    b = run_case(make!; events = fault(900))
    test_same_case(a, b, (102, 900))
    test_build_error(
        build_joined_case(make!),
        "The bus 555 of a BusFault is not in the network";
        events = [BusFault(1.0, 1.1, 555; x = 0.1)],
    )
end

@testset "Parallel lines from two merged buses" begin
    add_third!(sys, number) =
        add_line!(sys, "third", (get_bus_of(sys, number), get_bus_of(sys, 101)); x = 0.2)
    trip(_) = [BranchTrip(1.0, Line, "third")]
    a = run_case(sys -> add_third!(sys, 102); events = trip)
    b = run_case(; events = trip) do sys
        add_joined_bus!(sys, 900; to = 102)
        add_third!(sys, 900)
    end
    test_same_case(a, b, (102, 900))
end

@testset "A line beside a branch without impedance" begin
    a = run_case(sys -> add_shunt!(sys, 102, 0.04im))
    b = run_case() do sys
        bus = add_joined_bus!(sys, 900; to = 102)
        add_line!(sys, "beside", (get_bus_of(sys, 102), bus); x = 0.1, charging = 0.02)
    end
    test_same_case(a, b, (102, 900); atol = 1e-6)
end

@testset "A closed switch joins two buses" begin
    a = run_case(sys -> add_load!(sys, 102))
    b = run_case() do sys
        bus = add_joined_bus!(sys, 900; to = 102)
        joint = PSY.get_component(Line, sys, "joint 900")
        arc = PSY.get_arc(joint)
        remove_component!(sys, joint)
        add_component!(
            sys,
            DiscreteControlledACBranch(;
                name = "switch",
                available = true,
                arc,
                r = 0.0,
                x = 0.0,
                rating = 1.0,
                branch_status = PSY.DiscreteControlledBranchStatus.CLOSED,
                input_basis = u"CU",
            ),
        )
        add_load!(sys, 900)
    end
    test_same_case(a, b, (102, 900))
end
