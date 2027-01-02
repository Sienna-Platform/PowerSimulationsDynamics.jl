"""
Test the eigenvalues along the continuation power flow. The references are new simulations of systems
with other loads and units, and runs on each side of the unstable loading.
"""

import LinearAlgebra
const PF = PSID.PF

build_two_areas() = build_system(PSIDSystems, "psid_11bus_andes")
const LOAD_POWERS = (
    :constant_active_power, :constant_reactive_power,
    :current_active_power, :current_reactive_power,
    :impedance_active_power, :impedance_reactive_power,
)

get_units(sys) = collect(get_components(ThermalStandard, sys))
get_loads(sys) = collect(get_components(StandardLoad, sys))
whole_system(sys) = (source = get_units(sys), sink = get_loads(sys))
analyze_growth(T, sys; kwargs...) =
    continuation_small_signal_analysis(T, sys; whole_system(sys)..., kwargs...)

# MW of all the loads and of all the units at the solved base case
get_total_load(sys) =
    sum(get_loads(sys)) do load
        return get_base_power(load) * sum(
            getfield(load, name) for
            name in LOAD_POWERS if !contains(String(name), "reactive")
        )
    end
get_total_generation(sys) =
    sum(pairs(PSID.OperatingPoint(nothing, sys).powers)) do ((T, name), power)
        return first(power) * get_base_power(get_component(T, sys, name))
    end

# The transfer in MW from all the units to all the loads, in a system without the continuation
function grow_by_hand!(sys, transfer)
    load_factor = 1 + transfer / get_total_load(sys)
    unit_factor = 1 + transfer / get_total_generation(sys)
    for load in get_loads(sys), name in LOAD_POWERS
        setfield!(load, name, load_factor * getfield(load, name))
    end
    for unit in get_units(sys)
        get_bustype(get_bus(unit)) == ACBusTypes.REF && continue
        power = get_active_power_setpoint(unit, u"SU")
        set_active_power_setpoint!(unit, unit_factor * power * u"SU")
    end
    return sys
end

function hold_loads_at_constant_power!(sys)
    for load in get_components(StandardLoad, sys), part in (:active, :reactive)
        impedance = Symbol(:impedance_, part, :_power)
        setfield!(load, Symbol(:constant_, part, :_power), getfield(load, impedance))
        setfield!(load, impedance, 0.0)
    end
    return sys
end

const NO_PERTURBATION = PSID.Perturbation[]
new_analysis(T, sys) =
    small_signal_analysis(Simulation(T, sys, mktempdir(), (0.0, 1.0), NO_PERTURBATION))
sort_modes(values) = sort(values; by = λ -> (round(real(λ); digits = 5), imag(λ)))

@testset "The system at a transfer" begin
    sys = build_two_areas()
    loads = get_loads(sys)
    before = getfield.(loads, :impedance_active_power)
    path = PSID._make_transfer_path(sys, whole_system(sys)...; target = Inf, steps = 20)
    nose = PSID._get_transfer(path, PF.get_nose(path.results))
    for transfer in (0.9 * nose, 0.0, 337.0)
        found = PSID.OperatingPoint(PSID._solve_at_transfer!(path, transfer), path.sys)
        expected = PSID.OperatingPoint(nothing, grow_by_hand!(build_two_areas(), transfer))
        for (bus, voltage) in expected.voltages
            @test all(isapprox.(found.voltages[bus], voltage; atol = 1e-7))
        end
        for (unit, power) in expected.powers
            @test all(isapprox.(found.powers[unit], power; atol = 1e-6))
        end
    end
    @test getfield.(loads, :impedance_active_power) == before
    for (factor, is_solved) in ((0.999, true), (1.001, false))
        data = PSID._make_newton_data(grow_by_hand!(build_two_areas(), factor * nose))
        # It logs an error if it has no solution.
        @test with_logger(() -> PF.solve_power_flow!(data), NullLogger()) == is_solved
    end

    # The power flow can stop at its first step.
    (; stop_reason, base, direction, time_step) = path.results
    first_point = PF.get_points(path.results)[1:1]
    results =
        PF.ContinuationResults(
            first_point,
            nothing,
            stop_reason,
            base,
            direction,
            time_step,
        )
    single = PSID.TransferPath(path.sys, path.moved, results, path.unit)
    @test only(PF.get_converged(PSID._solve_at_transfer!(single, 0.0)))
end

@testset "Source and sink" begin
    sys = build_two_areas()
    units = sort!(get_units(sys); by = get_name)
    load_1, load_2 = sort!(get_loads(sys); by = get_name)
    # MW of each component with a transfer of 100 MW
    function get_changes(source, sink)
        path = PSID._make_transfer_path(sys, source, sink; target = 100.0, steps = 2)
        @test PF.get_stop_reason(path.results) == :target
        change(transfer) = PSID.OperatingPoint(
            PSID._solve_at_transfer!(path, transfer), path.sys,
        )
        old, new = change(0.0), change(100.0)
        unit_changes = map(units) do unit
            key = (ThermalStandard, get_name(unit))
            return get_base_power(unit) * (first(new.powers[key]) - first(old.powers[key]))
        end
        loads =
            [get_component(StandardLoad, path.sys, get_name(l)) for l in (load_1, load_2)]
        powers = getfield.(loads, :impedance_active_power) .* get_base_power.(loads)
        reactive = getfield.(loads, :impedance_reactive_power) .* get_base_power.(loads)
        return unit_changes, powers, reactive
    end
    is_reference = [get_bustype(get_bus(unit)) == ACBusTypes.REF for unit in units]
    others = findall(!, is_reference)
    base =
        [getfield(l, :impedance_active_power) * get_base_power(l) for l in (load_1, load_2)]
    base_q =
        [
            getfield(l, :impedance_reactive_power) * get_base_power(l) for
            l in (load_1, load_2)
        ]

    # One load: the others stay, and it keeps its power factor.
    changes, powers, reactive = get_changes(units[others[1:2]], [load_1])
    op = PSID.OperatingPoint(nothing, sys)
    shares = [
        first(op.powers[(ThermalStandard, get_name(u))]) * get_base_power(u) for
        u in units[others[1:2]]
    ]
    @test changes[others[1:2]] ≈ 100.0 .* shares ./ sum(shares) atol = 1e-6
    @test changes[others[3]] ≈ 0.0 atol = 1e-6
    @test powers ≈ base .+ [100.0, 0.0]
    @test reactive ≈ base_q .* powers ./ base

    # Between units no load changes, and between loads only the reference bus changes.
    changes, powers, _ = get_changes(units[others[1:1]], units[others[2:2]])
    @test changes[others] ≈ [100.0, -100.0, 0.0] atol = 1e-6
    @test powers ≈ base
    changes, powers, _ = get_changes([load_2], [load_1])
    @test changes[others] ≈ zeros(3) atol = 1e-6
    @test powers ≈ base .+ [100.0, -100.0]
    # The unit at the reference bus can be the source.
    changes, powers, _ = get_changes(units[is_reference], [load_1])
    @test changes[others] ≈ zeros(3) atol = 1e-6
    @test powers ≈ base .+ [100.0, 0.0]
end

@testset "Components that are out of service or given twice" begin
    sys = build_two_areas()
    load = first(sort!(get_loads(sys); by = get_name))
    bus = ACBus(;
        number = 99, name = "off", available = false, bustype = ACBusTypes.PQ,
        voltage_limits = (min = 0.9, max = 1.1),
        base_voltage = 230.0,
        input_basis = u"CU",
    )
    add_component!(sys, bus)
    off = StandardLoad(;
        name = "off", available = true, bus, base_power = 100.0,
        constant_active_power = 5.0, input_basis = u"CU",
    )
    add_component!(sys, off)
    function get_load_power(sink; transfer, kwargs...)
        path = PSID._make_transfer_path(
            sys, get_units(sys), sink; target = transfer, kwargs...)
        @test PF.get_stop_reason(path.results) == :target
        PSID._solve_at_transfer!(path, transfer)
        moved = get_component(StandardLoad, path.sys, get_name(load))
        return getfield(moved, :impedance_active_power) * get_base_power(moved)
    end
    before = getfield(load, :impedance_active_power) * get_base_power(load)
    @test get_load_power([load, off]; transfer = 50.0, steps = 2) ≈ before + 50.0
    @test get_load_power([load, load]; transfer = 50.0, steps = 2) ≈ before + 50.0
    # More steps than the largest number of points of PowerFlows
    @test get_load_power([load]; transfer = 20.0, steps = 600) ≈ before + 20.0
end

@testset "Arguments that have no meaning" begin
    sys = build_two_areas()
    units, loads = get_units(sys), get_loads(sys)
    analyze(source, sink; kwargs...) =
        continuation_small_signal_analysis(MassMatrixModel, sys; source, sink, kwargs...)
    @test_throws r"cannot be in the source" analyze(get_components(Line, sys), loads)
    @test_throws r"No component of the sink" analyze(units, StandardLoad[])
    @test_throws r"both the source and the sink" analyze([units; loads[1:1]], loads)
    other = build_system(PSIDSystems, "14 Bus Base Case")
    strange = get_component(ThermalStandard, other, "generator-6-1")
    @test_throws r"generator-6-1 not found" analyze([strange], loads)
    @test_throws r"ratio from 0 to 1" analyze(units, loads; min_damping = 1.5)
    @test_throws r"ratio from 0 to 1" analyze(units, loads; min_damping = -0.1)
    @test_throws r"`steps` is at least 1" analyze(units, loads; steps = 0)
    @test_throws r"`target` is larger than 0 MW.*-5" analyze(units, loads; target = -5.0)
    @test_throws r"power_flow is not a valid" analyze(units, loads; power_flow = nothing)
    set_available!(loads[1], false)
    @test_throws r"No component of the sink" analyze(units, loads[1:1])
end

@testset "Eigenvalues along the path, $(nameof(T))" for T in
                                                        (MassMatrixModel, ResidualModel)
    result = analyze_growth(T, build_two_areas(); target = 250.0, steps = 5)
    transfers, outputs = get_transfers(result), get_small_signal_outputs(result)
    @test get_stop_reason(result) == :target
    @test isempty(get_stop_message(result))
    @test first(transfers) == 0.0
    @test last(transfers) ≈ 250.0
    @test issorted(transfers)
    @test length(transfers) == length(outputs) >= 6
    @test !has_margin(result) && !has_nose(result)
    @test_throws r"Use `has_margin` first" get_margin(result)
    @test_throws r"Use `has_margin` first" get_critical_mode(result)
    @test_throws r"Use `has_nose` first" get_nose_transfer(result)
    for k in (1, length(transfers))
        sys = grow_by_hand!(build_two_areas(), transfers[k])
        expected = sort_modes(get_eigenvalues(new_analysis(T, sys)))
        # The zero of the angle reference has a rounding error.
        @test sort_modes(get_eigenvalues(outputs[k])) ≈ expected rtol = 1e-6
    end
end

@testset "A device that does not start ends the path" begin
    sys = build_system(PSIDSystems, "14 Bus Base Case")
    result = analyze_growth(MassMatrixModel, sys; steps = 40)
    @test get_stop_reason(result) == :device_start
    @test occursin(r"generator-\S+ is outside a limit", get_stop_message(result))
    @test last(get_transfers(result)) < 0.3 * get_nose_transfer(result)
    @test !has_margin(result)
end

"Growth rate in 1/s of the swing between the areas after a small kick, from the peaks of a run"
function swing_growth(sys, transfer)
    sim = Simulation(
        MassMatrixModel, grow_by_hand!(sys, transfer), mktempdir(), (0.0, 100.0),
        PerturbState(1.0, ("generator-1-1", :ω), 1e-5),
    )
    execute!(sim, Rodas5P(); abstol = 1e-11, reltol = 1e-9, enable_progress_bar = false)
    res = read_results(sim)
    speeds = [last(get_state_series(res, ("generator-$k-1", :ω); dt = 0.02)) for k in 1:4]
    y = speeds[3] .+ speeds[4] .- speeds[1] .- speeds[2]
    # The first 20 s have other modes too.
    is_peak(j) = y[j] > 0 && y[j - 1] < y[j] >= y[j + 1]
    peaks = filter(is_peak, 1001:(length(y) - 1))
    return last([ones(length(peaks)) (0.02 .* peaks)] \ log.(y[peaks]))
end

@testset "Transfer where the areas become unstable" begin
    result = analyze_growth(MassMatrixModel, build_two_areas())
    @test get_stop_reason(result) == :nose
    @test has_nose(result) && has_margin(result)
    margin = get_margin(result)
    @test get_nose_transfer(result) ≈ 889.3 atol = 0.5
    @test margin ≈ 543.0 atol = 0.5
    (; eigenvalue, damping, state) = get_critical_mode(result)
    @test imag(eigenvalue) / 2π ≈ 0.416 atol = 5e-3
    @test abs(damping) < 1e-6
    @test state[2] in (:δ, :ω)
    # The time domain has the same growth rate on each side of the margin.
    for transfer in margin .+ (-30.0, 30.0)
        sys = grow_by_hand!(build_two_areas(), transfer)
        modes = filter(
            mode -> 2 < abs(mode.eigenvalue) < 3,
            get_damping(new_analysis(MassMatrixModel, sys)),
        )
        expected = maximum(mode -> real(mode.eigenvalue), modes)
        @test sign(expected) == sign(transfer - margin)
        @test swing_growth(build_two_areas(), transfer) ≈ expected rtol = 0.05
    end

    early = analyze_growth(
        MassMatrixModel, build_two_areas(); min_damping = 0.015, target = 400.0,
    )
    @test 0.0 < get_margin(early) < margin
    @test get_critical_mode(early).damping ≈ 0.015 atol = 1e-6

    # The path of the mode between the areas
    mode = first(get_modes(result))
    @test mode.transfers == get_transfers(result)
    @test 100 * first(mode.damping) ≈ 1.82 atol = 0.05
    frequencies = imag.(mode.eigenvalues)
    @test maximum(abs, diff(log.(frequencies))) < 0.05
    crossing = findfirst(<(0), mode.damping)
    @test mode.transfers[crossing - 1] < margin < mode.transfers[crossing]
    early_crossing = findfirst(<(0.015), mode.damping)
    @test mode.transfers[early_crossing - 1] < get_margin(early) <
          mode.transfers[early_crossing]
    @test issorted(first.(getproperty.(get_modes(result), :damping)))
end

@testset "Warnings of the path" begin
    sys = build_two_areas()
    unit = get_component(ThermalStandard, sys, "generator-2-1")
    power = get_active_power_setpoint(unit, u"CU")
    for name in ("generator-1-1", "generator-2-1", "generator-3-1", "generator-4-1")
        wide = get_component(ThermalStandard, sys, name)
        setfield!(wide, :active_power_limits, (min = 0.0, max = 10.0))
        setfield!(wide, :reactive_power_limits, (min = -10.0, max = 10.0))
    end
    analyze() = analyze_growth(MassMatrixModel, sys; target = 160.0, steps = 8)
    is_limit(log) = occursin("passes a limit", log.message)
    logs, _ = Test.collect_test_logs(analyze; min_level = Logging.Warn)
    @test !any(is_limit, logs)
    setfield!(unit, :active_power_limits, (min = 0.0, max = 1.03 * power))
    logs, _ = Test.collect_test_logs(analyze; min_level = Logging.Warn)
    message = only(filter(is_limit, logs)).message
    @test occursin("generator-2-1", message)
    # The unit passes its limit after 3 % more power, at the next point of the path.
    transfer = parse(Float64, only(match(r"at the transfer (\S+) MW", message)))
    limit = 0.03 * get_total_generation(build_two_areas())
    @test limit < transfer <= limit + 21.0
    # The warnings of a build show one time, and not one time for each point.
    @test allunique(log.message for log in logs)
    # A limit that the unit passes without growth
    setfield!(unit, :active_power_limits, (min = 0.0, max = 0.5 * power))
    logs, _ = Test.collect_test_logs(analyze; min_level = Logging.Warn)
    @test !any(is_limit, logs)
end

@testset "Each warning of the path shows one time" begin
    shown = Test.TestLogger()
    logger = PSID.PathLogger(shown)
    warn_point(names, value) =
        with_logger(logger) do
            for name in names
                @warn "The voltage $value of $name is beyond its limit."
            end
        end
    warn_point(("generator-1", "generator-2"), 1.01)
    warn_point(("generator-1", "generator-2"), 1.02)
    # Another device with the same warning, later on the path
    warn_point(("generator-1", "generator-3"), -3.1e-5)
    @test [log.message for log in shown.logs] == [
        "The voltage 1.01 of generator-1 is beyond its limit.",
        "The voltage 1.01 of generator-2 is beyond its limit.",
        "The voltage -3.1e-5 of generator-3 is beyond its limit.",
    ]
end

@testset "An error that a build only logs shows" begin
    folder = joinpath(TEST_FILES_DIR, "benchmarks/psse/RENA")
    sys, _ = load_case(
        joinpath(folder, "ThreeBusRenewable.raw"),
        joinpath(folder, "ThreeBus_REN_A_DEFAULT_FLAG.dyr"),
    )
    unit = get_component(ThermalStandard, sys, "generator-103-1")
    setfield!(get_converter(get_dynamic_injector(unit)), :Vo_lim, 0.5)
    logs, result = Test.collect_test_logs(; min_level = Logging.Error) do
        return continuation_small_signal_analysis(
            MassMatrixModel, sys;
            source = [unit], sink = get_components(StaticLoad, sys), target = 5.0,
            steps = 2,
        )
    end
    @test last(get_transfers(result)) ≈ 5.0
    @test occursin("outside of inverter limits generator-103-1", only(logs).message)
end

@testset "A point without a linear model ends the path" begin
    sys = build_two_areas()
    unit = get_dynamic_injector(get_component(ThermalStandard, sys, "generator-2-1"))
    change = ControlReferenceChange(0.05, unit, :P_ref, 0.5)
    sim = Simulation(MassMatrixModel, sys, mktempdir(), (0.0, 0.1), change)
    @test PSID._try_small_signal_analysis(sim) isa PSID.SmallSignalOutput
    execute!(sim, Rodas5P(); enable_progress_bar = false)
    # The run changed the simulation, so its start is not at rest.
    reason, message = PSID._try_small_signal_analysis(sim)
    @test reason == :linear_model
    @test occursin("not an equilibrium", message)
end

"Output with one mode for each of the `eigenvalues`"
function make_output(eigenvalues...)
    damping = [
        (eigenvalue = complex(λ), damping = -real(λ) / abs(λ), state = ("unit", :x))
        for
        λ in eigenvalues if abs(λ) > 1e-6
    ]
    return PSID.SmallSignalOutput(
        zeros(0, 0), collect(ComplexF64, eigenvalues), zeros(ComplexF64, 0, 0),
        Dict{String, Dict{Symbol, Int}}(), true, Float64[], damping,
        Dict{String, Dict{Symbol, Array{Float64}}}(),
    )
end

"Margin from 11 points up to 400 MW, its mode, and the number of eigenvalue problems for it"
function search_margin(analyze; min_damping = 0.0)
    count = 0
    transfers = collect(0.0:40.0:400.0)
    margin, mode = PSID._find_margin(transfers, analyze.(transfers), min_damping) do x
        count += 1
        return analyze(x)
    end
    return margin, mode, count
end

@testset "Search of the margin" begin
    # A pair that crosses with curvature
    margin, mode, count =
        search_margin(
            x -> make_output(1e-3 * (x - 213.3) + 4e-6 * (x - 213.3)^2 + 5.0im, -3.0),
        )
    @test margin ≈ 213.3 atol = 1e-2
    @test imag(mode.eigenvalue) == 5.0
    @test count <= 10
    # A real mode near zero does not count, so the smallest distance jumps to the next mode.
    margin, mode, count = search_margin(x -> make_output(2e-3 * (x - 213.3), -0.3 + 2.0im))
    @test margin ≈ 213.3 atol = 0.1
    @test isreal(mode.eigenvalue) && real(mode.eigenvalue) > 0
    @test count <= 30
    # A real mode through infinity
    margin, mode, count = search_margin(x -> make_output(1 / (x - 213.3), -0.3 + 2.0im))
    @test margin ≈ 213.3 atol = 1e-2
    @test real(mode.eigenvalue) > 0
    @test count <= 30
    # A mode that is already at the limit at the last good point
    margin, _, _ = search_margin(x -> make_output(5e-7 + 1e-7 * x + 5.0im))
    @test 0.0 <= margin <= 5.0
    # No eigenvalues between the two points
    gap(x) =
        if 200.0 < x < 240.0
            (:device_start => "unit")
        else
            make_output(1e-3 * (x - 213.3) + 5.0im)
        end
    margin, mode, _ =
        @test_logs (:warn, r"between 200.0 and 240.0 MW.*unit") search_margin(gap)
    @test margin == 200.0
    @test real(mode.eigenvalue) > 0
end

@testset "Unstable at the base case" begin
    sys = hold_loads_at_constant_power!(build_two_areas())
    result = analyze_growth(MassMatrixModel, sys; target = 100.0, steps = 2)
    @test get_margin(result) == 0.0
    @test get_critical_mode(result).damping < 0.0
    @test last(get_transfers(result)) ≈ 100.0
end

@testset "Zero eigenvalues do not count" begin
    sys = build_two_areas()
    # Without controls no equation holds the speed, so the zero of the angles is double.
    for unit in get_components(ThermalStandard, sys)
        old = get_dynamic_injector(unit)
        remove_component!(sys, old)
        shaft = PSY.SingleMass(; H = 6.5, D = 0.0)
        model = DynamicGenerator(;
            name = get_name(unit), frequency_ref = 60.0,
            base_power = get_base_power(old),
            synchronous_machine_dynamics = machine_classic(), shaft,
            excitation_system_dynamics = avr_none(),
            turbine_governor_dynamics = tg_none(),
            power_system_stabilizer_dynamics = pss_none(),
        )
        add_component!(sys, model, unit)
    end
    result = analyze_growth(MassMatrixModel, sys; target = 50.0, steps = 2)
    eigenvalues = get_eigenvalues(first(get_small_signal_outputs(result)))
    @test count(λ -> abs(λ) < 1e-3, eigenvalues) == 2
    @test !has_margin(result)
end
