"""
Test the small signal results against closed forms: the reduction of blocks without time
constants, the damping of the modes, the participation factors and the mode shapes.
"""

import ControlSystemsBase

include(joinpath(TEST_FILES_DIR, "utils/input_cases.jl"))
include(joinpath(TEST_FILES_DIR, "utils/event_cases.jl"))

by_value(λ) = (round(real(λ); digits = 6), imag(λ))

# Eigenvalues of a unit without its stabilizer, closed through the transfer function of IEEEST
function closed_loop_eigenvalues(pss::PSY.IEEEST)
    unit = "generator-102-1"
    m = linearize(
        input_simulation(build_controls_case());
        inputs = [ControlInput(unit, :V_pss)],
        outputs = [ControlOutput(unit, :ω)],
    )
    s = ControlSystemsBase.tf("s")
    filter =
        (1 + pss.A5 * s + pss.A6 * s^2) /
        ((1 + pss.A1 * s + pss.A2 * s^2) * (1 + pss.A3 * s + pss.A4 * s^2))
    lead = (1 + pss.T1 * s) / (1 + pss.T2 * s) * (1 + pss.T3 * s) / (1 + pss.T4 * s)
    washout = pss.T5 * s / (1 + pss.T6 * s)
    stabilizer = ControlSystemsBase.ss(pss.Ks * filter * lead * washout)
    return ControlSystemsBase.poles(
        ControlSystemsBase.feedback(ControlSystemsBase.ss(m), -stabilizer),
    )
end

@testset "Test the eigenvalues of a stabilizer without filter constants" begin
    # Number of states of the filter: only its time constants that are not zero make one
    cases = [
        (;) => 0,
        (A1 = 0.05,) => 1,
        (A3 = 0.05,) => 1,
        (A1 = 1.013, A2 = 0.013) => 2,
        (A1 = 0.05, A2 = 0.01, A3 = 0.05, A4 = 0.01) => 4,
    ]
    n_unit =
        length(
            get_eigenvalues(small_signal_analysis(input_simulation(build_controls_case()))),
        )
    for (filter, n_filter) in cases
        pss = pss_input(; input_code = 1, filter...)
        expected = sort(closed_loop_eigenvalues(pss); by = by_value)
        for model in (ResidualModel, MassMatrixModel)
            sm = small_signal_analysis(
                input_simulation(build_controls_case(; pss = pss); model = model),
            )
            @test length(get_eigenvalues(sm)) == n_unit + 3 + n_filter
            @test maximum(abs, sort(get_eigenvalues(sm); by = by_value) .- expected) < 1e-8
            @test count(λ -> abs(λ) < 1e-6, get_eigenvalues(sm)) == 0
        end
    end
    # Electric torque and terminal voltage as the input
    for code in (3, 5)
        sm = small_signal_analysis(
            input_simulation(build_controls_case(; pss = pss_input(; input_code = code))),
        )
        @test length(get_eigenvalues(sm)) == n_unit + 3
        @test count(λ -> abs(λ) < 1e-6, get_eigenvalues(sm)) == 0
    end
end

@testset "Test the linear model of a stabilizer with a derivative" begin
    unit = "generator-102-1"
    inputs = [ControlInput(unit, signal) for signal in (:τm, :V_ref, :V_pss)]
    outputs = [ControlOutput(unit, signal) for signal in (:ω, :Vf, :P)]
    pss = pss_input(; input_code = 1, A5 = 0.05)
    open_loop =
        linearize(
            input_simulation(build_controls_case());
            inputs = inputs,
            outputs = outputs,
        )
    # x_p3 is the derivative of the speed
    m = linearize(
        input_simulation(build_controls_case(; pss = pss));
        inputs = inputs,
        outputs = [outputs; ControlOutput(unit, :x_p3)],
    )
    @test !((unit, :x_p3) in get_states(m)) && !((unit, :x_p4) in get_states(m))
    @test get_feedthrough_matrix(m)[4, :] ≈ [1 / (2 * PSY.get_H(shaft_damping())), 0.0, 0.0] atol =
        1e-6
    ω = [0.1, 1.0, 8.6, 100.0]
    G = frequency_response(open_loop, ω)
    H = frequency_response(m, ω)
    for (k, ω_k) in enumerate(ω)
        s = im * ω_k
        lead = (1 + pss.T1 * s) / (1 + pss.T2 * s) * (1 + pss.T3 * s) / (1 + pss.T4 * s)
        K = pss.Ks * (1 + pss.A5 * s) * lead * pss.T5 * s / (1 + pss.T6 * s)
        # The stabilizer adds K times the speed to its own input
        speed = G[1, :, k] ./ (1 - G[1, 3, k] * K)
        expected = G[:, :, k] .+ G[:, 3, k] .* K .* transpose(speed)
        @test H[1:3, :, k] ≈ expected rtol = 1e-7
        @test H[4, :, k] ≈ s .* speed rtol = 1e-7
    end
end

@testset "Test the errors of the reduction" begin
    names = [("unit", :x), ("unit", :y)]
    reduce_system(J, F) =
        PSID._reduce_linear_system(J, F, [0.0 1.0], [1.0, 0.0], names)
    # dx/dt = y and 0 = u - x, so y is the derivative of the input u
    @test_throws ":y" reduce_system([0.0 1.0; -1.0 0.0], [0.0; 1.0;;])
    # No equation has y
    @test_throws ":y" reduce_system([-1.0 0.0; 0.0 0.0], zeros(2, 0))
    # dx/dt = y and 0 = -x leaves no state
    @test isempty(reduce_system([0.0 1.0; -1.0 0.0], zeros(2, 0)).diff)

    # The LU grows to 2^7 in this matrix, so it finds a singular matrix and the SVD does not
    growth = [i == j || j == 8 ? 1.0 : (i > j ? -1.0 : 0.0) for i in 1:8, j in 1:8]
    J = zeros(10, 10)
    J[1, 1] = -1.0
    J[2:9, 2:9] = growth
    J[10, 10] = 1e-13
    names = [("unit", Symbol(:x, k)) for k in 1:10]
    reduce_system(J, names) = PSID._reduce_linear_system(
        J, zeros(10, 0), zeros(0, 10), [1.0; zeros(9)], names)
    @test_throws ":x10" reduce_system(J, names)
end

@testset "Test the warning of badly conditioned algebraic equations" begin
    names = [("unit", :x), ("unit", :y), ("unit", :z), ("unit", :v)]
    # y and z have almost the same equation, and v is well determined
    function reduce_system(gap; scale = 1.0)
        J = [-1.0 1.0 0.0 0.0; 1.0 1.0 1.0 0.0; 0.5 1.0 1.0+gap 0.0; 0.0 0.0 0.0 scale]
        return PSID._reduce_linear_system(
            J, zeros(4, 0), zeros(0, 4), [1.0, 0.0, 0.0, 0.0], names)
    end
    @test_logs (:warn, r"almost do not determine .*:y.*:z") reduce_system(1e-12)
    # A small or large scale alone loses no accuracy
    @test_logs reduce_system(0.1)
    @test_logs reduce_system(0.1; scale = 1e-12)
    @test_logs reduce_system(0.1; scale = 1e6)
end

# Classical machine on bus 2 with the given H, D and Xd_p. Bus 1 has the source of the case, or a
# second machine if there are two values.
function build_classical_case(; H, D, Xd_p)
    sys = build_input_case("psid_test_omib")
    unit = only(get_components(ThermalStandard, sys))
    remove_component!(sys, get_dynamic_injector(unit))
    units = [unit]
    if length(H) == 2
        source = only(get_components(Source, sys))
        bus = get_bus(source)
        remove_component!(sys, source)
        other = ThermalStandard(;
            name = "generator-101-1",
            available = true,
            status = PSY.OperationalStates.ONLINE,
            bus = bus,
            active_power_setpoint = 0.0,
            reactive_power_setpoint = 0.0,
            rating = 1.0,
            active_power_limits = (min = -1.0, max = 1.0),
            reactive_power_limits = (min = -1.0, max = 1.0),
            ramp_limits = nothing,
            operation_cost = PSY.ThermalGenerationCost(nothing),
            base_power = 100.0,
            input_basis = u"CU",
        )
        add_component!(sys, other)
        push!(units, other)
    end
    for (k, unit) in enumerate(units)
        device = DynamicGenerator(;
            name = get_name(unit),
            frequency_ref = 60.0,
            synchronous_machine_dynamics = BaseMachine(;
                R = 0.0,
                Xd_p = Xd_p[k],
                eq_p = 1.0,
            ),
            shaft = SingleMass(; H = H[k], D = D[k]),
            excitation_system_dynamics = avr_none(),
            turbine_governor_dynamics = tg_none(),
            power_system_stabilizer_dynamics = pss_none(),
        )
        add_component!(sys, device, unit)
    end
    return sys
end

# Synchronizing power of the case, dP/dδ, with a reactance behind the voltage of each bus
function synchronizing_power(X1, X2; V1 = 1.05, V2 = 1.04, X = 0.05, P = 0.5)
    V2 = V2 * cis(asin(P * X / (V1 * V2)))
    I = (V2 - V1) / (im * X)
    E1, E2 = V1 - im * X1 * I, V2 + im * X2 * I
    return abs(E1) * abs(E2) * cos(angle(E2 / E1)) / (X1 + X + X2)
end

@testset "Test the damping against the closed form of one classical machine" begin
    H, Xd_p = 3.148, 0.2995
    # 2H dω/dt = -K Δδ - D Δω and dδ/dt = Ωb Δω
    natural_frequency = sqrt(2π * 60.0 * synchronizing_power(5e-6, Xd_p) / 2H)
    for D in (0.0, 2.0, 20.0)
        sys = build_classical_case(; H = [H], D = [D], Xd_p = [Xd_p])
        ratio = D / 4H / natural_frequency
        for model in (ResidualModel, MassMatrixModel)
            sm = small_signal_analysis(input_simulation(sys; model = model))
            # The complex pair is one mode
            mode = only(get_damping(sm))
            @test mode.damping ≈ ratio atol = 1e-6
            @test mode.eigenvalue ≈
                  natural_frequency * complex(-ratio, sqrt(1 - ratio^2)) rtol = 1e-6
            @test first(mode.state) == "generator-102-1"
            table = summary_eigenvalues(sm)
            @test table[!, "Damping [%]"] ≈ fill(100 * ratio, 2) atol = 1e-4
            @test table[!, "Freq [Hz]"] ≈ fill(natural_frequency / 2π, 2) rtol = 1e-6
        end
    end
end

@testset "Test the damping and the participation factors of each mode" begin
    # The eigenvalues of this unit are all different, so their derivatives exist
    sm = small_signal_analysis(input_simulation(build_controls_case()))
    @test length(get_damping(sm)) == count(λ -> imag(λ) >= 0, get_eigenvalues(sm))
    @test is_stable(sm)
    table = summary_eigenvalues(sm)
    factors = summary_participation_factors(sm)
    # The product of the eigenvectors is the derivative of the eigenvalue to the diagonal of A
    function eigenvalue_shift(ix, k; h = 1e-5)
        up, down = map((h, -h)) do step
            A = copy(get_reduced_jacobian(sm))
            A[ix, ix] += step
            argmin(λ -> abs(λ - get_eigenvalues(sm)[k]), LinearAlgebra.eigvals(A))
        end
        return abs(up - down) / 2h
    end
    for mode in get_damping(sm)
        k = findfirst(==(mode.eigenvalue), get_eigenvalues(sm))
        shifts = [eigenvalue_shift(ix, k) for ix in eachindex(get_eigenvalues(sm))]
        shifts ./= sum(shifts)
        for (device, states) in get_participation_factors(sm), (state, values) in states
            @test values[k] ≈ shifts[get_state_index(sm, device, state)] atol = 1e-5
        end
        device, state = mode.state
        @test shifts[get_state_index(sm, device, state)] ≈ maximum(shifts) atol = 1e-5
        @test table[k, "Most Associated"] == "$device $state"
        @test table[k, "Damping [%]"] == 100 * mode.damping
        @test table[k, "Part. Factor"] == maximum(factors[!, "λ_$k"])
        @test sum(factors[!, "λ_$k"]) ≈ 1.0 atol = 1e-6
    end

    # Without damping and without a source, the eigenvalue of zero is double
    sys = build_classical_case(; H = [3.0, 6.0], D = [0.0, 0.0], Xd_p = [0.3, 0.4])
    sm = small_signal_analysis(input_simulation(sys))
    @test count(λ -> abs(λ) < 1e-4, get_eigenvalues(sm)) == 2
    factors = summary_participation_factors(sm)
    @test all(k -> sum(factors[!, "λ_$k"]) ≈ 1.0, 1:4)
end

@testset "Test that an eigenvalue of zero has no damping and does not decide the stability" begin
    # Without a source, the angle reference gives an eigenvalue of zero
    sys = build_classical_case(; H = [3.0, 6.0], D = [1.0, 2.0], Xd_p = [0.3, 0.4])
    sm = small_signal_analysis(input_simulation(sys))
    @test count(λ -> abs(λ) < 1e-6, get_eigenvalues(sm)) == 1
    @test is_stable(sm)
    @test !any(mode -> isnan(mode.damping), get_damping(sm))
    @test imag(argmin(mode -> mode.damping, get_damping(sm)).eigenvalue) > 1
    @test count(isnan, summary_eigenvalues(sm)[!, "Damping [%]"]) == 1
    # The rounding of the zero has both signs
    @test PSID._determine_stability(ComplexF64[1e-13, -1.0])
    @test !PSID._determine_stability(ComplexF64[1e-5, -1.0])
end

@testset "A bypassed block adds an eigenvalue of zero without a source" begin
    # The third state never moves
    J = [0.0 1.0 0.0; 0.0 -1.0 0.0; 0.0 0.0 0.0]
    message =
        r"each state that never moves, such as that of a bypassed block, adds one more"
    eigenvalues, _ = @test_logs (:warn, message) PSID._get_eigenvalues(J, true)
    @test count(iszero, eigenvalues) == 2
    @test PSID._determine_stability(eigenvalues)
end

@testset "Test the mode shape against the closed form of two classical machines" begin
    H, Xd_p, decay = [3.0, 6.0], [0.3, 0.4], 0.2
    # With D proportional to H, both speeds decay at the same rate
    sys = build_classical_case(; H = H, D = 2 * decay .* H, Xd_p = Xd_p)
    K = synchronizing_power(Xd_p[2], Xd_p[1])
    natural_frequency = sqrt(2π * 60.0 * K * sum(1 ./ 2H))
    λ = -decay / 2 + im * sqrt(natural_frequency^2 - decay^2 / 4)
    for model in (ResidualModel, MassMatrixModel)
        sm = small_signal_analysis(input_simulation(sys; model = model))
        for expected in (λ, conj(λ))
            mode = argmin(
                k -> abs(get_eigenvalues(sm)[k] - expected),
                eachindex(get_eigenvalues(sm)),
            )
            @test get_eigenvalues(sm)[mode] ≈ expected rtol = 1e-6
            # The momentum 2H1 ω1 + 2H2 ω2 stays constant, so the heavy machine moves less
            shape = summary_mode_shape(sm, mode)
            @test shape[!, "Name"] == ["generator-102-1", "generator-101-1"]
            @test shape[!, "Magnitude"] ≈ [1.0, H[1] / H[2]] rtol = 1e-6
            @test abs.(shape[!, "Angle [deg]"]) ≈ [0.0, 180.0] atol = 1e-4
        end
        mode = argmin(k -> abs(get_eigenvalues(sm)[k]), eachindex(get_eigenvalues(sm)))
        @test_throws "does not move the state :ω" summary_mode_shape(sm, mode)
        # The eigenvalue of zero turns both angles together
        @test_throws "No device of the system has the state :Vf" summary_mode_shape(
            sm,
            mode;
            state = :Vf,
        )
        @test_throws BoundsError summary_mode_shape(sm, 5)
    end
end

@testset "The analysis after a run needs an equilibrium, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = build_event_omib()
    eigenvalues(sim; kwargs...) =
        sort(get_eigenvalues(small_signal_analysis(sim; kwargs...)); by = by_value)
    # A run without a change of the system
    sim = run_event_case(model, solver, sys, PSID.Perturbation[])
    before = eigenvalues(sim)
    @test before == eigenvalues(event_simulation(model, sys, PSID.Perturbation[]))

    # After the trip, the start is not an equilibrium of the new network
    trip = BranchTrip(0.1, Line, "second-circuit")
    sim = run_event_case(model, solver, sys, trip; tspan = (0.0, 100.0))
    @test_throws "not an equilibrium" small_signal_analysis(sim)
    @test_throws "get_final_operating_point" small_signal_analysis(sim)
    # The run ends at rest, and its states give the modes of the new network
    operating_point = get_final_operating_point(sim)
    after = @test_logs min_level = Logging.Warn eigenvalues(sim; operating_point)
    @test maximum(abs, after - before) > 0.1
    # States in motion give a result with a warning
    @test_logs (:warn, r"not an equilibrium") small_signal_analysis(
        sim;
        operating_point = event_solution(sim)(0.3),
    )
end

@testset "The analysis refuses an option that it does not know" begin
    sim = input_simulation(build_controls_case())
    @test_throws "operating_pont" small_signal_analysis(
        sim;
        operating_pont = sim.x0_init,
    )
end

@testset "The operating point at the end of a run, $model" for (model, solver) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = build_event_omib()
    trip = BranchTrip(0.1, Line, "second-circuit")
    sim = event_simulation(model, sys, trip)
    @test_throws "no finished run" get_final_operating_point(sim)
    execute!(sim, solver)
    x = get_final_operating_point(sim)
    @test x == last(event_solution(sim).u)
    # The vector is new
    x .= 0.0
    @test get_final_operating_point(sim) == last(event_solution(sim).u)

    # The same values if the results do not have the end, which IDA always saves
    execute!(sim, solver; saveat = [0.5])
    @test last(event_solution(sim).t) == (model == MassMatrixModel ? 0.5 : 2.0)
    expected = get_final_operating_point(run_event_case(model, solver, sys, trip))
    @test get_final_operating_point(sim) ≈ expected atol = 1e-3

    PSID.build!(sim)
    @test_throws "no finished run" get_final_operating_point(sim)
    @test execute!(sim, solver; maxiters = 1) == PSID.SIMULATION_FAILED
    @test_throws "no finished run" get_final_operating_point(sim)
    @test_throws "make a new `Simulation`" get_final_operating_point(sim)
end

@testset "The analyses refuse a simulation that failed to build" begin
    sys = build_event_omib()
    log_level = Logging.Error + 1
    trip = BranchTrip(0.1, Line, "unknown")
    sim = event_simulation(ResidualModel, sys, trip; console_level = log_level)
    @test sim.status == PSID.BUILD_FAILED
    options = (inputs = ControlInput[], outputs = ControlOutput[])
    # Also after a run, which changes the status
    for _ in 1:2
        @test_throws "failed to build" small_signal_analysis(sim)
        @test_throws "failed to build" linearize(sim; options...)
        @test execute!(sim, IDA(); console_level = log_level) == PSID.SIMULATION_FAILED
    end
    @test_throws "make a new `Simulation`" get_final_operating_point(sim)
end

@testset "The start of an analysis does not have the input signals, $model" for (
    model,
    solver,
) in (
    (ResidualModel, IDA()),
    (MassMatrixModel, Rodas5P()),
)
    sys = build_event_omib()
    name = PSY.get_name(only(get_components(PSY.DynamicGenerator, sys)))
    input = ControlInput(name, :τm)
    options = (inputs = [input], outputs = [ControlOutput(name, :ω)])
    plain = event_simulation(model, sys, PSID.Perturbation[])
    sim = event_simulation(model, sys, InputSignal(input, t -> 0.01))
    # Before and after a run, which leaves the signal in the model
    for _ in 1:2
        @test get_eigenvalues(small_signal_analysis(sim)) ==
              get_eigenvalues(small_signal_analysis(plain))
        @test get_state_matrix(linearize(sim; options...)) ==
              get_state_matrix(linearize(plain; options...))
        execute!(sim, solver)
    end
end

@testset "The modes near given frequencies are those of the dense analysis, $model" for model in
                                                                                        (
    ResidualModel,
    MassMatrixModel,
)
    sys = build_system(PSIDSystems, "psid_11bus_andes")
    sim = Simulation(model, sys, mktempdir(), (0.0, 1.0); console_level = Logging.Error)
    dense = small_signal_analysis(sim)
    near = small_signal_analysis(sim; frequencies = 0.0:0.5:3.0)
    distance(λ, others) = minimum(abs, others .- λ) / (1 + abs(λ))
    @test all(λ -> distance(λ, get_eigenvalues(dense)) < 1e-6, get_eigenvalues(near))
    # The band of the search has all the modes of the dense analysis
    in_band = filter(λ -> 0 <= imag(λ) <= 6π && real(λ) > -3, get_eigenvalues(dense))
    @test length(in_band) > 5
    @test all(λ -> distance(λ, get_eigenvalues(near)) < 1e-6, in_band)
    @test is_stable(near) == is_stable(dense)
    @test isempty(get_reduced_jacobian(near))

    # The mode of the areas has the same damping, participation factors and shape
    area(sm) =
        argmin(k -> abs(get_eigenvalues(sm)[k] - 3.5im), eachindex(get_eigenvalues(sm)))
    k, j = area(near), area(dense)
    for (name, states) in get_participation_factors(near), (state, values) in states
        @test values[k] ≈ get_participation_factors(dense)[name][state][j] atol = 1e-6
    end
    shapes = summary_mode_shape.((near, dense), (k, j))
    @test shapes[1].Name == shapes[2].Name
    @test shapes[1].Magnitude ≈ shapes[2].Magnitude rtol = 1e-6
    @test nrow(summary_eigenvalues(near)) == length(get_eigenvalues(near))
    for frequencies in (Float64[], [-1.0], [NaN])
        @test_throws "values in Hz" small_signal_analysis(sim; frequencies)
    end
end

@testset "The mode between two equal machines has the factors of the dense analysis" begin
    # The two machines have the same data, so a search from equal values does not see this mode.
    sys = build_classical_case(; H = [3.0, 3.0], D = [1.2, 1.2], Xd_p = [0.3, 0.3])
    sim = input_simulation(sys)
    dense = small_signal_analysis(sim)
    near = small_signal_analysis(sim; frequencies = [2.0])
    k, j = (findfirst(λ -> imag(λ) > 1.0, get_eigenvalues(sm)) for sm in (near, dense))
    for (name, states) in get_participation_factors(near), (state, values) in states
        @test values[k] ≈ get_participation_factors(dense)[name][state][j] atol = 1e-8
    end
end

@testset "The modes near given frequencies do not have the states that a block ties, input $input_code" for input_code in
                                                                                                            (
    1,
    5,
)
    # The derivative of the input has no state, so a state of the filter follows the input.
    pss = pss_input(; input_code, A5 = 0.05)
    sim = input_simulation(build_controls_case(; pss))
    dense = small_signal_analysis(sim)
    near = small_signal_analysis(sim; frequencies = 0.0:0.5:3.0)
    nearest = [argmin(abs.(get_eigenvalues(dense) .- λ)) for λ in get_eigenvalues(near)]
    @test !isempty(nearest) && allunique(nearest)
    @test get_eigenvalues(near) ≈ get_eigenvalues(dense)[nearest] rtol = 1e-6
    factors = get_participation_factors(dense)
    for (name, states) in get_participation_factors(near)
        @test keys(states) == keys(factors[name])
        for (state, values) in states
            @test values ≈ factors[name][state][nearest] atol = 1e-6
        end
    end
end
