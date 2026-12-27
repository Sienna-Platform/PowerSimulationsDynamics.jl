"""
Case 28:
This case studies a OMIB with a simple Periodic Variable Source with a single frequency component.
There is no fault, however, the system is not in steady state due to the changing source.
"""

##################################################
############### LOAD DATA ########################
##################################################

include(joinpath(TEST_FILES_DIR, "data_tests/test28.jl"))

##################################################
############### SOLVE PROBLEM ####################
##################################################

tspan = (0.0, 1.0);
tsteps = tspan[1]:0.1:tspan[2]

@testset "Test 28 Periodic Variable Source ResidualModel" begin
    path = (joinpath(pwd(), "test-28"))
    !isdir(path) && mkdir(path)
    try
        #Define Simulation Problem
        sim = Simulation!(
            ResidualModel,
            sys, # system
            path,
            tspan;
            power_flow = artifact,
        )

        #Solve problem
        @test execute!(sim, IDA(); saveat = tsteps) == PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        pvs = collect(get_components(PeriodicVariableSource, sys))[1]

        #get time domain results from PVS data
        Vt = zeros(length(tsteps)) .+ get_internal_voltage_bias(pvs)
        ω_V = get_internal_voltage_frequencies(pvs)
        for (ix, A) in enumerate(get_internal_voltage_coefficients(pvs))
            Vt += A[1] * sin.(ω_V[ix] .* tsteps) + A[2] * cos.(ω_V[ix] .* tsteps)
        end
        θt = zeros(length(tsteps)) .+ get_internal_angle_bias(pvs)
        ω_θ = get_internal_angle_frequencies(pvs)
        for (ix, A) in enumerate(get_internal_angle_coefficients(pvs))
            θt += A[1] * sin.(ω_θ[ix] .* tsteps) + A[2] * cos.(ω_θ[ix] .* tsteps)
        end

        #Obtain simulation data
        Vt_sim = get_state_series(results, ("InfBus", :Vt))
        θt_sim = get_state_series(results, ("InfBus", :θt))

        @test LinearAlgebra.norm(Vt .- Vt_sim[2]) <= 5e-3
        @test LinearAlgebra.norm(θt .- θt_sim[2]) <= 5e-3
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

@testset "Test 28 Periodic Variable Source MassMatrixModel" begin
    path = (joinpath(pwd(), "test-28"))
    !isdir(path) && mkdir(path)
    try
        #Define Simulation Problem
        sim = Simulation!(
            MassMatrixModel,
            sys, # system
            path,
            tspan;
            power_flow = artifact,
        )

        #Solve problem
        @test execute!(sim, Rodas4(); saveat = tsteps) == PSID.SIMULATION_FINALIZED
        results = read_results(sim)
        pvs = collect(get_components(PeriodicVariableSource, sys))[1]

        #get time domain results from PVS data
        Vt = zeros(length(tsteps)) .+ get_internal_voltage_bias(pvs)
        ω_V = get_internal_voltage_frequencies(pvs)
        for (ix, A) in enumerate(get_internal_voltage_coefficients(pvs))
            Vt += A[1] * sin.(ω_V[ix] .* tsteps) + A[2] * cos.(ω_V[ix] .* tsteps)
        end
        θt = zeros(length(tsteps)) .+ get_internal_angle_bias(pvs)
        ω_θ = get_internal_angle_frequencies(pvs)
        for (ix, A) in enumerate(get_internal_angle_coefficients(pvs))
            θt += A[1] * sin.(ω_θ[ix] .* tsteps) + A[2] * cos.(ω_θ[ix] .* tsteps)
        end

        #Obtain simulation data
        Vt_sim = get_state_series(results, ("InfBus", :Vt))
        θt_sim = get_state_series(results, ("InfBus", :θt))

        @test LinearAlgebra.norm(Vt .- Vt_sim[2]) <= 5e-3
        @test LinearAlgebra.norm(θt .- θt_sim[2]) <= 5e-3
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

# The voltage has more terms than the angle, at other frequencies.
pvs_two_series(source) = PeriodicVariableSource(;
    name = get_name(source),
    R_th = get_R_th(source, u"CU"),
    X_th = get_X_th(source, u"CU"),
    internal_voltage_bias = 1.0,
    internal_voltage_frequencies = [2 * pi, 6 * pi],
    internal_voltage_coefficients = [(0.02, 0.01), (0.0, 0.03)],
    internal_angle_bias = 0.0,
    internal_angle_frequencies = [pi],
    internal_angle_coefficients = [(0.05, 0.02)],
)

function build_two_series()
    omib, omib_artifact = load_case(sys_dir)
    add_source_to_ref(omib)
    generator = first(get_components(Generator, omib))
    add_component!(omib, dyn_gen_second_order(generator), generator)
    infinite_bus = first(get_components(Source, omib))
    add_component!(omib, pvs_two_series(infinite_bus), infinite_bus)
    return omib, omib_artifact
end

@testset "Test 28 Periodic Variable Source with its own voltage frequencies, start at $t_start s" for t_start in
                                                                                                      (
    0.0,
    0.37,
    -0.25,
)
    series(bias, frequencies, coefficients, t) =
        bias + sum(
            a * sin(ω * t) + b * cos(ω * t) for
            (ω, (a, b)) in zip(frequencies, coefficients)
        )

    omib, omib_artifact = build_two_series()
    times = t_start .+ tsteps
    sim = Simulation(
        ResidualModel,
        omib,
        mktempdir(),
        (t_start, last(times));
        power_flow = omib_artifact,
    )
    @test execute!(sim, IDA(); abstol = 1e-8, reltol = 1e-8, saveat = times) ==
          PSID.SIMULATION_FINALIZED
    results = read_results(sim)
    # The simulation starts from the power flow, so the bias of the source changes.
    model = first(get_components(PeriodicVariableSource, PSID.get_system(sim)))
    for (state, bias, frequencies, coefficients) in (
        (
            :Vt,
            get_internal_voltage_bias(model),
            get_internal_voltage_frequencies(model),
            get_internal_voltage_coefficients(model),
        ),
        (
            :θt,
            get_internal_angle_bias(model),
            get_internal_angle_frequencies(model),
            get_internal_angle_coefficients(model),
        ),
    )
        t, values = get_state_series(results, ("InfBus", state))
        # The source is at rest before t = 0.
        expected = [series(bias, frequencies, coefficients, max(ti, 0.0)) for ti in t]
        @test maximum(abs, values - expected) < 1e-5
        @test maximum(abs, values .- values[1]) > 1e-2
    end
end

@testset "A periodic source moves from the first instant" begin
    omib, omib_artifact = build_two_series()
    start(model) = Simulation(model, omib, mktempdir(), tspan; power_flow = omib_artifact)
    sim = start(ResidualModel)
    # The rates of the two series at t = 0
    states = PSID.make_global_state_map(sim.inputs)["InfBus"]
    @test sim.problem.du0[states[:Vt]] ≈ 0.02 * 2π
    @test sim.problem.du0[states[:θt]] ≈ 0.05 * π
    @test execute!(sim, IDA(); abstol = 1e-9, reltol = 1e-9) == PSID.SIMULATION_FINALIZED

    # The first step of a run from the start has the same rate.
    sim = start(MassMatrixModel)
    dx = similar(sim.x0_init)
    sim.problem.f(dx, sim.x0_init, sim.inputs, 0.0)
    @test dx[states[:Vt]] ≈ 0.02 * 2π
    # The source is at rest before the start, so a linear model accepts it.
    input = ControlInput("generator-102-1", :P_ref)
    lin = linearize(sim; inputs = [input], outputs = [ControlOutput("generator-102-1", :ω)])
    @test all(isfinite, lin.A)
end

@testset "The solver gets the time derivative of a periodic source" begin
    omib, omib_artifact = build_two_series()
    start(system, artifact) =
        Simulation(MassMatrixModel, system, mktempdir(), tspan; power_flow = artifact)

    # The second derivatives of the two series
    sim = start(omib, omib_artifact)
    states = PSID.make_global_state_map(sim.inputs)["InfBus"]
    bend(ω, a, b, t) = -ω^2 * (a * sin(ω * t) + b * cos(ω * t))
    dT = similar(sim.x0_init)
    for t in (0.0, 0.13, 0.5, 2.5)
        fill!(dT, NaN)
        sim.problem.f.tgrad(dT, sim.x0_init, sim.inputs, t)
        @test dT[states[:Vt]] ≈ bend(2π, 0.02, 0.01, t) + bend(6π, 0.0, 0.03, t) atol =
            1e-3
        @test dT[states[:θt]] ≈ bend(π, 0.05, 0.02, t) atol = 1e-3
        dT[[states[:Vt], states[:θt]]] .= 0.0
        @test iszero(dT)
    end

    # With a derivative of zero, Rodas5P takes 1085 steps in case 28, with an error of 4.8e-6.
    function run_case(; tolerance)
        sim = start(sys, artifact)
        @test execute!(
            sim,
            Rodas5P();
            abstol = tolerance,
            reltol = tolerance,
            saveat = tsteps,
        ) == PSID.SIMULATION_FINALIZED
        solution = read_results(sim).solution
        return reduce(hcat, solution.u), solution.stats.naccept
    end
    strict, _ = run_case(; tolerance = 1e-10)
    values, n_steps = run_case(; tolerance = 1e-6)
    @test n_steps < 300
    @test maximum(abs, values .- strict) < 2e-6
end
