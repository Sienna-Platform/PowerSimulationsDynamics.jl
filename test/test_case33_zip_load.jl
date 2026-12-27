"""
Validation PSSE/ZIP:
This case study defines a three bus system with an infinite bus, GENROU and a load.
The fault drop the line connecting the infinite bus and GENROU.
"""

##################################################
############### SOLVE PROBLEM ####################
##################################################

names = ["ConstantPower", "ConstantCurrent"]
load_models = ["ConstantPower", "ConstantCurrent"]
raw_file = joinpath(TEST_FILES_DIR, "benchmarks/psse/LOAD/ThreeBusMulti.raw")
dyr_file = joinpath(TEST_FILES_DIR, "benchmarks/psse/LOAD/ThreeBus_GENROU.dyr")

initial_conditions = test33_zipload_x0_init
eigs_values = [test33_eigvals_constantP, test33_eigvals_constantI]
csv_files = (
    joinpath(TEST_FILES_DIR, "benchmarks/psse/LOAD/constantpower.csv"),
    joinpath(TEST_FILES_DIR, "benchmarks/psse/LOAD/constantcurrent.csv"),
)

tspan = (0.0, 20.0)

function test_zipload_implicit(csv_file, eigs_value, load_model)
    path = (joinpath(pwd(), "test-psse-zipload"))
    !isdir(path) && mkdir(path)
    try
        sys, _ = load_case(raw_file, dyr_file)
        if load_model == "ConstantPower"
            for l in get_components(PSY.StandardLoad, sys)
                transform_load_to_constant_power(l)
            end
        else
            for l in get_components(PSY.StandardLoad, sys)
                transform_load_to_constant_current(l)
            end
        end

        # Define Simulation Problem
        sim = Simulation!(
            ResidualModel,
            sys,
            path,
            tspan,
            BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1"), #Type of Fault
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in initial_conditions
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end

        @test (diff_val[1] < 1e-3)

        # Obtain small signal results for initial conditions
        small_sig = small_signal_analysis(sim)
        eigs = small_sig.eigenvalues
        @test small_sig.stable

        #Test Eigenvalues
        @test LinearAlgebra.norm(eigs - eigs_value) < 1e-3

        # Solve problem
        @test execute!(sim, IDA(); abstol = 1e-9, saveat = 0.005) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)

        # Obtain data for voltages
        series = get_voltage_magnitude_series(results, 102)
        t_psid = series[1]
        v2_psid = series[2]
        _, v3_psid = get_voltage_magnitude_series(results, 103)

        M = get_csv_data(csv_file)
        t_psse = M[:, 1]
        v2_psse = M[:, 2]
        v3_psse = M[:, 4]

        #TODO: Test for LoadPower
        p = get_activepower_series(results, "load1031")

        # Test Transient Simulation Results
        @test LinearAlgebra.norm(v2_psid - v2_psse, Inf) <= 5e-2
        @test LinearAlgebra.norm(v3_psid - v3_psse, Inf) <= 5e-2
        @test LinearAlgebra.norm(t_psid - round.(t_psse, digits = 3)) == 0.0
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

function test_zipload_mass_matrix(csv_file, eigs_value, load_model)
    path = (joinpath(pwd(), "test-psse-zipload"))
    !isdir(path) && mkdir(path)
    try
        sys, _ = load_case(raw_file, dyr_file)
        if load_model == "ConstantPower"
            for l in get_components(PSY.StandardLoad, sys)
                transform_load_to_constant_power(l)
            end
        else
            for l in get_components(PSY.StandardLoad, sys)
                transform_load_to_constant_current(l)
            end
        end

        # Define Simulation Problem
        sim = Simulation!(
            MassMatrixModel,
            sys,
            path,
            tspan,
            BranchTrip(1.0, Line, "BUS 1-BUS 2-i_1"), #Type of Fault
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in initial_conditions
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end

        @test (diff_val[1] < 1e-3)

        # Obtain small signal results for initial conditions
        small_sig = small_signal_analysis(sim)
        eigs = small_sig.eigenvalues
        @test small_sig.stable

        #Test Eigenvalues
        @test LinearAlgebra.norm(eigs - eigs_value) < 1e-3

        # Solve problem
        @test execute!(sim, Rodas4(); abstol = 1e-9, saveat = 0.005) ==
              PSID.SIMULATION_FINALIZED
        results = read_results(sim)

        # Obtain data for voltages
        series = get_voltage_magnitude_series(results, 102)
        t_psid = series[1]
        v2_psid = series[2]
        _, v3_psid = get_voltage_magnitude_series(results, 103)

        M = get_csv_data(csv_file)
        t_psse = M[:, 1]
        v2_psse = M[:, 2]
        v3_psse = M[:, 4]

        # Test Transient Simulation Results
        @test LinearAlgebra.norm(v2_psid - v2_psse, Inf) <= 5e-2
        @test LinearAlgebra.norm(v3_psid - v3_psse, Inf) <= 5e-2
        @test LinearAlgebra.norm(t_psid - round.(t_psse, digits = 3)) == 0.0
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

@testset "Test 33 ZIPLoad ResidualModel" begin
    for (ix, name) in enumerate(names)
        @testset "$(name)" begin
            csv_file = csv_files[ix]
            eigs_value = eigs_values[ix]
            load_model = load_models[ix]
            test_zipload_implicit(csv_file, eigs_value, load_model)
        end
    end
end

@testset "Test 33 ZIPLoad ResidualModel" begin
    for (ix, name) in enumerate(names)
        @testset "$(name)" begin
            csv_file = csv_files[ix]
            eigs_value = eigs_values[ix]
            load_model = load_models[ix]
            test_zipload_mass_matrix(csv_file, eigs_value, load_model)
        end
    end
end

# Current of a load at one bus, and its derivatives by the two parts of the voltage.
function zip_load_current(V_ref, terms, exp_params, voltage)
    names = Dict("load $ix" => ix for ix in eachindex(exp_params))
    load =
        PSID.StaticLoadWrapper(
            ACBus(nothing),
            V_ref,
            0.0,
            terms...,
            exp_params,
            names,
            PSY.ElectricLoad[],
            1,
        )
    function current(V)
        I_R, I_I = zeros(eltype(V), 1), zeros(eltype(V), 1)
        PSID.mdl_zip_load!(V[1], V[2], I_R, I_I, load)
        return [only(I_R), only(I_I)]
    end
    return current(voltage), PSID.ForwardDiff.jacobian(current, voltage)
end

@testset "Loads without current or power terms at zero voltage" begin
    P, Q, V_ref = 1.2, 0.4, 1.05
    admittance = -[P Q; -Q P] / V_ref^2
    off = PSID.ExpLoadParams(0.0, 0.7, 0.0, 1.3)
    impedance = PSID.ExpLoadParams(P, 2.0, Q, 2.0)
    zip_terms = (0.0, 0.0, P, 0.0, 0.0, Q)
    no_terms = ntuple(_ -> 0.0, 6)
    for (terms, exp_params, derivative) in (
        (zip_terms, PSID.ExpLoadParams[], admittance),
        (zip_terms, [off], admittance),
        (no_terms, [impedance], admittance),
        (no_terms, [off], zero(admittance)),
    )
        current, jacobian = zip_load_current(V_ref, terms, exp_params, [0.0, 0.0])
        @test iszero(current)
        @test jacobian ≈ derivative
    end
    # Above an exponent of 1 the current goes to zero with the voltage.
    for exponent in (1.2, 1.5, 3.0)
        load = [PSID.ExpLoadParams(P, exponent, Q, exponent)]
        current, jacobian = zip_load_current(V_ref, no_terms, load, [0.0, 0.0])
        @test iszero(current)
        @test all(isfinite, jacobian)
        @test jacobian[1, 1] < 0.0
        current, _ = zip_load_current(V_ref, no_terms, load, [2e-6, 0.0])
        @test current ≈ -[P, -Q] / 2e-6 * (2e-6 / V_ref)^exponent
    end
    current, _ = zip_load_current(
        V_ref,
        no_terms,
        [PSID.ExpLoadParams(P, 1.0, Q, 1.0)],
        [0.0, 0.0],
    )
    @test all(isnan, current)
    # The current of the other loads has no limit at zero voltage.
    for terms in ((1.0, 0.0, 0.0, 0.0, 0.0, 0.0), (0.0, 1.0, 0.0, 0.0, 0.0, 0.0))
        current, _ = zip_load_current(V_ref, terms, PSID.ExpLoadParams[], [0.0, 0.0])
        @test all(isnan, current)
    end
end
