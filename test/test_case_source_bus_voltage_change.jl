"""
Case 27:
This case study a three bus system with 1 machine (One d- One q-: 4th order model), a VSM of 19 states and an infinite source.
The test changes botht he voltage magnitude and phase angle of the source bus.
"""

using PowerSystems: @u_str

##################################################
############### LOAD DATA ########################
##################################################

# Use the sme test data as Test 09
threebus_sys, artifact = load_psid_case("psid_test_threebus_machine_vsm")

##################################################
############### SOLVE PROBLEM ####################
##################################################

####### Changing magnitude of votlage at source bus #########

# time span
tspan = (0.0, 20.0);
case_source = collect(PSY.get_components(PSY.Source, threebus_sys))[1]

# Define Fault using Callbacks
V_source_change = SourceBusVoltageChange(1.0, case_source, :V_ref, 1.02)

@testset "Test 27 Source Bus Voltage Magnitude Perturbation ResidualModel" begin
    path = mktempdir()
    try
        # Define Simulation Problem
        sim = Simulation(
            ResidualModel,
            threebus_sys, # system
            path,
            tspan,
            V_source_change;
            power_flow = artifact,
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in test09_x0_init
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end
        @test (diff_val[1] < 1e-3)

        # Solve problem
        execute!(sim, IDA(); abstol = 1e-4, reltol = 1e-4)
        results = read_results(sim)

        # Obtain data for angles
        series = get_state_series(results, ("generator-103-1", :θ_oc))
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

@testset "Test 27 Source Bus Voltage Magnitude Perturbation MassMatrixModel" begin
    path = mktempdir()
    try
        # Define Simulation Problem
        sim = Simulation(
            MassMatrixModel,
            threebus_sys, # system
            path,
            tspan,
            V_source_change;
            power_flow = artifact,
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in test09_x0_init
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end
        @test (diff_val[1] < 1e-3)

        # Solve problem
        execute!(sim, Rodas4(); abstol = 1e-4, reltol = 1e-4)
        results = read_results(sim)

        # Obtain data for angles
        series = get_state_series(results, ("generator-103-1", :θ_oc))
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

####### Changing angle of voltage at source bus #########

#time span
tspan = (0.0, 20.0);
case_source = collect(PSY.get_components(PSY.Source, threebus_sys))[1]

#Define Fault using Callbacks
V_source_change = SourceBusVoltageChange(1.0, case_source, :θ_ref, 0.1)

@testset "Test 27 Source Bus Voltage Angle Perturbation ResidualModel" begin
    path = (joinpath(pwd(), "test-27"))
    !isdir(path) && mkdir(path)
    try
        # Define Simulation Problem
        sim = Simulation(
            ResidualModel,
            threebus_sys, # system
            path,
            tspan,
            V_source_change;
            power_flow = artifact,
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in test09_x0_init
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end
        @test (diff_val[1] < 1e-3)

        # Solve problem
        execute!(sim, IDA(); abstol = 1e-4, reltol = 1e-4)
        results = read_results(sim)

        # Obtain data for angles
        series = get_state_series(results, ("generator-103-1", :θ_oc))
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

@testset "Test 27 Source Bus Voltage Angle Perturbation MassMatrixModel" begin
    path = (joinpath(pwd(), "test-27"))
    !isdir(path) && mkdir(path)
    try
        sim = Simulation(
            MassMatrixModel,
            threebus_sys, # system
            path,
            tspan,
            V_source_change;
            power_flow = artifact,
        )

        # Test Initial Condition
        diff_val = [0.0]
        res = get_init_values_for_comparison(sim)
        for (k, v) in test09_x0_init
            diff_val[1] += LinearAlgebra.norm(res[k] - v)
        end
        @test (diff_val[1] < 1e-3)

        # Solve problem
        execute!(sim, Rodas4(); abstol = 1e-4, reltol = 1e-4)
        results = read_results(sim)

        # Obtain data for angles
        series = get_state_series(results, ("generator-103-1", :θ_oc))
    finally
        @info("removing test files")
        rm(path; force = true, recursive = true)
    end
end

@testset "Test 27 The current of a source follows a change of $signal" for (
    signal,
    value,
) in (
    (:V_ref, 1.1),
    (:θ_ref, 0.1),
)
    bus = PSY.get_bus(case_source)
    sim = Simulation(
        MassMatrixModel,
        threebus_sys,
        mktempdir(),
        (0.0, 1.0),
        SourceBusVoltageChange(0.1, case_source, signal, value);
        power_flow = artifact,
    )
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8) ==
          PSID.SIMULATION_FINALIZED
    results, name = read_results(sim), get_name(case_source)
    series(getter, args...) = last(getter(results, args...; dt = 0.01))
    I =
        complex.(
            last(get_source_real_current_series(results, name, 0.01)),
            last(get_source_imaginary_current_series(results, name, 0.01)),
        )
    V =
        series(get_voltage_magnitude_series, get_number(bus)) .*
        cis.(series(get_voltage_angle_series, get_number(bus)))
    # The source feeds the branches and the load of its bus.
    branches = sum(get_components(Line, threebus_sys)) do line
        arc = PSY.get_arc(line)
        side = findfirst(==(bus), (from = PSY.get_from(arc), to = PSY.get_to(arc)))
        isnothing(side) && return zero(V)
        # The flow does not include the charging of the line.
        charging = -im * PSY.get_b(line, u"SU")[side] .* abs2.(V)
        return charging +
               complex.(
            series(get_activepower_branch_flow, get_name(line), side),
            series(get_reactivepower_branch_flow, get_name(line), side),
        )
    end
    load = only(
        filter(
            x -> PSY.get_bus(x) == bus,
            collect(get_components(PSY.ElectricLoad, threebus_sys)),
        ),
    )
    demand =
        complex.(
            series(get_activepower_series, get_name(load)),
            series(get_reactivepower_series, get_name(load)),
        )
    @test V .* conj.(I) ≈ branches + demand atol = 1e-5
end
