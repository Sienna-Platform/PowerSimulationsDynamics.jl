"""
The steps of an event for a block that changes its equations. The block here is a battery that
notes the voltage of its bus at each step.
"""

include(joinpath(TEST_FILES_DIR, "utils/bess_cases.jl"))

# Side "low voltage" and the voltage before the event. `nothing` leaves the battery without sides.
const NOTED_SIDES = Ref{Union{Nothing, Tuple{Bool, Float64}}}(nothing)
const NOTED_STEPS = Tuple{Symbol, Float64}[]

PSID._has_sides(::BESSInverter) = !isnothing(NOTED_SIDES[])
PSID._measure(
    wrapper::PSID.DynamicWrapper,
    ::BESSInverter,
    inputs::PSID.SimulationInputs,
    x,
) =
    hypot(
        x[PSID.get_bus_ix(wrapper)],
        x[PSID.get_bus_ix(wrapper) + PSID.get_bus_count(inputs)],
    )
PSID._find_sides(::BESSInverter, V, (_, kept), _) = (V < 0.5, kept)
PSID._get_margins(::BESSInverter, V, _) = (0.5 - V,)
PSID._get_flags(::BESSInverter, (is_low, _)) = (is_low,)
PSID._get_end_times(::BESSInverter, _) = ()
PSID._get_sides(::PSID.DynamicWrapper, ::BESSInverter) = NOTED_SIDES[]
PSID._get_idle_sides(::PSID.DynamicWrapper, ::BESSInverter) = NOTED_SIDES[]
PSID._hold_sides!(::PSID.DynamicWrapper, ::BESSInverter, sides) = NOTED_SIDES[] = sides
PSID._release_sides!(::PSID.DynamicWrapper, ::BESSInverter) = nothing
PSID._turns_last(::BESSInverter, (is_low, _)) = !is_low
function PSID._keep_value!(
    wrapper::PSID.DynamicWrapper,
    battery::BESSInverter,
    inputs::PSID.SimulationInputs,
    x,
)
    V = PSID._measure(wrapper, battery, inputs, x)
    push!(NOTED_STEPS, (:keep, V))
    NOTED_SIDES[] = (first(NOTED_SIDES[]), V)
    return
end
function PSID._set_states!(
    wrapper::PSID.DynamicWrapper,
    battery::BESSInverter,
    inputs::PSID.SimulationInputs,
    x,
)
    push!(NOTED_STEPS, (:set, PSID._measure(wrapper, battery, inputs, x)))
    return
end

@testset "The parts of a device that can have sides" begin
    battery = get_dynamic_injector(
        only(get_components(ThermalStandard, bess_case(bess_parameters()))),
    )
    @test PSID._get_parts(battery) == (
        PSY.get_active_power_control(battery),
        PSY.get_reactive_power_control(battery),
        PSY.get_inner_control(battery),
        PSY.get_converter(battery),
        PSY.get_reference_frame_rotation(battery),
        battery,
    )
    @test PSID._get_switched_components(battery) == ()
    source = PSY.PeriodicVariableSource(nothing)
    @test PSID._get_parts(source) == (source,)
    @test PSID._get_switched_components(source) == ()
end

@testset "A battery with sides keeps a value before an event and turns back after it" begin
    empty!(NOTED_STEPS)
    NOTED_SIDES[] = (false, 1.0)
    try
        fault = BusFault(0.1, 0.2, 102; r = 1e-3)
        sim = bess_simulation(
            bess_case(bess_parameters()),
            PSID.Perturbation[fault];
            tspan = (0.0, 0.3),
        )
        @test execute!(sim, Rodas5P()) == PSID.SIMULATION_FINALIZED
        wrapper, battery = only(PSID._get_switched_blocks(PSID.get_simulation_inputs(sim)))
        changes = PSID._get_side_changes(wrapper, battery)
        times, sides = first.(changes), last.(changes)
        @test times ≈ [-Inf, 0.1, 0.2]
        @test first.(sides) == [false, true, false]
        # The value is the voltage before the network changes.
        @test sides[2][2] > 0.9
        @test sides[3][2] < 0.1
        # The states get their value after the last solution of the network.
        steps, voltages = first.(NOTED_STEPS), last.(NOTED_STEPS)
        @test steps == [:keep, :keep, :set]
        @test voltages[2] < 0.1
        @test voltages[3] > 0.5
    finally
        NOTED_SIDES[] = nothing
    end
end

# A block that turns again after each `TURN_STEP` (s), so it never settles. `Inf` is no block.
const TURN_STEP = Ref(Inf)

PSID._has_sides(::ActiveOuterBESSController) = isfinite(TURN_STEP[])
PSID._measure(::PSID.DynamicWrapper, ::ActiveOuterBESSController, inputs, x) = nothing
PSID._find_sides(::ActiveOuterBESSController, _, ::Nothing, t) = (false, t + TURN_STEP[])
PSID._find_sides(::ActiveOuterBESSController, _, (is_on, stop), t) =
    t >= stop ? (!is_on, t + TURN_STEP[]) : (is_on, stop)
PSID._get_margins(::ActiveOuterBESSController, _, _) = (1.0,)
PSID._get_flags(::ActiveOuterBESSController, _) = (true,)
PSID._get_end_times(::ActiveOuterBESSController, (_, stop)) = (stop,)
PSID._get_sides(wrapper::PSID.DynamicWrapper, ::ActiveOuterBESSController) =
    get(PSID.get_ext(wrapper), "turns", nothing)
PSID._hold_sides!(wrapper::PSID.DynamicWrapper, ::ActiveOuterBESSController, sides) =
    PSID.get_ext(wrapper)["turns"] = sides
PSID._release_sides!(wrapper::PSID.DynamicWrapper, ::ActiveOuterBESSController) =
    PSID.get_ext(wrapper)["turns"] = nothing
PSID._get_idle_sides(::PSID.DynamicWrapper, ::ActiveOuterBESSController) = (false, Inf)

@testset "A block that never settles stops the run with an error, $name" for (
    name,
    model,
    solver,
    options,
) in (
    ("Rodas5P", MassMatrixModel, Rodas5P(), (;)),
    (
        "IDA with KLU",
        ResidualModel,
        IDA(; linear_solver = :KLU),
        (; sparse_jacobian = true),
    ),
)
    function run_turns(step, t_end)
        TURN_STEP[] = step
        sim = Simulation(
            model,
            bess_case(bess_parameters()),
            mktempdir(),
            (0.0, t_end),
            PSID.Perturbation[];
            options...,
        )
        @test sim.status == PSID.BUILT
        return sim
    end
    message =
        r"generator-102-1: its ActiveOuterBESSController changed its equations more than 10000 times in one second, up to the time (\S+) s. Either the block does not settle, or the perturbations change it too often."
    try
        # All the turns are at the start, or they are 0.05 ms apart.
        for (step, t_end) in ((0.0, 1e-3), (5e-5, 0.6))
            sim = run_turns(step, t_end)
            # `execute!` logs the error and does not throw it.
            text = try
                PSID._execute!(sim, solver)
                ""
            catch e
                sprint(showerror, e)
            end
            found = match(message, text)
            @test !isnothing(found)
            isnothing(found) || @test parse(Float64, found[1]) ≈ 10_001 * step atol = 1e-2
        end
        # A turn in each 1 ms, a usual sample time, is allowed.
        sim = run_turns(1e-3, 1.5)
        @test execute!(sim, solver) == PSID.SIMULATION_FINALIZED
        changes = PSID._get_side_changes(
            only(PSID._get_switched_blocks(PSID.get_simulation_inputs(sim)))...,
        )
        @test length(changes) > 1400
    finally
        TURN_STEP[] = Inf
    end
end
