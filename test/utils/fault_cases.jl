# Simulations of a fault in the small systems

include(joinpath(@__DIR__, "network_cases.jl"))

const FAULT_LINE = (r = 0.01, x = 0.1)
const FAULT_SHUNT = (b = 0.05,)
const FAULT_SOLVERS = ((MassMatrixModel, Rodas5P()), (ResidualModel, IDA()))

fault_simulation(model, sys, events; tspan = (0.0, 0.1), kwargs...) = Simulation(
    model,
    sys,
    mktempdir(),
    tspan,
    events;
    all_lines_dynamic = true,
    console_level = Logging.Error + 1,
    kwargs...,
)

function run_fault_case(
    model,
    solver,
    sys,
    events;
    solver_kwargs = (abstol = 1e-9, reltol = 1e-9, maxiters = 10_000_000),
    kwargs...,
)
    sim = fault_simulation(model, sys, events; kwargs...)
    @test sim.status == PSID.BUILT
    @test execute!(sim, solver; solver_kwargs...) == PSID.SIMULATION_FINALIZED
    return sim
end

fault_log(sim) =
    read(joinpath(sim.simulation_folder, PSID.SIMULATION_LOG_FILENAME), String)

build_radial() = build_radial_case(; line = FAULT_LINE, load = FAULT_SHUNT)

function voltage_at(sim, bus, t)
    ix = PSID.get_lookup(sim.inputs)[bus]
    u = read_results(sim).solution(t)
    return complex(u[ix], u[ix + PSID.get_bus_count(sim.inputs)])
end
