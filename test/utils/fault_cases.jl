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

state_at(sim, (name, state), t) =
    read_results(sim).solution(
        t;
        idxs = PSID.make_global_state_map(sim.inputs)[name][state],
    )

function voltage_at(sim, bus, t)
    ix = PSID.get_lookup(sim.inputs)[bus]
    u = read_results(sim).solution(t)
    return complex(u[ix], u[ix + PSID.get_bus_count(sim.inputs)])
end

"""
Largest sum of the currents into the differentiated buses during the simulation. It stays at zero
only if each derivative is exactly that of its current.
"""
function largest_imbalance(sim)
    inputs = sim.inputs
    n_buses = PSID.get_bus_count(inputs)
    return maximum(read_results(sim).solution.u) do x
        current = zeros(2 * n_buses)
        at(ix) = (view(current, ix), view(current, ix + n_buses))
        for wrapper in PSID.get_dynamic_injectors(inputs)
            ix = PSID.get_bus_ix(wrapper)
            current[[ix, ix + n_buses]] += PSID._evaluate_device(wrapper, inputs, x).current
        end
        for branch in PSID.get_dynamic_branches(inputs)
            from, to = PSID.get_bus_ix_from(branch), PSID.get_bus_ix_to(branch)
            states = x[PSID.get_ix_range(branch)]
            PSID.mdl_branch_ode!(
                states,
                similar(states),
                x[from],
                x[from + n_buses],
                x[to],
                x[to + n_buses],
                at(from)...,
                at(to)...,
                1.0,
                branch,
            )
        end
        buses = PSID.get_differentiated_buses(inputs)
        return maximum(b -> maximum(abs, current[[b.bus_ix, b.bus_ix + n_buses]]), buses)
    end
end
