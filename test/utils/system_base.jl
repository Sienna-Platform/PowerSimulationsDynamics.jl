# The same physical system on another base power

# Power of the ratio of the bases that converts each per unit value of a branch or a shunt.
# A transformer has its own base power, so its values do not change.
const NETWORK_VALUES = (
    r = 1,
    x = 1,
    b = -1,
    g = -1,
    Y = -1,
    Y_increase = -1,
    admittance_setting = -1,
    rating = -1,
    rating_b = -1,
    rating_c = -1,
)

rescale(value, ratio) = value .* ratio
rescale(::Nothing, ratio) = nothing
rescale(value::NamedTuple, ratio) = map(v -> rescale(v, ratio), value)

rescale_network!(::PSY.Component, ratio) = nothing
function rescale_network!(
    component::Union{
        Line,
        PSY.SeriesCompensator,
        PSY.DiscreteControlledACBranch,
        PSY.FixedAdmittance,
        PSY.SwitchedAdmittance,
    },
    ratio,
)
    for (field, power) in pairs(NETWORK_VALUES)
        hasproperty(component, field) || continue
        value = getfield(component, field)
        setfield!(component, field, rescale(value, ratio^power))
    end
    return
end

function with_system_base(sys, base_power)
    data = deepcopy(sys)
    ratio = base_power / PSY.get_base_power(sys)
    rebased = PSY.System(
        data.data,
        base_power,
        data.internal;
        frequency = PSY.get_frequency(sys),
        runchecks = false,
    )
    for component in get_components(PSY.Component, rebased)
        rescale_network!(component, ratio)
        PSY.base_power_kind(component) isa PSY.SystemBasePower &&
            (component.base_power = base_power)
        PSY.set_units_setting!(component, base_power)
    end
    return rebased
end

# The generators on another base power than their dynamic models, with the same power in MW
function with_unit_base(sys, ratio)
    sys = deepcopy(sys)
    for unit in get_components(ThermalStandard, sys)
        model = get_dynamic_injector(unit)
        unit.dynamic_injector = nothing
        PSY.rebase_component!(unit, ratio * PSY.get_base_power(unit))
        unit.dynamic_injector = model
    end
    return sys
end

# The variables of `other` over those of `sim`, and the same for the equations. The balances of
# the buses and the branch currents are on the system base. The mass is part of an equation.
function base_scales(sim, other)
    systems = PSID.get_system.((sim, other))
    ratio = /(PSY.get_base_power.(systems)...)
    n = 2 * PSID.get_bus_count(sim.inputs)
    names = variable_names(sim.inputs)
    @test names == variable_names(other.inputs)
    branches = PSY.get_name.(PSID.get_dynamic_branches(sim.inputs))
    variables = [first(name) in branches ? ratio : 1.0 for name in names]
    mass, mass_other =
        LinearAlgebra.diag.(PSID.get_mass_matrix.((sim.inputs, other.inputs)))
    equations = [
        if iszero(mass[ix])
            ix <= n ? ratio : 1.0
        else
            variables[ix] * mass_other[ix] / mass[ix]
        end for ix in eachindex(names)
    ]
    return variables, equations
end

# The right side of all the equations at `x`. A delayed value is equal to the present one.
function equations_at(sim, x)
    h(p, t; idxs = nothing) = isnothing(idxs) ? x : x[idxs]
    cache = PSID.SimCache(PSID.system_mass_matrix!, sim.inputs)
    out = similar(x)
    PSID.system_mass_matrix!(out, x, h, sim.inputs, cache, 0.0)
    return out
end

"""
Name and state of each entry of the vector of variables.
"""
function variable_names(inputs)
    n_buses = PSID.get_bus_count(inputs)
    names = Vector{Tuple{String, Symbol}}(undef, PSID.get_variable_count(inputs))
    names[1:(2 * n_buses)] .= [("V_$ix", part) for part in (:R, :I) for ix in 1:n_buses]
    for (component, states) in PSID.make_global_state_map(inputs), (state, ix) in states
        ix > 2 * n_buses && (names[ix] = (component, state))
    end
    return names
end

"""
Test that two systems have the same start and the same equations, at the start and away from it.
A ratio of the bases that is a power of 2 leaves only the error of the power flow in the references.
"""
function test_same_physics(sys, other; atol = 1e-6, kwargs...)
    sims = map((sys, other)) do system
        Simulation(MassMatrixModel, system, mktempdir(), (0.0, 1.0); kwargs...)
    end
    @test all(sim -> sim.status == PSID.BUILT, sims)
    variables, equations = base_scales(sims...)
    x0, x0_other = PSID.get_initial_conditions.(sims)
    # The start is the solution of a solver
    @test maximum(abs, x0_other .- variables .* x0) < 1e-4
    rng = PSID.Random.Xoshiro(1)
    for distance in (0.0, 1e-3, 1e-2, 0.1)
        x = x0 .+ distance .* randn(rng, length(x0))
        values = equations_at(sims[1], x)
        others = equations_at(sims[2], variables .* x) ./ equations
        @test maximum(abs.(others .- values) ./ (1 .+ abs.(values))) < atol
    end
    return sims
end
