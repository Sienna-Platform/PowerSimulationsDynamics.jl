# # Line Modeling Simulations
#
# ## Introduction
#
# This tutorial will introduce an example of considering dynamic lines in
# `PowerSimulationsDynamics`.
#
# This tutorial presents a simulation of a three-bus system, with an infinite bus (represented
# as a voltage source behind an impedance) at bus 1, a one d- one q- machine on bus 2 and an
# inverter of 19 states, as a virtual synchronous machine at bus 3. The perturbation triples the
# resistance and reactance of the line that connects bus 1 and bus 3, as when two of its three
# circuits trip. We will compare two models of the line between buses 2 and 3: a static line,
# which is part of the admittance matrix, and a dynamic line, whose current follows
# differential equations. See [Dynamic Branches](@ref).
#
# It is recommended to check the OMIB tutorial first, since that includes more details and
# explanations on all definitions and functions.
#
# ### Step 1: Package Initialization

using PowerSimulationsDynamics
using PowerSystems
using PowerSystemCaseBuilder
using Sundials
using Plots

# !!! note
#     `PowerSystemCaseBuilder.jl` is a helper library that makes it easier to reproduce
#     examples in the documentation and tutorials. Normally you would pass your local files
#     to create the system data instead of calling the function [`PowerSystemCaseBuilder.build_system`](@extref).
#
# ### Step 2: Data creation
#
# Load the system using `PowerSystemCaseBuilder.jl`:

threebus_sys = build_system(PSIDTestSystems, "psid_test_threebus_machine_vsm")

# The infinite bus has no generator that gives its voltage, so we set it for the power flow:

ref_bus = first(get_components(x -> get_bustype(x) == ACBusTypes.REF, ACBus, threebus_sys))
set_voltage_setpoint!(ref_bus, 1.02)

# ### Step 3: Create the fault and simulation with static lines
#
# First, we construct the perturbation:

fault = BranchImpedanceChange(
    1.0, #change at t = 1.0
    Line, #type of branch
    "BUS 1-BUS 3-i_1", #name of the branch
    3.0, #multiplier of the series impedance
)

# Now, we construct the simulation:

#Time span of our simulation
tspan = (0.0, 30.0)

#Define [`Simulation`](@ref)
sim = Simulation(
    ResidualModel, #Type of model used
    threebus_sys, #system
    pwd(), #folder to output results
    tspan, #time span
    fault, #Type of perturbation
)

# We can obtain the initial conditions as:

#Print the initial states. It also give the symbols used to describe those states.
show_states_initial_value(sim)

# ### Step 4: Run the simulation with static lines

#Run the simulation
execute!(
    sim, #simulation structure
    IDA(); #Sundials DAE Solver
    dtmax = 0.02, #Maximum step size
)

# ### Step 5: Store the solution

results = read_results(sim)
series2 = get_voltage_magnitude_series(results, 102)
zoom = [
    (series2[1][ix], series2[2][ix]) for
    (ix, s) in enumerate(series2[1]) if (s > 0.90 && s < 1.6)
];

# ### Step 6: Create the simulation with a dynamic line
#
# The keyword `dynamic_branches` takes the names of the branches to model with differential
# equations. The system does not change, so we use the same system and the same perturbation:

sim_dyn = Simulation(
    ResidualModel, #Type of model used
    threebus_sys, #system
    pwd(), #folder to output results
    tspan, #time span
    fault; #Type of perturbation
    dynamic_branches = ["BUS 2-BUS 3-i_1"],
)

# To model all the lines with differential equations, use `all_lines_dynamic = true`.
#
# ### Step 7: Run the simulation with a dynamic line

## Run the simulation
execute!(
    sim_dyn, #simulation structure
    IDA(); #Sundials DAE Solver
    dtmax = 0.02, #Maximum step size
)

# The initial conditions now include the current of the dynamic line:

show_states_initial_value(sim_dyn)

# ### Step 8: Store the solution

results_dyn = read_results(sim_dyn)
series2_dyn = get_voltage_magnitude_series(results_dyn, 102);
zoom_dyn = [
    (series2_dyn[1][ix], series2_dyn[2][ix]) for
    (ix, s) in enumerate(series2_dyn[1]) if (s > 0.90 && s < 1.6)
];

# ### Step 9: Compare the solutions
#
# We can observe the effect of the dynamic line:

plot(series2_dyn; label = "V_gen_dyn");
plot!(series2; label = "V_gen_st", xlabel = "Time [s]", ylabel = "Voltage [pu]")

# that looks quite similar. The differences can be observed in the zoom plot:

plot(zoom_dyn; label = "V_gen_dyn");
plot!(zoom; label = "V_gen_st", xlabel = "Time [s]", ylabel = "Voltage [pu]")
