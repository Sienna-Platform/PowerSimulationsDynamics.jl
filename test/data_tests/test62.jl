using PowerSystems
using NLsolve
const PSY = PowerSystems

############### Data Network ########################
include(joinpath(dirname(@__FILE__), "dynamic_test_data.jl"))

############### Data Network ########################
threebus_file_dir = joinpath(dirname(@__FILE__), "ThreeBusNetwork.raw")
threebus_sys, artifact = load_case(threebus_file_dir)
add_source_to_ref(threebus_sys)

function dyn_gen_tg_simple(generator)
    return PSY.DynamicGenerator(;
        name = get_name(generator), #static generator
        frequency_ref = 60.0, #Hz
        synchronous_machine_dynamics = machine_oneDoneQ(), #machine
        shaft = shaft_no_damping(), #shaft
        excitation_system_dynamics = avr_type2(), #avr
        turbine_governor_dynamics = tg_simple(), #tg
        power_system_stabilizer_dynamics = pss_none(),
    ) #pss
end

function dyn_gen_simple_avr(generator)
    return PSY.DynamicGenerator(;
        name = get_name(generator), #static generator
        frequency_ref = 60.0, #Hz
        synchronous_machine_dynamics = machine_oneDoneQ(), #machine
        shaft = shaft_no_damping(), #shaft
        excitation_system_dynamics = avr_propr(), #avr
        turbine_governor_dynamics = tg_none(), #tg
        power_system_stabilizer_dynamics = pss_none(),
    ) #pss
end

for l in get_components(PSY.StandardLoad, threebus_sys)
    transform_load_to_constant_impedance(l)
end

# Add dynamic generators to the system (each gen is linked through a static one)
for g in get_components(Generator, threebus_sys)
    if get_number(get_bus(g)) == 102
        case_gen = dyn_gen_tg_simple(g)
        add_component!(threebus_sys, case_gen, g)
    elseif get_number(get_bus(g)) == 103
        case_gen = dyn_gen_simple_avr(g)
        add_component!(threebus_sys, case_gen, g)
    end
end

#Compute Y_bus after fault
Ybus_fault = get_ybus_without_branch(threebus_sys, "BUS 1-BUS 2-i_1")
