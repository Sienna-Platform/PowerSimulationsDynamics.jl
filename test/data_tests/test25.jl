using PowerSystems
using NLsolve
const PSY = PowerSystems

include(joinpath(dirname(@__FILE__), "dynamic_test_data.jl"))

############### Data Network ########################
sys_dir = joinpath(dirname(@__FILE__), "ThreeBusMultiLoad.raw")
sys, artifact = load_case(sys_dir)

############### Data Dynamic devices ########################
function dyn_gen_marconato(generator)
    return PSY.DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0, #Hz
        synchronous_machine_dynamics = machine_marconato(), #machine
        shaft = shaft_no_damping(), #shaft
        excitation_system_dynamics = AVRSimple(1.0), #avr
        turbine_governor_dynamics = tg_none(), #tg
        power_system_stabilizer_dynamics = pss_none(),
    )
end

function dyn_gen_marconato_tg(generator)
    return PSY.DynamicGenerator(;
        name = get_name(generator),
        frequency_ref = 60.0, #Hz
        synchronous_machine_dynamics = machine_marconato(), #machine
        shaft = shaft_no_damping(), #shaft
        excitation_system_dynamics = AVRSimple(1.0), #avr
        turbine_governor_dynamics = tg_type2(), #tg
        power_system_stabilizer_dynamics = pss_none(),
    )
end

# Add dynamic generators to the system (each gen is linked through a static one)
for g in get_components(Generator, sys)
    if get_number(get_bus(g)) == 101
        case_gen = dyn_gen_marconato_tg(g)
        add_component!(sys, case_gen, g)
    elseif get_number(get_bus(g)) == 102
        case_gen = dyn_gen_marconato(g)
        add_component!(sys, case_gen, g)
    end
end

for l in get_components(PSY.StandardLoad, sys)
    transform_load_to_constant_impedance(l)
end
