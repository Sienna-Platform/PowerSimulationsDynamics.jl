using PowerSystems
using NLsolve
const PSY = PowerSystems

############### Data Network ########################
include(joinpath(dirname(@__FILE__), "dynamic_test_data.jl"))

############### Data Network ########################
threebus_file_dir = joinpath(dirname(@__FILE__), "ThreeBusPSCAD.raw")
threebus_sys, artifact = load_case(threebus_file_dir)

function dyn_gen_sauerpai(generator)
    return PSY.DynamicGenerator(;
        name = get_name(generator), #static generator
        frequency_ref = 60.0, #Hz
        synchronous_machine_dynamics = machine_sauerpai(), #machine
        shaft = shaft_no_damping(), #shaft
        excitation_system_dynamics = avr_type1(), #avr
        turbine_governor_dynamics = tg_none(), #tg
        power_system_stabilizer_dynamics = pss_none(),
    ) #pss
end
#=
function inv_darco(static_device)
    return PSY.DynamicInverter(
        get_name(static_device),
        60.0, #frequency_ref (Hz)
        converter_low_power(), #converte
        outer_control()..., #outercontrol
        inner_control(), #inner_control
        dc_source_lv(),
        pll(),
        filt(),
    ) #pss
end =#

function inv_darco_droop(static_device)
    return PSY.DynamicInverter(
        get_name(static_device),
        60.0, #frequency_ref (Hz)
        converter_low_power(), #converter
        outer_control_droop()..., #outercontrol
        inner_control(), #inner_control
        dc_source_lv(),
        no_pll(),
        filt(),
    ) #pss
end

for l in get_components(PSY.StandardLoad, threebus_sys)
    transform_load_to_constant_impedance(l)
end

for g in get_components(Generator, threebus_sys)
    if get_number(get_bus(g)) == 101
        case_gen = dyn_gen_sauerpai(g)
        add_component!(threebus_sys, case_gen, g)
    elseif get_number(get_bus(g)) == 102
        case_gen = inv_darco_droop(g)
        add_component!(threebus_sys, case_gen, g)
    end
end

dynamic_branches =
    setdiff(get_name.(get_components(Line, threebus_sys)), ["BUS 1-BUS 2-i_1"])
