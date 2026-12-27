# WSCC 9 bus case with 30% more active load and the same dynamic model on every unit.
ninebus_sys, _ = load_case(joinpath(TEST_FILES_DIR, "data_tests/WSCC 9 bus.raw"))

for l in get_components(PSY.StandardLoad, ninebus_sys)
    set_constant_active_power!(l, 1.3 * get_constant_active_power(l, u"SU") * u"SU")
end

for g in get_components(Generator, ninebus_sys)
    case_gen = DynamicGenerator(;
        name = get_name(g),
        frequency_ref = 60.0,
        synchronous_machine_dynamics = machine_anderson(),
        shaft = shaft_no_damping(),
        excitation_system_dynamics = avr_type2(),
        turbine_governor_dynamics = tg_type1(),
        power_system_stabilizer_dynamics = pss_none(),
        base_power = get_base_power(g),
    )
    add_component!(ninebus_sys, case_gen, g)
end
