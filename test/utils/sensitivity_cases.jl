# Systems and references for the tests of the sensitivities

const SENSITIVITY_INVERTER = "generator-103-1"
const MACHINE = :synchronous_machine_dynamics

# A source, a machine with its controls and a grid-forming inverter in a ring of three buses
build_sensitivity_case(; kwargs...) = replace_controls!(
    build_input_case("psid_test_threebus_machine_vsm");
    machine = machine_marconato(),
    shaft = shaft_damping(),
    governor = tg_type2(),
    kwargs...,
)
machine_of(unit) = PSY.get_synchronous_machine_dynamics(unit)
