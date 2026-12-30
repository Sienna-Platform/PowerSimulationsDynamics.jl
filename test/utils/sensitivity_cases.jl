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

const SENSITIVITY_LINE = "BUS 1-BUS 2-i_1"
sensitivity_fault(; clearing = 1.1) = BusFault(1.0, clearing, 103; r = 0.05, x = 0.1)

# A relay that trips a line some time after the speed of the machine passes a limit
speed_relay(; above = 1.0005, delay = 0.1) = StateEvent(
    ControlOutput(EVENT_GENERATOR, :ω),
    t -> BranchTrip(t, Line, SENSITIVITY_LINE);
    above,
    delay,
)

const TIGHT = (abstol = 1e-9, reltol = 1e-9, enable_progress_bar = false)
