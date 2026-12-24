"""
Test small systems against results that do not come from the simulation: phasor equations,
the power flow, or the same system built in another way.
"""

# Three buses in a ring of lines, a machine at 101 and 102, and a constant impedance load at 103.
function build_equation_case(machine = machine_marconato())
    sys = System(joinpath(TEST_FILES_DIR, "data_tests/ThreeBusMultiLoad.raw"))
    for generator in collect(get_components(ThermalStandard, sys))
        dynamic_generator = DynamicGenerator(;
            name = get_name(generator),
            ω_ref = 1.0,
            machine = machine,
            shaft = shaft_damping(),
            avr = AVRSimple(1.0),
            prime_mover = tg_none(),
            pss = pss_none(),
        )
        add_component!(sys, dynamic_generator, generator)
    end
    foreach(transform_load_to_constant_impedance, get_components(StandardLoad, sys))
    return sys
end

function run_equation_case(sys, perturbations...)
    sim = Simulation(
        MassMatrixModel,
        sys,
        mktempdir(),
        (0.0, 1.0),
        collect(PSID.Perturbation, perturbations),
    )
    @test sim.status == PSID.BUILT
    @test execute!(sim, Rodas5P(); abstol = 1e-8, reltol = 1e-8, saveat = 0.01) ==
          PSID.SIMULATION_FINALIZED
    return read_results(sim)
end

@testset "Field voltage of $(nameof(typeof(machine)))" for machine in (
    machine_anderson(),
    machine_simple_anderson(),
)
    results = run_equation_case(build_equation_case(machine))
    for (name, bus) in (("generator-101-1", 101), ("generator-102-1", 102))
        V = get_voltage_magnitude_series(results, bus)[2][1]
        P = get_activepower_series(results, name)[2][1]
        Q = get_reactivepower_series(results, name)[2][1]
        # The q axis has the direction of V + j Xq I, and Vf = v_q + Xd i_d (R = 0)
        I = complex(P, -Q) / V
        q_axis = cis(angle(V + im * PSY.get_Xq(machine) * I))
        expected = real(V * conj(q_axis)) - PSY.get_Xd(machine) * imag(I * conj(q_axis))
        Vf = get_field_voltage_series(results, name)[2]
        @test maximum(abs, Vf .- expected) < 1e-6
    end
end
