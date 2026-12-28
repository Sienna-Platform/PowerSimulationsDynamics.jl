# Grid-Forming Inverters

REGFM_A1 and REGFM_B1 are a `DynamicInverter` with separate controls, converter and filter.

## Droop Control (REGFM_A1)

WECC generic model of a grid-forming inverter with droop control: a voltage source behind a reactance, with P-f and Q-V droop, power limits and a transient current limit.

Equations: Figures 3 and 4 and equations (4) to (9) of W. Du et al., *Model Specification of Droop-Controlled, Grid-Forming Inverters (REGFM_A1)*, PNNL-35110, 2023, [https://www.osti.gov/servlets/purl/2229442](https://www.osti.gov/servlets/purl/2229442).
Checked against the specification.

| Part of the inverter   | Struct                           | Part of the specification                                         |
|:---------------------- |:-------------------------------- |:----------------------------------------------------------------- |
| Active power control   | `ActiveGridFormingControllerA`   | Figure 3 (a): P-f droop and active power limits                   |
| Reactive power control | `ReactiveGridFormingControllerA` | Figure 3 (b): Q-V droop and reactive power limits                 |
| Inner control          | `GridFormingVoltageControllerA`  | Figure 3 (b): voltage control with `VFlag`, limits of the voltage |
| Converter              | `GridFormingConverter`           | Figure 4: voltage source with the current limit `ImaxF`           |
| Filter                 | `RLFilter`                       | `Re` is `rf`, and `XL` is `lf`                                    |

Use a `FixedDCSource` and a `FixedFrequency` for the other two parts: the model has no DC side and no phase-locked loop.

```julia
DynamicInverter(;
    name = "generator-102-1",
    frequency_ref = 60.0,
    base_power = 100.0,
    active_power_control = ActiveGridFormingControllerA(;
        TPf = 0.01,
        mp = 0.01,
        P_lim = (min = 0.0, max = 0.9),
        kppmax = 0.01,
        kipmax = 0.1,
    ),
    reactive_power_control = ReactiveGridFormingControllerA(;
        TQf = 0.01,
        mq = 0.05,
        Q_lim = (min = -0.44, max = 0.44),
        kpqmax = 3.0,
        kiqmax = 20.0,
        QVFlag = true,
    ),
    inner_control = GridFormingVoltageControllerA(;
        TVf = 0.01,
        kpv = 0.0,
        kiv = 5.86,
        E_lim = (min = 0.0, max = 1.15),
        VFlag = true,
    ),
    converter = GridFormingConverter(; ImaxF = 2.0),
    filter = RLFilter(; rf = 0.0, lf = 0.15),
    dc_source = FixedDCSource(; voltage = 1.0),
    reference_frame_rotation = FixedFrequency(),
)
```

The two power controls also work with a `VoltageModeControl`, an `AverageConverter` and an `LCLFilter`.
This gives a detailed inverter with droop and power limits, for studies with dynamic lines.
The specification does not have this combination.
The controls then measure the power at the capacitor of the filter, and `E_lim` and `ImaxF` do not act.

It is also a model of a battery without its DC side: give `P_lim` a negative `Pmin`, and negative power is charging.
The droop, the limits and the current limit are the same for both signs.
There is no state of charge, so nothing stops a full or an empty battery.

## Virtual Synchronous Machine Control (REGFM_B1)

WECC generic model of a grid-forming inverter with virtual synchronous machine control: a voltage source behind an impedance, with a swing equation, a PLL as the reference of its angle, limits of the active and reactive current in steady state, and a transient current limit.

Equations: Figures 2 to 7 and equations (1) to (13) of W. Du et al., *Virtual Synchronous Machine Grid-Forming Inverter Model Specification (REGFM_B1)*, UNIFI-2024-6-1, 2024, [https://www.osti.gov/servlets/purl/2376832](https://www.osti.gov/servlets/purl/2376832).
Checked against the specification.

| Part of the inverter     | Struct                           | Part of the specification                                                          |
|:------------------------ |:-------------------------------- |:---------------------------------------------------------------------------------- |
| Active power control     | `ActiveGridFormingControllerB`   | Figure 2: swing equation, damping and P-f droop                                    |
| Reactive power control   | `ReactiveGridFormingControllerB` | Figure 3: Q-V droop, or droop with the reactive current                            |
| Inner control            | `GridFormingVoltageControllerB`  | Figures 3, 5 and 6: voltage control, limits of the steady current and of the angle |
| Reference frame rotation | `LimitedPLL`                     | Figure 4: phase-locked loop, which stops below `V_frz`                             |
| Converter                | `GridFormingConverter`           | Voltage source with the transient current limit `ImaxF`                            |
| Filter                   | `RLFilter`                       | `Re` is `rf`, and `XL` is `lf`                                                     |

Use a `FixedDCSource` for the DC side.
The state ``\theta_{oc}`` is the angle of the swing equation in the frame of the network.
The angle of the specification, ahead of the phase-locked loop, is ``\theta_{oc} - \theta_{pll}``.

```julia
DynamicInverter(;
    name = "generator-102-1",
    frequency_ref = 60.0,
    base_power = 100.0,
    active_power_control = ActiveGridFormingControllerB(;
        wFlag = false,
        FFlag = true,
        mp = 0.02,
        Tp = 0.0,
        H = 0.5,
        D1 = 0.0,
        D2 = 100.0,
        wD = 50.0,
        dw_lim = (min = -0.05, max = 0.05),
        TPf = 0.02,
    ),
    reactive_power_control = ReactiveGridFormingControllerB(;
        VdrpFlag = false,
        QVFlag = true,
        mq = 0.05,
        TQf = 0.02,
    ),
    inner_control = GridFormingVoltageControllerB(;
        PQFlag = true,
        ESFlag = true,
        kpv = 0.0,
        kiv = 5.0,
        ImaxSS = 1.0,
        kf = 0.9,
        kI = 2.0,
        Ke = 1.0,
        TVf = 0.02,
        TIf = 0.02,
    ),
    reference_frame_rotation = LimitedPLL(;
        kp_pll = 0.265,
        ki_pll = 2.65,
        dw_lim = (min = -0.2, max = 0.2),
        V_frz = 0.05,
    ),
    converter = GridFormingConverter(; ImaxF = 1.5),
    filter = RLFilter(; rf = 0.0, lf = 0.1),
    dc_source = FixedDCSource(; voltage = 1.0),
)
```

The two power controls also work with a `VoltageModeControl`, an `AverageConverter` and an `LCLFilter`.
The specification does not have this combination.
The limits of the current and of the angle then do not act, and `VdrpFlag = true` is an error.
Without a phase-locked loop, use `FixedFrequency` and `wFlag = false`.

With `ESFlag = true` it is also a model of a battery without its DC side, and negative power is charging.
There is no state of charge, so nothing stops a full or an empty battery.
