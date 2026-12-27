# Grid-Forming Inverters

These models are a whole device: they have no separate converter, controls or filter.

## Droop Control (REGFM_A1) `PowerSystems.REGFMA1`

WECC generic model of a grid-forming inverter with droop control: a voltage source behind a reactance, with P-f and Q-V droop, power limits and a transient current limit.

Equations: Figures 3 and 4 and equations (4) to (9) of W. Du et al., *Model Specification of Droop-Controlled, Grid-Forming Inverters (REGFM_A1)*, PNNL-35110, 2023, [https://www.osti.gov/servlets/purl/2229442](https://www.osti.gov/servlets/purl/2229442).
Checked against the specification.

It is also a model of a battery without its DC side: give `P_lim` a negative `Pmin`, and negative power is charging.
The droop, the limits and the current limit are the same for both signs.
There is no state of charge, so nothing stops a full or an empty battery.

## Virtual Synchronous Machine Control (REGFM_B1) `PowerSystems.REGFMB1`

WECC generic model of a grid-forming inverter with virtual synchronous machine control: a voltage source behind an impedance, with a swing equation, a PLL as the reference of its angle, limits of the active and reactive current in steady state, and a transient current limit.

Equations: Figures 2 to 7 and equations (1) to (13) of W. Du et al., *Virtual Synchronous Machine Grid-Forming Inverter Model Specification (REGFM_B1)*, UNIFI-2024-6-1, 2024, [https://www.osti.gov/servlets/purl/2376832](https://www.osti.gov/servlets/purl/2376832).
Checked against the specification.

With `ESFlag = true` it is also a model of a battery without its DC side, and negative power is charging.
There is no state of charge, so nothing stops a full or an empty battery.
