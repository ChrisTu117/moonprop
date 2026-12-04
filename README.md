# moonprop

Thermophysical properties of fluids in pure MoonBit. The first fluid is
water and steam, following **IAPWS-IF97**, the industrial standard for
water and steam used in power-plant, boiler and process calculations
(IAPWS R7-97(2012)).

The goal is a CoolProp-style property library for MoonBit, with each
fluid implemented from its published standard and tested against the
standard's own verification tables plus an independent equation of state.

中文说明见 [docs/说明.md](docs/说明.md)。

## What is in this version

Package `ChrisTu117/moonprop/if97`:

| Function | What it computes | IF97 reference |
| --- | --- | --- |
| `props_pt(p, t)` | All properties at given p, T, region chosen automatically | Section 3, Fig. 1 |
| `region_pt(p, t)` | Which region (p, T) is in | Section 3 |
| `region1(p, t)` | Compressed liquid | Eq. (7) |
| `region2(p, t)` | Superheated vapor | Eq. (15) |
| `region2_metastable(p, t)` | Metastable (supercooled) vapor | Eq. (18) |
| `region3(rho, t)`, `region3_pt(p, t)` | Near-critical region; the (p, T) form solves Eq. (28) for density | Eq. (28) |
| `region5(p, t)` | High-temperature vapor, 1073.15 to 2273.15 K | Eq. (32) |
| `saturation_pressure(t)`, `saturation_temperature(p)` | Saturation line | Eqs. (30), (31) |
| `saturated_liquid(t)`, `saturated_vapor(t)` and `_p(p)` forms | Both phases on the saturation line, up to the critical point | Eqs. (7), (15), (28) at Eq. (30) |
| `b23_pressure(t)`, `b23_temperature(p)` | Boundary between regions 2 and 3 | Eqs. (5), (6) |
| `props_ph(p, h)`, `props_ps(p, s)` | All properties from pressure and enthalpy or entropy, in regions 1 and 2 and the two-phase region (with `quality`) | Sections 5.2, 6.3 |
| `region1_t_ph`, `region1_t_ps` | Backward equations T(p, h), T(p, s), region 1 | Eqs. (11), (13) |
| `region2_t_ph`, `region2_t_ps` | Backward equations T(p, h), T(p, s), region 2 (subregions 2a, 2b, 2c) | Eqs. (22)–(27) |
| `b2bc_pressure(h)`, `b2bc_enthalpy(p)` | Boundary between subregions 2b and 2c | Eqs. (20), (21) |

Each state gives density, specific volume, enthalpy, internal energy,
entropy, isobaric and isochoric heat capacity, speed of sound and
isothermal compressibility (`kappa_t`, 1/MPa). Two-phase
states from `props_ph` and `props_ps` are `Region4` with `quality` =
`Some(x)`; their cp, cv and w are NaN. Single-phase states have
`quality` = `None`.

Package `ChrisTu117/moonprop/transport`, the industrial forms of the IAPWS
transport-property releases with IF97 properties:

| Function | What it computes | Reference |
| --- | --- | --- |
| `viscosity(rho, t)`, `viscosity_pt(p, t)` | Viscosity, Pa·s | IAPWS R12-08, Eq. (10) with μ₂ = 1 (Section 3) |
| `thermal_conductivity(state)`, `thermal_conductivity_pt(p, t)` | Thermal conductivity, W/(m·K), with critical enhancement | IAPWS R15-11, Section 3 |
| `conductivity_terms(state)` | λ₀, λ₁, λ₂, correlation length and Z(y) | IAPWS R15-11, Eqs. (16)–(20) |
| `surface_tension(t)` | Surface tension against saturated vapor, N/m, 248.15 K to 647.096 K | IAPWS R1-76(2014) |

Both cover the IF97 range up to 1073.15 K and region 5 up to 1173.15 K.
Viscosity leaves out the critical enhancement μ₂, as Section 3 of R12-08
recommends for industrial use; this changes it by more than 2 % only within
645.91 K < T < 650.77 K and 245.8 < ρ < 405.3 kg/m³.

Units: p in MPa, T in K, ρ in kg/m³, h and u in kJ/kg, s, cp, cv in
kJ/(kg·K), w in m/s.

Inputs outside the range of validity raise `If97Error::OutOfRange`
(273.15 K ≤ T ≤ 1073.15 K with p ≤ 100 MPa, and 1073.15 K < T ≤ 2273.15 K
with p ≤ 50 MPa).

`props_ph` and `props_ps` cover pressures from 611.213 Pa to 100 MPa and
temperatures from 273.15 K to 1073.15 K, except region 3; there they raise
`OutOfRange` for now.

**Not yet included** (planned): (p, h) and (p, s) in region 3 and region 5;
the (h, s) backward equations; the region 3 backward equations v(p, T); other fluids.

## How it is verified

`moon test` runs these checks on every backend (wasm, wasm-gc, js,
native):

1. **The IAPWS computer-program verification tables.** Tables 5, 15, 18,
   33, 35, 36 and 42 and the B23 check point of the release, and Tables 7,
   9, 24 and 29 for the backward equations: every value must round to
   exactly the nine printed digits. The B2bc check point must agree to
   1e-6.
2. **Consistency at region boundaries.** Table 43 of the release gives the
   largest differences between neighbouring region equations along the
   1/3, 2/3 and 2/5 boundaries for v, h, cp, s, g and w. We sample 1000
   points per boundary and reproduce all 18 printed maxima to the printed
   three decimals. Table 44's Gibbs-energy differences on the saturation
   line (0.012 and 0.002 kJ/kg) are reproduced the same way. Both checks
   exercise the region 3 density solver.
   The backward equations are checked against the basic equations on a
   dense (p, T) grid: the largest temperature differences must stay
   within those printed in the release, to their last digit (Eqs. (12), (14): 23.6 and 21.8 mK;
   Table 23: 9.3, 9.6, 23.7 mK; Table 28: 8.8, 6.5, 19.0 mK).
   `props_ph` and `props_ps` must recover T to 1e-9 relative over a
   41 × 81 grid in regions 1 and 2, and the quality of a two-phase state.
3. **An independent equation of state.** 357 single-phase points and 601
   saturation points from the NIST Chemistry WebBook, which computes
   IAPWS-95, a separate equation with different terms and coefficients.
   Specific volume, cp, speed of sound and saturation pressure must agree
   within the IF97 uncertainty bands of Figs. 3 to 6 of the release;
   enthalpy and entropy within 0.1 % (a bound we chose; IF97 gives none).
   Largest differences found: v 0.036 %, cp 0.36 %, w 0.33 %.

4. **Transport properties.** Viscosity: all 11 points of Table 4 of
   R12-08 to the six printed decimals. Thermal conductivity: Table 4 and
   every printed row of Tables 7 to 9 of R15-11 (regions 1, 2 and 3:
   the conductivity, its three terms, density, both (∂ρ/∂p)_T values,
   correlation length, cp, cv, Z(y) and viscosity) to nine digits. Against
   the NIST WebBook, which evaluates both releases in full with IAPWS-95,
   at 352 points: viscosity within 0.1 % (largest 0.030 %), thermal
   conductivity within 0.1 % (largest 0.049 %); 0.1 % is our own bound.
   With NIST's densities, our viscosity formula agrees within the 0.0051 %
   the release states for leaving out μ₂, at all 318 points where that
   statement applies. Surface tension: all 75 rows of Table 1 of R1-76,
   both the values calculated from the equation (to the two printed
   decimals) and the measured values, within their stated uncertainty.

The coefficients and the verification values are not typed by hand:
[`tools/extract_if97.py`](tools/extract_if97.py) extracts them from the
text of the IAPWS release (likewise
[`tools/extract_visc.py`](tools/extract_visc.py) and
[`tools/extract_thcond.py`](tools/extract_thcond.py) and
[`tools/extract_surf.py`](tools/extract_surf.py) for the other releases), and [`tools/gen_nist.py`](tools/gen_nist.py) and
[`tools/gen_nist_transport.py`](tools/gen_nist_transport.py) fetch the
NIST data. Both record their sources.

## Install

Not yet published on mooncakes.io. Until then, add it from a checkout of
this repository.

## Usage

```moonbit
let s = @if97.props_pt(10.0, 773.15) // p in MPa, T in K
```

gives `s.region == Region2`, `s.h` = 3375.06 kJ/kg, `s.s` = 6.5993
kJ/(kg·K), `s.rho` = 30.476 kg/m³. More examples, all run by `moon test`:
[src/if97/README.mbt.md](src/if97/README.mbt.md).

```moonbit
let mu = @transport.viscosity_pt(0.101325, 298.15)           // Pa s
let k = @transport.thermal_conductivity_pt(0.101325, 298.15) // W/(m K)
```

gives μ = 890.022 μPa·s and k = 0.6065 W/(m·K) for liquid water at 1 atm
and 25 °C: [src/transport/README.mbt.md](src/transport/README.mbt.md).

### Example program: ideal Rankine cycle

```bash
moon run src/examples/rankine
```

Steam at 10 MPa and 500 °C expands to 10 kPa. The program prints the
cycle and its thermal efficiency, 40.19 %, and exits with an error if
that differs by more than 0.05 percentage points from the same cycle
computed with NIST (IAPWS-95) values.

## Sources

- IAPWS R7-97(2012), Revised Release on the IAPWS Industrial Formulation
  1997 for the Thermodynamic Properties of Water and Steam,
  <https://iapws.org/technical-guidance/release/IF97-Rev>.
- IAPWS R12-08, Release on the IAPWS Formulation 2008 for the Viscosity of
  Ordinary Water Substance, <https://iapws.org/technical-guidance/release/viscosity>.
- IAPWS R15-11, Release on the IAPWS Formulation 2011 for the Thermal
  Conductivity of Ordinary Water Substance,
  <https://iapws.org/technical-guidance/release/ThCond>.
- IAPWS R1-76(2014), Revised Release on Surface Tension of Ordinary Water
  Substance, <https://iapws.org/technical-guidance/release/Surf-H2O>.
- NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid
  Systems, <https://webbook.nist.gov/chemistry/fluid/>.

This is an independent implementation from the published equations, not
a port of another library's code.

## License

MIT
