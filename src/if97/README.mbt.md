# `if97`: water and steam, IAPWS-IF97

The code blocks in this file are compiled and run by `moon test`.

## Properties at given pressure and temperature

```mbt check
///|
test "superheated steam at 10 MPa, 500 °C" {
  let s = @if97.props_pt(10.0, 773.15) // p in MPa, T in K
  inspect(
    s.region,
    content=(
      #|Region2
    ),
  )
  inspect(
    @math.round(s.h * 100.0) / 100.0,
    content=(
      #|3375.06
    ),
  ) // kJ/kg
  inspect(
    @math.round(s.s * 10000.0) / 10000.0,
    content=(
      #|6.5993
    ),
  ) // kJ/(kg K)
  inspect(
    @math.round(s.rho * 1000.0) / 1000.0,
    content=(
      #|30.476
    ),
  ) // kg/m3
}
```

## Saturation line

```mbt check
///|
test "boiling point at 1 atm and saturation pressure at 200 °C" {
  let t = @if97.saturation_temperature(0.101325) // K
  inspect(
    @math.round((t - 273.15) * 1000.0) / 1000.0,
    content=(
      #|99.974
    ),
  )
  let p = @if97.saturation_pressure(473.15) // MPa
  inspect(
    @math.round(p * 1.0e5) / 1.0e5,
    content=(
      #|1.55467
    ),
  )
  let liquid = @if97.saturated_liquid(473.15)
  let vapor = @if97.saturated_vapor(473.15)
  // Enthalpy of vaporization, kJ/kg
  inspect(
    @math.round((vapor.h - liquid.h) * 100.0) / 100.0,
    content=(
      #|1939.67
    ),
  )
}
```

## From pressure and entropy or enthalpy

```mbt check
///|
test "turbine exit after isentropic expansion to 10 kPa" {
  let inlet = @if97.props_pt(10.0, 773.15)
  let exit = @if97.props_ps(0.01, inlet.s) // p in MPa, s in kJ/(kg K)
  inspect(
    exit.region,
    content=(
      #|Region4
    ),
  )
  inspect(
    @math.round(exit.quality.unwrap() * 10000.0) / 10000.0,
    content=(
      #|0.7934
    ),
  )
  inspect(
    @math.round(exit.h * 100.0) / 100.0,
    content=(
      #|2089.64
    ),
  ) // kJ/kg
  // Back to the inlet temperature from (p, h)
  let back = @if97.props_ph(10.0, inlet.h)
  inspect(
    @math.round(back.t * 1000.0) / 1000.0,
    content=(
      #|773.15
    ),
  ) // K
}
```

## Out-of-range input raises an error

```mbt check
///|
test "out of range" {
  let r = try @if97.props_pt(120.0, 500.0) catch {
    e => "\{e}"
  } noraise {
    _ => "no error"
  }
  inspect(
    r,
    content=(
      #|IAPWS-IF97 out of range: p = 120 MPa is above 100 MPa
    ),
  )
}
```
