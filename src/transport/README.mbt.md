# `transport`: viscosity, thermal conductivity and surface tension of water

Industrial forms of IAPWS R12-08 (viscosity) and IAPWS R15-11 (thermal
conductivity), with thermodynamic properties from `@if97`, and IAPWS
R1-76(2014) (surface tension). The code blocks
in this file are compiled and run by `moon test`.

```mbt check
///|
test "liquid water at 1 atm, 25 °C" {
  let mu = @transport.viscosity_pt(0.101325, 298.15) // Pa s
  let k = @transport.thermal_conductivity_pt(0.101325, 298.15) // W/(m K)
  inspect(
    @math.round(mu * 1.0e9) / 1000.0,
    content=(
      #|890.022
    ),
  ) // uPa s
  inspect(
    @math.round(k * 10000.0) / 10000.0,
    content=(
      #|0.6065
    ),
  )
}

///|
test "near the critical point the enhancement dominates" {
  let s = @if97.region3(322.0, 647.35) // rho in kg/m3, T in K
  let c = @transport.conductivity_terms(s)
  inspect(
    @math.round(c.lambda0 * c.lambda1 * 10.0) / 10.0,
    content=(
      #|256.2
    ),
  ) // mW/(m K)
  inspect(
    @math.round(c.lambda2 * 10.0) / 10.0,
    content=(
      #|985.6
    ),
  )
}
```
