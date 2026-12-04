///|
test "Table 4 of IAPWS R12-08: viscosity with mu2 = 1" {
  // The release prints mu in uPa s with six decimals; ours must round to
  // the same digits.
  for k in 0..<11 {
    let t = visc_table4[3 * k]
    let rho = visc_table4[3 * k + 1]
    let expected = visc_table4[3 * k + 2]
    let got = viscosity(rho, t) * 1.0e6
    if (got - expected).abs() > 0.5e-6 * (1.0 + 1.0e-6) {
      fail(
        "T = \{t} K, rho = \{rho}: got \{got} uPa s, table gives \{expected}",
      )
    }
  }
}
