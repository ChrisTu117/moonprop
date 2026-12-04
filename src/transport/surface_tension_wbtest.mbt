///|
test "Table 1 of IAPWS R1-76: calculated column to two decimals" {
  for k in 0..<75 {
    let t = surf_table1[4 * k] + 273.15
    let calc = surf_table1[4 * k + 3]
    let got = surface_tension(t) * 1.0e3
    if (got - calc).abs() > 0.005 * (1.0 + 1.0e-9) {
      fail("t = \{t - 273.15} °C: got \{got} mN/m, table gives \{calc}")
    }
  }
}

///|
test "Table 1 of IAPWS R1-76: within the uncertainty of the measured values" {
  // Columns 2 and 3 are the recommended experimental values and their
  // uncertainties, data independent of the equation.
  let mut worst = 0.0
  for k in 0..<75 {
    let t = surf_table1[4 * k] + 273.15
    let measured = surf_table1[4 * k + 1]
    let unc = surf_table1[4 * k + 2]
    let d = (surface_tension(t) * 1.0e3 - measured).abs()
    if d > unc {
      fail("t = \{t - 273.15} °C: differs from the measured value by \{d}")
    }
    if d / unc > worst {
      worst = d / unc
    }
  }
  // Largest share of the uncertainty used: 0.62 of it.
  assert_true(worst > 0.617 && worst < 0.618)
}

///|
test "surface tension: range" {
  let fails = (t : Double) => {
    try surface_tension(t) |> ignore catch {
      _ => true
    } noraise {
      _ => false
    }
  }
  assert_true(fails(248.0))
  assert_true(fails(647.2))
  assert_true(!fails(248.15))
  // Zero at the critical temperature.
  assert_eq(surface_tension(647.096), 0.0)
}
