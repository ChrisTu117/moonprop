// Thermal conductivity against the NIST Chemistry WebBook, which evaluates
// IAPWS R15-11 in full (IAPWS-95 properties, scientific viscosity).

///|
test "thermal_conductivity_pt stays within 0.1 % of NIST" {
  // Section 3.3 of IAPWS R15-11: the industrial form deviates much less
  // than the uncertainty of the correlation, except near the critical
  // point. 0.1 % is our own bound; the largest difference found is
  // 0.049 % (60 MPa, 725 K).
  let mut n = 0
  let mut worst = 0.0
  for r in nist_transport {
    let (p, t, _, _, lam, _) = r
    let v = @transport.thermal_conductivity_pt(p, t) catch { _ => continue }
    let d = (v - lam).abs() / lam
    if d > worst {
      worst = d
    }
    n = n + 1
  }
  assert_eq(n, 352)
  assert_true(worst < 0.001)
  assert_true(worst > 0.00049 && worst < 0.000491)
}

///|
test "thermal conductivity: range and two-phase states" {
  let fails = (f : () -> Unit raise) => {
    try f() catch {
      _ => true
    } noraise {
      _ => false
    }
  }
  assert_true(
    fails(() => @transport.thermal_conductivity_pt(1.0, 1200.0) |> ignore),
  )
  assert_true(
    fails(() => @transport.thermal_conductivity_pt(120.0, 500.0) |> ignore),
  )
  let wet = @if97.props_ph(0.01, 2000.0)
  assert_true(fails(() => @transport.thermal_conductivity(wet) |> ignore))
  // Region 5: no critical enhancement.
  let s = @if97.props_pt(1.0, 1100.0)
  assert_eq(s.region, @if97.Region5)
  let c = @transport.conductivity_terms(s, critical=false)
  assert_eq(@transport.thermal_conductivity(s), c.lambda0 * c.lambda1 * 1.0e-3)
}
