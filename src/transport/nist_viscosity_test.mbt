// Viscosity against the NIST Chemistry WebBook, which evaluates IAPWS
// R12-08 in full: IAPWS-95 densities and the critical enhancement mu2.

///|
/// Temperature (K) of the curve in footnote 2 of IAPWS R12-08: above it,
/// leaving out mu2 changes the viscosity by less than 0.0051 %.
fn mu2_boundary(rho : Double) -> Double {
  457.95895935062 +
  rho *
  (1.68077273385305 + rho * (-3.24405775203984e-3 + rho * 1.43032446173023e-6))
}

///|
test "viscosity(rho, T) matches the full formulation where mu2 is negligible" {
  let mut n = 0
  for r in nist_transport {
    let (_, t, rho, mu, _, _) = r
    let d = (@transport.viscosity(rho, t) * 1.0e6 - mu).abs() / mu
    let in_box = t > 645.91 && t < 650.77 && rho > 245.8 && rho < 405.3
    if t > mu2_boundary(rho) {
      // Footnote 2: leaving out mu2 changes mu by less than 0.0051 %.
      n = n + 1
      if d > 5.1e-5 {
        fail("T = \{t} K, rho = \{rho}: differs from NIST by \{d * 100.0} %")
      }
    } else if !in_box && d > 0.02 {
      // Eq. (13): outside this box mu2 contributes less than 2 %.
      fail("T = \{t} K, rho = \{rho}: differs from NIST by \{d * 100.0} %")
    }
  }
  // 318 of the 360 points lie above the footnote-2 curve.
  assert_eq(n, 318)
}

///|
test "viscosity_pt with IF97 densities stays within 0.1 % of NIST" {
  // IAPWS R12-08 Section 3: with IF97 densities the error is smaller than
  // the uncertainty of the correlation. 0.1 % is our own, tighter bound;
  // the largest difference found is 0.030 % (60 MPa, 725 K).
  let mut n = 0
  let mut worst = 0.0
  for r in nist_transport {
    let (p, t, _, mu, _, _) = r
    let v = @transport.viscosity_pt(p, t) catch { _ => continue }
    let d = (v * 1.0e6 - mu).abs() / mu
    if d > worst {
      worst = d
    }
    n = n + 1
  }
  assert_eq(n, 352)
  assert_true(worst < 0.001)
  assert_true(worst > 0.0003 && worst < 0.00031)
}

///|
test "viscosity_pt rejects temperatures above 1173.15 K" {
  let r = try @transport.viscosity_pt(1.0, 1200.0) catch {
    e => "\{e}"
  } noraise {
    _ => "no error"
  }
  assert_true(r.contains("1173.15"))
}
