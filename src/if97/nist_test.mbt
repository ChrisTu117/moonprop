// Independent check against IAPWS-95, the scientific equation of state for
// water, as computed by the NIST Chemistry WebBook (data in
// nist_data_test.mbt, fetched by tools/gen_nist.py).
//
// IAPWS-95 and IAPWS-IF97 are different equations, so they do not agree to
// the last digit. Section 12 of the IF97 release gives the uncertainty of
// IF97 in Figs. 3 to 6; the tolerances below follow those figures, taking
// the larger value where a point is near a dividing line. Points in the
// critical region, where the figures give no bound or more than 2 %, are
// left out.

///|
/// Liquid side of the saturation line (below 623.15 K, where Figs. 3 to 5
/// draw separate bands for liquid and vapor).
fn liquid(p : Double, t : Double) -> Bool {
  t <= 623.15 && p >= @if97.psat(t)
}

///|
/// Figure 3: tolerance on specific volume, as a fraction.
fn tol_v(p : Double, t : Double) -> Double {
  if t <= 580.0 {
    if !liquid(p, t) {
      0.0005
    } else if t <= 420.0 {
      // 0.003 % below 10 MPa, 0.005 % above.
      if p >= 10.0 {
        0.00005
      } else {
        0.00003
      }
    } else {
      0.00015
    }
  } else if t <= 780.0 {
    if p >= 30.0 {
      0.0015
    } else {
      0.001
    }
  } else {
    0.003
  }
}

///|
/// Figure 4: tolerance on cp, as a fraction.
fn tol_cp(p : Double, t : Double) -> Double {
  if t <= 610.0 {
    if !liquid(p, t) {
      0.003
    } else if p >= 20.0 {
      // 0.4 % below about 330 K, 0.3 % above; take the larger.
      0.004
    } else {
      0.002
    }
  } else {
    0.005
  }
}

///|
/// Figure 5: tolerance on the speed of sound, as a fraction.
fn tol_w(p : Double, t : Double) -> Double {
  if t <= 600.0 {
    if liquid(p, t) && p >= 8.0 {
      0.004
    } else {
      0.003
    }
  } else if p >= 15.0 {
    0.01
  } else if p >= 9.0 {
    0.005
  } else {
    0.003
  }
}

///|
/// The critical region of Figs. 3 to 5, with a margin.
fn near_critical(p : Double, t : Double) -> Bool {
  t >= 600.0 && t <= 800.0 && p >= 10.0 && p <= 40.0
}

///|
test "single-phase properties agree with IAPWS-95 (NIST) within the IF97 uncertainty" {
  let mut checked = 0
  let worst = FixedArray::make(3, 0.0)
  for pt in nist_points {
    let (p, t, v, _h, _s, cp, w, _phase) = pt
    if near_critical(p, t) || t > 1273.0 || (t > 1073.15 && p > 50.0) {
      continue
    }
    // Leave out points within 1 % of the saturation pressure, where the two
    // formulations may put the point in different phases.
    if t <= 623.15 && ((p - @if97.psat(t)) / p).abs() < 0.01 {
      continue
    }
    let s = @if97.props_pt(p, t)
    let dv = ((s.v - v) / v).abs()
    let dcp = ((s.cp - cp) / cp).abs()
    let dw = ((s.w - w) / w).abs()
    if dv > tol_v(p, t) {
      fail("v at p = \{p} MPa, T = \{t} K: IF97 \{s.v}, IAPWS-95 \{v}")
    }
    if dcp > tol_cp(p, t) {
      fail("cp at p = \{p} MPa, T = \{t} K: IF97 \{s.cp}, IAPWS-95 \{cp}")
    }
    if dw > tol_w(p, t) {
      fail("w at p = \{p} MPa, T = \{t} K: IF97 \{s.w}, IAPWS-95 \{w}")
    }
    worst[0] = if dv > worst[0] { dv } else { worst[0] }
    worst[1] = if dcp > worst[1] { dcp } else { worst[1] }
    worst[2] = if dw > worst[2] { dw } else { worst[2] }
    checked = checked + 1
  }
  // The README states the number of points and the largest differences.
  assert_eq(checked, 357)
  assert_true(worst[0] >= 0.00035 && worst[0] < 0.00037) // v 0.036 %
  assert_true(worst[1] >= 0.0035 && worst[1] < 0.0037) // cp 0.36 %
  assert_true(worst[2] >= 0.0032 && worst[2] < 0.0034) // w 0.33 %
}

///|
test "enthalpy and entropy agree with IAPWS-95 (NIST)" {
  // IF97 gives no uncertainty for h and s themselves (Section 12). Both
  // formulations use the same reference state (u = s = 0 for the liquid at
  // the triple point), so the values are directly comparable; we require
  // agreement within 0.1 % of h and s, a bound chosen by this library.
  let mut checked = 0
  for pt in nist_points {
    let (p, t, _v, h, s, _cp, _w, _phase) = pt
    if near_critical(p, t) || t > 1273.0 || (t > 1073.15 && p > 50.0) {
      continue
    }
    if t <= 623.15 && ((p - @if97.psat(t)) / p).abs() < 0.01 {
      continue
    }
    let x = @if97.props_pt(p, t)
    if ((x.h - h) / h).abs() > 0.001 {
      fail("h at p = \{p} MPa, T = \{t} K: IF97 \{x.h}, IAPWS-95 \{h}")
    }
    // s is near zero close to the triple point; compare absolutely there.
    if (x.s - s).abs() > 0.001 * (if s.abs() > 1.0 { s.abs() } else { 1.0 }) {
      fail("s at p = \{p} MPa, T = \{t} K: IF97 \{x.s}, IAPWS-95 \{s}")
    }
    checked = checked + 1
  }
  assert_eq(checked, 357)
}

///|
test "saturation pressure agrees with IAPWS-95 (NIST) within Fig. 6" {
  // Fig. 6 bounds the uncertainty of Eq. (30) by 0.05 % at most.
  assert_eq(nist_saturation.length(), 601)
  for pt in nist_saturation {
    let (t, p) = pt
    assert_true(t >= 273.15)
    let ps = @if97.psat(t)
    if ((ps - p) / p).abs() > 0.0005 {
      fail("psat at T = \{t} K: IF97 \{ps}, IAPWS-95 \{p}")
    }
  }
}
