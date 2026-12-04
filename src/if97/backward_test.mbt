// Numerical consistency of the backward equations with the basic
// equations. The release reports the largest temperature differences
// found over ten million random points: Eqs. (12) and (14) for region 1,
// Tables 23 and 28 for region 2. Our implementation must not exceed them
// anywhere on a dense grid.

///|
/// Largest |T_backward - T| in mK per subregion over a (p, T) grid.
fn region2_points() -> Array[(Double, Double)] {
  let pts = []
  // log-spaced pressures from the triple point to 100 MPa
  for i in 0..<=80 {
    let p = 611.213e-6 * @math.pow(100.0 / 611.213e-6, i.to_double() / 80.0)
    for k in 0..<=400 {
      let t = 273.15 + 800.0 * k.to_double() / 400.0
      let in_region2 = if t <= 623.15 {
        p < @if97.psat(t)
      } else if t <= 863.15 {
        p <= @if97.b23_pressure(t)
      } else {
        true
      }
      if in_region2 {
        pts.push((p, t))
      }
    }
  }
  pts
}

///|
test "region 1 backward equations agree with Eq. (7) within Eqs. (12) and (14)" {
  let mut max_h = 0.0
  let mut max_s = 0.0
  let mut n = 0
  for k in 0..<=350 {
    let t = 273.15 + k.to_double()
    let p0 = @if97.psat(t)
    for i in 0..<=50 {
      let p = p0 + (100.0 - p0) * i.to_double() / 50.0
      let st = @if97.region1(p, t)
      let dh = 1000.0 * (@if97.region1_t_ph(p, st.h) - t).abs()
      let ds = 1000.0 * (@if97.region1_t_ps(p, st.s) - t).abs()
      max_h = if dh > max_h { dh } else { max_h }
      max_s = if ds > max_s { ds } else { max_s }
      n = n + 1
    }
  }
  assert_true(n > 17000)
  // |dT|max printed in Eq. (12): 23.6 mK; Eq. (14): 21.8 mK.
  if max_h > 23.65 {
    fail("T(p,h): max |dT| = \{max_h} mK exceeds 23.6 mK")
  }
  if max_s > 21.85 {
    fail("T(p,s): max |dT| = \{max_s} mK exceeds 21.8 mK")
  }
}

///|
test "region 2 backward equations agree with Eq. (15) within Tables 23 and 28" {
  let max_h = FixedArray::make(3, 0.0)
  let max_s = FixedArray::make(3, 0.0)
  let pts = region2_points()
  assert_true(pts.length() > 15000)
  for pt in pts {
    let (p, t) = pt
    let st = @if97.region2(p, t)
    let sub_h = if p <= 4.0 {
      0
    } else if p <= 6.5467 || st.h >= @if97.b2bc_enthalpy(p) {
      1
    } else {
      2
    }
    let sub_s = if p <= 4.0 { 0 } else if st.s >= 5.85 { 1 } else { 2 }
    let dh = 1000.0 * (@if97.region2_t_ph(p, st.h) - t).abs()
    let ds = 1000.0 * (@if97.region2_t_ps(p, st.s) - t).abs()
    if dh > max_h[sub_h] {
      max_h[sub_h] = dh
    }
    if ds > max_s[sub_s] {
      max_s[sub_s] = ds
    }
  }
  // Table 23 (T(p,h)): 9.3, 9.6, 23.7 mK; Table 28 (T(p,s)): 8.8, 6.5, 19.0.
  let printed_h = [9.3, 9.6, 23.7]
  let printed_s = [8.8, 6.5, 19.0]
  let names = ["2a", "2b", "2c"]
  for k in 0..<3 {
    if max_h[k] > printed_h[k] + 0.05 {
      fail("T(p,h) \{names[k]}: max |dT| = \{max_h[k]} mK exceeds Table 23")
    }
    if max_s[k] > printed_s[k] + 0.05 {
      fail("T(p,s) \{names[k]}: max |dT| = \{max_s[k]} mK exceeds Table 28")
    }
  }
}
