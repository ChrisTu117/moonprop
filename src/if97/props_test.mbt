///|
fn rel(a : Double, b : Double) -> Double {
  ((a - b) / b).abs()
}

///|
test "props_pt picks the region" {
  assert_eq(@if97.region_pt(3.0, 300.0), @if97.Region1)
  assert_eq(@if97.region_pt(0.0035, 300.0), @if97.Region2)
  assert_eq(@if97.region_pt(25.5837018, 650.0), @if97.Region3)
  assert_eq(@if97.region_pt(30.0, 700.0), @if97.Region2)
  assert_eq(@if97.region_pt(30.0, 900.0), @if97.Region2)
  assert_eq(@if97.region_pt(30.0, 1500.0), @if97.Region5)
  // Exactly on the saturation line: the liquid side.
  let ps = @if97.psat(450.0)
  assert_eq(@if97.region_pt(ps, 450.0), @if97.Region1)
}

///|
test "props_pt matches the region equations" {
  let a = @if97.props_pt(3.0, 300.0)
  assert_eq(a.h, @if97.region1(3.0, 300.0).h)
  let b = @if97.props_pt(30.0, 700.0)
  assert_eq(b.h, @if97.region2(30.0, 700.0).h)
  let c = @if97.props_pt(30.0, 2000.0)
  assert_eq(c.h, @if97.region5(30.0, 2000.0).h)
}

///|
test "region 3 density from (p, T) recovers the Table 33 states" {
  // Pressures from Table 33 (nine digits), so the densities come back to
  // about 1e-8.
  let cases = [
    (25.5837018, 650.0, 500.0),
    (22.2930643, 650.0, 200.0),
    (78.3095639, 750.0, 500.0),
  ]
  for c in cases {
    let (p, t, rho) = c
    let s = @if97.props_pt(p, t)
    assert_eq(s.region, @if97.Region3)
    if rel(s.rho, rho) > 1.0e-7 {
      fail("rho at p = \{p}, T = \{t}: got \{s.rho}, expected \{rho}")
    }
  }
}

///|
test "region 3 vapor branch below the critical temperature" {
  // At 640 K the B23 line is below the saturation pressure, so region 3
  // holds vapor-like states between them and liquid-like states above.
  let t = 640.0
  let ps = @if97.psat(t)
  let pb = @if97.b23_pressure(t)
  assert_true(pb < ps)
  let vap = @if97.props_pt(0.5 * (pb + ps), t)
  let liq = @if97.props_pt(ps + 1.0, t)
  assert_true(vap.rho < @if97.rho_crit)
  assert_true(liq.rho > @if97.rho_crit)
  // Round trip in pressure to near machine precision.
  assert_true(rel(@if97.region3(vap.rho, t).p, 0.5 * (pb + ps)) < 1.0e-12)
  assert_true(rel(@if97.region3(liq.rho, t).p, ps + 1.0) < 1.0e-12)
}

///|
fn raises(f : () -> Unit raise) -> Bool {
  try f() catch {
    _ => true
  } noraise {
    _ => false
  }
}

///|
test "out-of-range inputs raise" {
  let bad = [
    (0.0, 300.0),
    (-1.0, 300.0),
    (101.0, 300.0),
    (51.0, 1500.0),
    (1.0, 270.0),
    (1.0, 2300.0),
  ]
  for c in bad {
    let (p, t) = c
    assert_true(raises(() => @if97.props_pt(p, t) |> ignore))
  }
  assert_true(raises(() => @if97.saturation_pressure(650.0) |> ignore))
  assert_true(raises(() => @if97.saturation_temperature(23.0) |> ignore))
  assert_true(!raises(() => @if97.saturation_pressure(273.15) |> ignore))
}

///|
test "saturation equations are mutual inverses" {
  let mut t = 273.15
  while t <= 647.0 {
    let back = @if97.tsat(@if97.psat(t))
    if (back - t).abs() > 1.0e-9 * t {
      fail("tsat(psat(\{t})) = \{back}")
    }
    t = t + 0.5
  }
}

///|
/// Largest differences between two region equations at the same (p, T), in
/// the units of Table 43: v, cp, w in %, h and g in kJ/kg, s in J/(kg K).
fn max_inconsistency(
  xs : Array[@if97.State],
  ys : Array[@if97.State],
) -> FixedArray[Double] {
  let m = FixedArray::make(6, 0.0)
  for k in 0..<xs.length() {
    let x = xs[k]
    let y = ys[k]
    let t = x.t
    // Relative differences are taken with respect to the first equation
    // (region 1 or 2); with that choice the maxima reproduce Table 43.
    let d = [
      100.0 * rel(y.v, x.v),
      (x.h - y.h).abs(),
      100.0 * rel(y.cp, x.cp),
      1000.0 * (x.s - y.s).abs(),
      (x.h - t * x.s - (y.h - t * y.s)).abs(),
      100.0 * rel(y.w, x.w),
    ]
    for j in 0..<6 {
      if d[j] > m[j] {
        m[j] = d[j]
      }
    }
  }
  m
}

///|
fn check_table43(
  name : String,
  got : FixedArray[Double],
  printed : Array[Double],
) -> Unit raise {
  let labels = ["v %", "h kJ/kg", "cp %", "s J/(kg K)", "g kJ/kg", "w %"]
  for k in 0..<6 {
    // Table 43 prints three decimals: our maximum must round to the same
    // value. This checks the region 3 solver and the region equations
    // against an independent published result, not just a bound.
    if (got[k] - printed[k]).abs() > 0.0005 {
      fail(
        "\{name} \{labels[k]}: max inconsistency \{got[k]}, Table 43 gives \{printed[k]}",
      )
    }
  }
}

///|
fn region3_at(p : Double, t : Double) -> @if97.State raise {
  @if97.region3_pt(p, t)
}

///|
test "Table 43: consistency at the region 1/3 boundary" {
  // 623.15 K from the saturation pressure to 100 MPa.
  let t = 623.15
  let p0 = @if97.psat(t)
  let pts = []
  for k in 0..<=1000 {
    pts.push((p0 + (100.0 - p0) * k.to_double() / 1000.0, t))
  }
  let r1 = pts.map(fn(pt) { @if97.region1(pt.0, pt.1) })
  let r3 = []
  for pt in pts {
    r3.push(region3_at(pt.0, pt.1))
  }
  let m = max_inconsistency(r1, r3)
  check_table43("regions 1/3", m, [0.004, 0.031, 0.195, 0.042, 0.005, 0.299])
}

///|
test "Table 43: consistency at the region 2/3 boundary" {
  // The B23 line from 623.15 K to 863.15 K.
  // k = 0 is the corner T = 623.15 K where B23 meets the saturation line
  // and region 1; the B23 pressure there is 2e-11 MPa above Eq. (30), so
  // the corner itself belongs to the liquid side.
  let pts = []
  for k in 1..<=1000 {
    let t = 623.15 + 240.0 * k.to_double() / 1000.0
    pts.push((@if97.b23_pressure(t), t))
  }
  let r2 = pts.map(fn(pt) { @if97.region2(pt.0, pt.1) })
  let r3 = []
  for pt in pts {
    r3.push(region3_at(pt.0, pt.1))
  }
  let m = max_inconsistency(r2, r3)
  check_table43("regions 2/3", m, [0.018, 0.134, 0.353, 0.177, 0.005, 0.403])
}

///|
test "Table 43: consistency at the region 2/5 boundary" {
  // 1073.15 K from (almost) zero to 50 MPa.
  let pts = []
  for k in 1..<=1000 {
    pts.push((50.0 * k.to_double() / 1000.0, 1073.15))
  }
  let m = max_inconsistency(
    pts.map(fn(pt) { @if97.region2(pt.0, pt.1) }),
    pts.map(fn(pt) { @if97.region5(pt.0, pt.1) }),
  )
  check_table43("regions 2/5", m, [0.012, 0.096, 0.074, 0.142, 0.087, 0.046])
}

///|
test "saturated states on both sides of 623.15 K" {
  for t in [300.0, 450.0, 623.0, 623.3, 640.0, 647.0] {
    let l = @if97.saturated_liquid(t)
    let v = @if97.saturated_vapor(t)
    let ps = @if97.psat(t)
    assert_true(l.rho > v.rho)
    assert_true(rel(l.p, ps) < 1.0e-12)
    assert_true(rel(v.p, ps) < 1.0e-12)
  }
  assert_true(raises(() => @if97.saturated_liquid(647.096) |> ignore))
  assert_true(raises(() => @if97.saturated_vapor(270.0) |> ignore))
}

///|
/// Largest |g_liquid - g_vapor| (kJ/kg) over `n` evenly spaced temperatures.
fn max_dg(t0 : Double, t1 : Double, n : Int32) -> Double raise {
  let mut m = 0.0
  for k in 0..<=n {
    let t = t0 + (t1 - t0) * k.to_double() / n.to_double()
    let l = @if97.saturated_liquid(t)
    let v = @if97.saturated_vapor(t)
    let dg = (l.h - t * l.s - (v.h - t * v.s)).abs()
    if dg > m {
      m = dg
    }
  }
  m
}

///|
test "Table 44: Gibbs energy inconsistency on the saturation line" {
  // Table 44 prints the largest difference in g between the liquid and
  // vapor equations at the saturation pressure of Eq. (30): 0.012 kJ/kg
  // from 273.16 K to 623.15 K (Eqs. (7) and (15)) and 0.002 kJ/kg from
  // 623.15 K to the critical point (Eq. (28) on both branches).
  let low = max_dg(273.16, 623.15, 3000)
  let high = max_dg(623.15 + 1.0e-6, 647.096 - 1.0e-6, 3000)
  if (low - 0.012).abs() > 0.0005 {
    fail("below 623.15 K: max dg \{low}, Table 44 gives 0.012")
  }
  if (high - 0.002).abs() > 0.0005 {
    fail("above 623.15 K: max dg \{high}, Table 44 gives 0.002")
  }
}

///|
test "kappa_t agrees with a finite difference of density in every region" {
  // Tables 7 to 9 of IAPWS R15-11 check (d rho / d p)_T in regions 1 to 3
  // to nine digits (src/transport); this also covers region 5 and the
  // metastable-vapor equation.
  let cases : Array[(String, (Double, Double) -> @if97.State, Double, Double)] = [
    ("region 1", @if97.region1, 50.0, 400.0),
    ("region 2", @if97.region2, 1.0, 600.0),
    ("metastable", @if97.region2_metastable, 1.0, 450.0),
    ("region 5", @if97.region5, 10.0, 1500.0),
    (
      "region 3",
      (p, t) => @if97.region3_pt(p, t) catch { _ => panic() },
      30.0,
      680.0,
    ),
  ]
  for c in cases {
    let (name, f, p, t) = c
    let dp = 1.0e-5 * p
    let s = f(p, t)
    let drho_dp = (f(p + dp, t).rho - f(p - dp, t).rho) / (2.0 * dp)
    let fd = drho_dp / s.rho
    if (s.kappa_t - fd).abs() > 1.0e-6 * fd.abs() {
      fail("\{name}: kappa_t = \{s.kappa_t}, finite difference \{fd}")
    }
  }
}
