///|
test "props_ph and props_ps invert props_pt in regions 1 and 2" {
  let mut n = 0
  for i in 0..<=40 {
    let p = 611.3e-6 * @math.pow(100.0 / 611.3e-6, i.to_double() / 40.0)
    for k in 0..<=80 {
      let t = 273.15 + 800.0 * k.to_double() / 80.0
      // Leave out region 3, and points within 0.01 K of saturation, where
      // h and s are within rounding of the saturated values.
      let r = @if97.region_pt(p, t)
      if r == @if97.Region3 {
        continue
      }
      if p <= @if97.p_crit && (t - @if97.tsat(p)).abs() < 0.01 {
        continue
      }
      let st = @if97.props_pt(p, t)
      let a = @if97.props_ph(p, st.h)
      let b = @if97.props_ps(p, st.s)
      assert_eq(a.region, r)
      assert_eq(b.region, r)
      if (a.t - t).abs() > 1.0e-9 * t || (b.t - t).abs() > 1.0e-9 * t {
        fail("p = \{p}, T = \{t}: T(p,h) = \{a.t}, T(p,s) = \{b.t}")
      }
      // The returned state matches the input h and s to about 1e-12.
      let eh = (a.h - st.h).abs() /
        (if st.h.abs() > 1.0 { st.h.abs() } else { 1.0 })
      let es = (b.s - st.s).abs() /
        (if st.s.abs() > 1.0 { st.s.abs() } else { 1.0 })
      if eh > 1.0e-12 || es > 1.0e-12 {
        fail("p = \{p}, T = \{t}: relative h error \{eh}, s error \{es}")
      }
      n = n + 1
    }
  }
  assert_true(n > 2000)
}

///|
test "two-phase states from (p, h) and (p, s)" {
  let p = 0.01
  let l = @if97.saturated_liquid_p(p)
  let g = @if97.saturated_vapor_p(p)
  let h = l.h + 0.25 * (g.h - l.h)
  let m = @if97.props_ph(p, h)
  assert_eq(m.region, @if97.Region4)
  assert_true((m.quality.unwrap() - 0.25).abs() < 1.0e-12)
  assert_true((m.t - l.t).abs() < 1.0e-12)
  // The same state from its entropy.
  let n = @if97.props_ps(p, m.s)
  assert_eq(n.region, @if97.Region4)
  assert_true((n.quality.unwrap() - 0.25).abs() < 1.0e-12)
  assert_true((n.h - h).abs() < 1.0e-9)
  // Single-phase states have no quality; mixtures have no cp.
  assert_true(@if97.props_pt(1.0, 400.0).quality is None)
  assert_true(m.cp.is_nan())
}

///|
test "props_ph and props_ps reject what they do not cover" {
  let fails = (f : () -> Unit raise) => {
    try f() catch {
      _ => true
    } noraise {
      _ => false
    }
  }
  // region 3: 25 MPa, h between region 1 at 623.15 K and B23
  assert_true(fails(() => @if97.props_ph(25.0, 2000.0) |> ignore))
  // above 1073.15 K (region 5)
  assert_true(fails(() => @if97.props_ph(1.0, 4700.0) |> ignore))
  // below 273.15 K
  assert_true(fails(() => @if97.props_ph(1.0, -10.0) |> ignore))
  // pressure out of range
  assert_true(fails(() => @if97.props_ps(120.0, 5.0) |> ignore))
  assert_true(fails(() => @if97.props_ps(0.0, 5.0) |> ignore))
}
