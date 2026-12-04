// Properties from (p, h) and from (p, s), the usual inputs of turbine,
// pump, throttle and heat-exchanger calculations.
//
// The region is found from the saturation line and region boundaries; the
// backward equations of IF97 give the temperature, and up to a few Newton
// steps on the basic equation then make h (or s) consistent with the
// basic equation to about 1e-12 relative. Between saturated liquid and
// vapor the result is a two-phase mixture (Region4) with its quality.

///|
/// Saturation pressure at 623.15 K, the corner of regions 1, 2, 3 and 4.
fn p_corner() -> Double {
  psat(623.15)
}

///|
fn check_pressure(p : Double) -> Unit raise If97Error {
  if !(p >= 611.213e-6 && p <= 100.0) {
    raise OutOfRange("p = \{p} MPa is outside 0.000611213..100 MPa")
  }
}

///|
/// Two-phase mixture of saturated liquid `l` and vapor `v` with vapor mass
/// fraction `x`. Extensive properties are mass averages; cp, cv, w and
/// kappa_t are not defined for a mixture and are NaN.
fn mixture(l : State, g : State, x : Double) -> State {
  let v = l.v + x * (g.v - l.v)
  let nan = @double.not_a_number
  {
    region: Region4,
    p: l.p,
    t: l.t,
    rho: 1.0 / v,
    v,
    h: l.h + x * (g.h - l.h),
    u: l.u + x * (g.u - l.u),
    s: l.s + x * (g.s - l.s),
    cp: nan,
    cv: nan,
    w: nan,
    kappa_t: nan,
    quality: Some(x),
  }
}

///|
/// Newton steps on T so that `get(f(p, T))` equals `target`; `slope` is the
/// derivative d(get)/dT at constant p.
fn refine(
  f : (Double, Double) -> State,
  p : Double,
  t0 : Double,
  target : Double,
  get : (State) -> Double,
  slope : (State) -> Double,
) -> State {
  let mut st = f(p, t0)
  for _ in 0..<6 {
    let dt = (get(st) - target) / slope(st)
    st = f(p, st.t - dt)
    if dt.abs() <= 1.0e-12 * st.t {
      break
    }
  }
  st
}

///|
fn by_h(s : State) -> Double {
  s.h
}

///|
fn dh_dt(s : State) -> Double {
  s.cp
}

///|
fn by_s(s : State) -> Double {
  s.s
}

///|
fn ds_dt(s : State) -> Double {
  s.cp / s.t
}

///|
/// Properties at pressure `p` (MPa) and specific enthalpy `h` (kJ/kg).
///
/// Covers regions 1 and 2 and the two-phase region up to the saturation
/// pressure at 623.15 K (16.53 MPa). States in region 3 or region 5 raise
/// `OutOfRange` for now.
pub fn props_ph(p : Double, h : Double) -> State raise If97Error {
  props_px(p, h, "h", by_h, dh_dt, region1_t_ph, region2_t_ph)
}

///|
/// Properties at pressure `p` (MPa) and specific entropy `s` (kJ/(kg K)).
///
/// Same coverage as `props_ph`.
pub fn props_ps(p : Double, s : Double) -> State raise If97Error {
  props_px(p, s, "s", by_s, ds_dt, region1_t_ps, region2_t_ps)
}

///|
fn props_px(
  p : Double,
  x : Double,
  name : String,
  get : (State) -> Double,
  slope : (State) -> Double,
  t1 : (Double, Double) -> Double,
  t2 : (Double, Double) -> Double,
) -> State raise If97Error {
  check_pressure(p)
  // Lowest value: liquid at 273.15 K. Highest: vapor at 1073.15 K.
  let lowest = get(region1(p, 273.15))
  let highest = get(region2(p, 1073.15))
  if x < lowest {
    raise OutOfRange(
      "\{name} = \{x} is below its value at 273.15 K and \{p} MPa",
    )
  }
  if x > highest {
    raise OutOfRange(
      "\{name} = \{x} is above its value at 1073.15 K and \{p} MPa (region 5 from (p, \{name}) is not supported yet)",
    )
  }
  if p <= p_corner() {
    let ts = tsat(p)
    let l = region1(p, ts)
    let g = region2(p, ts)
    let xl = get(l)
    let xg = get(g)
    if x <= xl {
      refine(region1, p, t1(p, x), x, get, slope)
    } else if x >= xg {
      refine(region2, p, t2(p, x), x, get, slope)
    } else {
      mixture(l, g, (x - xl) / (xg - xl))
    }
  } else {
    let top1 = get(region1(p, 623.15))
    let bottom2 = get(region2(p, b23_temperature(p)))
    if x <= top1 {
      refine(region1, p, t1(p, x), x, get, slope)
    } else if x >= bottom2 {
      refine(region2, p, t2(p, x), x, get, slope)
    } else {
      raise OutOfRange(
        "p = \{p} MPa, \{name} = \{x} is in region 3; region 3 from (p, \{name}) is not supported yet",
      )
    }
  }
}
