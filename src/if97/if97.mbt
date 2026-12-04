// IAPWS-IF97: the IAPWS Industrial Formulation 1997 for the thermodynamic
// properties of water and steam, IAPWS R7-97(2012). Equation and table
// numbers in comments refer to that document.
//
// Units: p in MPa, T in K, rho in kg/m3, v in m3/kg, h and u in kJ/kg,
// s, cp and cv in kJ/(kg K), w in m/s.

///|
/// Specific gas constant of water, Eq. (1), in kJ/(kg K).
pub let r_water : Double = 0.461526

///|
/// Critical temperature, Eq. (2), in K.
pub let t_crit : Double = 647.096

///|
/// Critical pressure, Eq. (3), in MPa.
pub let p_crit : Double = 22.064

///|
/// Critical density, Eq. (4), in kg/m3.
pub let rho_crit : Double = 322.0

///|
/// The five regions of IAPWS-IF97 (Figure 1 of the release).
#derive(Eq, Debug)
pub(all) enum Region {
  /// Compressed liquid, 273.15 K <= T <= 623.15 K, p above saturation.
  Region1
  /// Superheated vapor up to 1073.15 K.
  Region2
  /// Near-critical states between regions 1 and 2, above the B23 line.
  Region3
  /// The saturation line (two-phase states).
  Region4
  /// High-temperature vapor, 1073.15 K < T <= 2273.15 K, p <= 50 MPa.
  Region5
}

///|
pub impl Show for Region with fn output(self, logger) {
  logger.write_string(
    match self {
      Region1 => "Region1"
      Region2 => "Region2"
      Region3 => "Region3"
      Region4 => "Region4"
      Region5 => "Region5"
    },
  )
}

///|
/// Errors raised for inputs outside the range of validity of IAPWS-IF97, or
/// when an iterative solution fails.
#derive(Debug)
pub(all) suberror If97Error {
  OutOfRange(String)
  NoConvergence(String)
}

///|
pub extend If97Error with @debug.Debug::{to_repr}

///|
pub impl Show for If97Error with fn output(self, logger) {
  match self {
    OutOfRange(msg) => logger.write_string("IAPWS-IF97 out of range: \{msg}")
    NoConvergence(msg) =>
      logger.write_string("IAPWS-IF97 no convergence: \{msg}")
  }
}

///|
/// Thermodynamic state of a single phase.
#derive(Debug)
pub(all) struct State {
  /// Region whose equation gave the properties.
  region : Region
  /// Pressure, MPa.
  p : Double
  /// Temperature, K.
  t : Double
  /// Density, kg/m3.
  rho : Double
  /// Specific volume, m3/kg.
  v : Double
  /// Specific enthalpy, kJ/kg.
  h : Double
  /// Specific internal energy, kJ/kg.
  u : Double
  /// Specific entropy, kJ/(kg K).
  s : Double
  /// Specific isobaric heat capacity, kJ/(kg K).
  cp : Double
  /// Specific isochoric heat capacity, kJ/(kg K).
  cv : Double
  /// Speed of sound, m/s.
  w : Double
  /// Isothermal compressibility -(1/v)(dv/dp) at constant T, 1/MPa.
  kappa_t : Double
  /// Vapor mass fraction for a two-phase state (`Region4`), `None` for a
  /// single phase.
  quality : Double?
}

///|
/// x raised to an integer power.
fn powi(x : Double, n : Int32) -> Double {
  if n < 0 {
    return 1.0 / powi(x, -n)
  }
  let mut result = 1.0
  let mut base = x
  let mut k = n
  while k > 0 {
    if (k & 1) == 1 {
      result = result * base
    }
    base = base * base
    k = k >> 1
  }
  result
}

///|
/// Dimensionless Gibbs free energy and its derivatives, as used in Tables 3,
/// 12 and 39: g, g_pi, g_pipi, g_tau, g_tautau, g_pitau.
priv struct Gibbs {
  g : Double
  g_p : Double
  g_pp : Double
  g_t : Double
  g_tt : Double
  g_pt : Double
}

///|
/// Properties from a Gibbs equation split into ideal-gas part `o` and
/// residual part `r` (Table 12). Region 1 passes its whole equation as `o`
/// with `r` all zero, which reduces Table 12 to Table 3.
fn gibbs_state(
  region : Region,
  p : Double,
  t : Double,
  pi : Double,
  tau : Double,
  o : Gibbs,
  r : Gibbs,
) -> State {
  let rt = r_water * t
  let g_p = o.g_p + r.g_p
  let g_t = o.g_t + r.g_t
  let g_tt = o.g_tt + r.g_tt
  // Specific volume: v = pi * gamma_pi * RT / p; RT/p is in kJ/kg / MPa =
  // 1e-3 m3/kg.
  let v = pi * g_p * rt / p * 1.0e-3
  let h = tau * g_t * rt
  let u = rt * (tau * g_t - pi * g_p)
  let s = r_water * (tau * g_t - (o.g + r.g))
  let cp = -r_water * tau * tau * g_tt
  // cv and w in the general form of Table 3, which equals Table 12 when the
  // ideal-gas part has gamma_pi = 1/pi, gamma_pipi = -1/pi^2, gamma_pitau = 0.
  let g_pp = o.g_pp + r.g_pp
  let g_pt = o.g_pt + r.g_pt
  let a = g_p - tau * g_pt
  let cv = r_water * (-tau * tau * g_tt + a * a / g_pp)
  let w2 = rt * 1000.0 * g_p * g_p / (a * a / (tau * tau * g_tt) - g_pp)
  // kappa_t = -(1/v) dv/dp with v proportional to gamma_pi and
  // d/dp = (pi/p) d/dpi (Table 3 and Table 12 of the release).
  let kappa_t = -pi * g_pp / (g_p * p)
  {
    region,
    p,
    t,
    rho: 1.0 / v,
    v,
    h,
    u,
    s,
    cp,
    cv,
    w: w2.sqrt(),
    kappa_t,
    quality: None,
  }
}

///|
let zero_gibbs : Gibbs = {
  g: 0.0,
  g_p: 0.0,
  g_pp: 0.0,
  g_t: 0.0,
  g_tt: 0.0,
  g_pt: 0.0,
}

// ---------------------------------------------------------------------------
// Region 1, Eq. (7)

///|
fn gibbs1(pi : Double, tau : Double) -> Gibbs {
  let x = 7.1 - pi
  let y = tau - 1.222
  let mut g = 0.0
  let mut g_p = 0.0
  let mut g_pp = 0.0
  let mut g_t = 0.0
  let mut g_tt = 0.0
  let mut g_pt = 0.0
  for k in 0..<r1_n.length() {
    let n = r1_n[k]
    let i = r1_i[k]
    let j = r1_j[k]
    let fi = i.to_double()
    let fj = j.to_double()
    let xi = powi(x, i)
    let xi1 = powi(x, i - 1)
    let yj = powi(y, j)
    let yj1 = powi(y, j - 1)
    g = g + n * xi * yj
    g_p = g_p - n * fi * xi1 * yj
    g_pp = g_pp + n * fi * (fi - 1.0) * powi(x, i - 2) * yj
    g_t = g_t + n * xi * fj * yj1
    g_tt = g_tt + n * xi * fj * (fj - 1.0) * powi(y, j - 2)
    g_pt = g_pt - n * fi * xi1 * fj * yj1
  }
  { g, g_p, g_pp, g_t, g_tt, g_pt, }
}

///|
/// Region 1 properties at pressure `p` (MPa) and temperature `t` (K) from the
/// basic equation, Eq. (7). No range check; see `props_pt`.
pub fn region1(p : Double, t : Double) -> State {
  let pi = p / 16.53
  let tau = 1386.0 / t
  gibbs_state(Region1, p, t, pi, tau, gibbs1(pi, tau), zero_gibbs)
}

// ---------------------------------------------------------------------------
// Region 2, Eqs. (15) to (17)

///|
fn gibbs2_ideal(pi : Double, tau : Double, n1 : Double, n2 : Double) -> Gibbs {
  let mut g = @math.ln(pi)
  let mut g_t = 0.0
  let mut g_tt = 0.0
  for k in 0..<r2_n0.length() {
    let n = if k == 0 { n1 } else if k == 1 { n2 } else { r2_n0[k] }
    let j = r2_j0[k]
    let fj = j.to_double()
    g = g + n * powi(tau, j)
    g_t = g_t + n * fj * powi(tau, j - 1)
    g_tt = g_tt + n * fj * (fj - 1.0) * powi(tau, j - 2)
  }
  { g, g_p: 1.0 / pi, g_pp: -1.0 / (pi * pi), g_t, g_tt, g_pt: 0.0, }
}

///|
/// Residual part of a Gibbs equation sum n pi^I (tau - shift)^J.
fn gibbs_residual(
  pi : Double,
  tau : Double,
  shift : Double,
  ci : FixedArray[Int32],
  cj : FixedArray[Int32],
  cn : FixedArray[Double],
) -> Gibbs {
  let y = tau - shift
  let mut g = 0.0
  let mut g_p = 0.0
  let mut g_pp = 0.0
  let mut g_t = 0.0
  let mut g_tt = 0.0
  let mut g_pt = 0.0
  for k in 0..<cn.length() {
    let n = cn[k]
    let i = ci[k]
    let j = cj[k]
    let fi = i.to_double()
    let fj = j.to_double()
    let pii = powi(pi, i)
    let pii1 = powi(pi, i - 1)
    let yj = powi(y, j)
    let yj1 = powi(y, j - 1)
    g = g + n * pii * yj
    g_p = g_p + n * fi * pii1 * yj
    g_pp = g_pp + n * fi * (fi - 1.0) * powi(pi, i - 2) * yj
    g_t = g_t + n * pii * fj * yj1
    g_tt = g_tt + n * pii * fj * (fj - 1.0) * powi(y, j - 2)
    g_pt = g_pt + n * fi * pii1 * fj * yj1
  }
  { g, g_p, g_pp, g_t, g_tt, g_pt, }
}

///|
/// Region 2 properties at `p` (MPa) and `t` (K) from the basic equation,
/// Eq. (15). No range check; see `props_pt`.
pub fn region2(p : Double, t : Double) -> State {
  let pi = p
  let tau = 540.0 / t
  gibbs_state(
    Region2,
    p,
    t,
    pi,
    tau,
    gibbs2_ideal(pi, tau, r2_n0[0], r2_n0[1]),
    gibbs_residual(pi, tau, 0.5, r2_i, r2_j, r2_n),
  )
}

///|
/// Metastable-vapor properties at `p` (MPa) and `t` (K) from the supplementary
/// equation for the metastable-vapor region, Eq. (18), valid from the
/// saturated-vapor line to the 5 % equilibrium moisture line for p <= 10 MPa.
/// No range check.
pub fn region2_metastable(p : Double, t : Double) -> State {
  let pi = p
  let tau = 540.0 / t
  gibbs_state(
    Region2,
    p,
    t,
    pi,
    tau,
    gibbs2_ideal(pi, tau, r2_meta_n0_12[0], r2_meta_n0_12[1]),
    gibbs_residual(pi, tau, 0.5, r2m_i, r2m_j, r2m_n),
  )
}

// ---------------------------------------------------------------------------
// Region 5, Eqs. (32) to (34)

///|
/// Region 5 properties at `p` (MPa) and `t` (K) from the basic equation,
/// Eq. (32). No range check; see `props_pt`.
pub fn region5(p : Double, t : Double) -> State {
  let pi = p
  let tau = 1000.0 / t
  let mut g = @math.ln(pi)
  let mut g_t = 0.0
  let mut g_tt = 0.0
  for k in 0..<r5_n0.length() {
    let n = r5_n0[k]
    let j = r5_j0[k]
    let fj = j.to_double()
    g = g + n * powi(tau, j)
    g_t = g_t + n * fj * powi(tau, j - 1)
    g_tt = g_tt + n * fj * (fj - 1.0) * powi(tau, j - 2)
  }
  let ideal = {
    g,
    g_p: 1.0 / pi,
    g_pp: -1.0 / (pi * pi),
    g_t,
    g_tt,
    g_pt: 0.0,
  }
  gibbs_state(
    Region5,
    p,
    t,
    pi,
    tau,
    ideal,
    gibbs_residual(pi, tau, 0.0, r5_i, r5_j, r5_n),
  )
}

// ---------------------------------------------------------------------------
// Region 3, Eq. (28)

///|
/// Region 3 properties at density `rho` (kg/m3) and temperature `t` (K) from
/// the basic equation, Eq. (28), a Helmholtz free energy in (rho, T). No range
/// check.
pub fn region3(rho : Double, t : Double) -> State {
  let delta = rho / rho_crit
  let tau = t_crit / t
  let n1 = r3_n1[0]
  let mut f = n1 * @math.ln(delta)
  let mut f_d = n1 / delta
  let mut f_dd = -n1 / (delta * delta)
  let mut f_t = 0.0
  let mut f_tt = 0.0
  let mut f_dt = 0.0
  for k in 0..<r3_n.length() {
    let n = r3_n[k]
    let i = r3_i[k]
    let j = r3_j[k]
    let fi = i.to_double()
    let fj = j.to_double()
    let di = powi(delta, i)
    let di1 = powi(delta, i - 1)
    let tj = powi(tau, j)
    let tj1 = powi(tau, j - 1)
    f = f + n * di * tj
    f_d = f_d + n * fi * di1 * tj
    f_dd = f_dd + n * fi * (fi - 1.0) * powi(delta, i - 2) * tj
    f_t = f_t + n * di * fj * tj1
    f_tt = f_tt + n * di * fj * (fj - 1.0) * powi(tau, j - 2)
    f_dt = f_dt + n * fi * di1 * fj * tj1
  }
  let rt = r_water * t
  // Table 31.
  let p = rho * rt * delta * f_d * 1.0e-3
  let u = rt * tau * f_t
  let s = r_water * (tau * f_t - f)
  let h = rt * (tau * f_t + delta * f_d)
  let cv = -r_water * tau * tau * f_tt
  let a = delta * f_d - delta * tau * f_dt
  let b = 2.0 * delta * f_d + delta * delta * f_dd
  let cp = r_water * (-tau * tau * f_tt + a * a / b)
  let w2 = rt * 1000.0 * (b - a * a / (tau * tau * f_tt))
  // dp/drho = RT (2 delta phi_delta + delta^2 phi_deltadelta), MPa m3/kg.
  {
    region: Region3,
    p,
    t,
    rho,
    v: 1.0 / rho,
    h,
    u,
    s,
    cp,
    cv,
    w: w2.sqrt(),
    kappa_t: 1.0 / (rho * rt * b * 1.0e-3),
    quality: None,
  }
}

// ---------------------------------------------------------------------------
// Region 4: the saturation line, Eqs. (29) to (31)

///|
/// Saturation pressure (MPa) at temperature `t` (K), Eq. (30). No range check;
/// see `saturation_pressure`.
pub fn psat(t : Double) -> Double {
  let theta = t + r4_n[8] / (t - r4_n[9])
  let a = theta * theta + r4_n[0] * theta + r4_n[1]
  let b = r4_n[2] * theta * theta + r4_n[3] * theta + r4_n[4]
  let c = r4_n[5] * theta * theta + r4_n[6] * theta + r4_n[7]
  let x = 2.0 * c / (-b + (b * b - 4.0 * a * c).sqrt())
  let x2 = x * x
  x2 * x2
}

///|
/// Saturation temperature (K) at pressure `p` (MPa), Eq. (31). No range check;
/// see `saturation_temperature`.
pub fn tsat(p : Double) -> Double {
  let beta = p.sqrt().sqrt()
  let e = beta * beta + r4_n[2] * beta + r4_n[5]
  let f = r4_n[0] * beta * beta + r4_n[3] * beta + r4_n[6]
  let g = r4_n[1] * beta * beta + r4_n[4] * beta + r4_n[7]
  let d = 2.0 * g / (-f - (f * f - 4.0 * e * g).sqrt())
  let n9 = r4_n[8]
  let n10 = r4_n[9]
  (n10 + d - ((n10 + d) * (n10 + d) - 4.0 * (n9 + n10 * d)).sqrt()) / 2.0
}

///|
/// Saturation pressure (MPa) at `t` (K), valid for 273.15 K <= T <= 647.096 K.
pub fn saturation_pressure(t : Double) -> Double raise If97Error {
  if !(t >= 273.15 && t <= t_crit) {
    raise OutOfRange(
      "saturation_pressure: T = \{t} K is outside 273.15..647.096 K",
    )
  }
  psat(t)
}

///|
/// Saturation temperature (K) at `p` (MPa), valid for 611.213 Pa <= p <=
/// 22.064 MPa, the saturation pressures at 273.15 K and at the critical point.
pub fn saturation_temperature(p : Double) -> Double raise If97Error {
  if !(p >= 611.213e-6 && p <= p_crit) {
    raise OutOfRange(
      "saturation_temperature: p = \{p} MPa is outside 0.000611213..22.064 MPa",
    )
  }
  tsat(p)
}

// ---------------------------------------------------------------------------
// Boundary between regions 2 and 3, Eqs. (5) and (6)

///|
/// Pressure (MPa) on the B23 boundary at temperature `t` (K), Eq. (5).
pub fn b23_pressure(t : Double) -> Double {
  b23_n[0] + b23_n[1] * t + b23_n[2] * t * t
}

///|
/// Temperature (K) on the B23 boundary at pressure `p` (MPa), Eq. (6).
pub fn b23_temperature(p : Double) -> Double {
  b23_n[3] + ((p - b23_n[4]) / b23_n[2]).sqrt()
}

// ---------------------------------------------------------------------------
// Region selection

///|
/// Which region of IAPWS-IF97 contains the single-phase state (p, T).
///
/// On the saturation line itself (T <= 623.15 K and p equal to the
/// saturation pressure) the state is reported as region 1, the saturated
/// liquid; use `saturated_vapor` for the other phase.
pub fn region_pt(p : Double, t : Double) -> Region raise If97Error {
  if !(p > 0.0) {
    raise OutOfRange("p = \{p} MPa must be positive")
  }
  if t >= 273.15 && t <= 623.15 {
    if p > 100.0 {
      raise OutOfRange("p = \{p} MPa is above 100 MPa")
    }
    if p >= psat(t) {
      Region1
    } else {
      Region2
    }
  } else if t > 623.15 && t <= 863.15 {
    if p > 100.0 {
      raise OutOfRange("p = \{p} MPa is above 100 MPa")
    }
    if p > b23_pressure(t) {
      Region3
    } else {
      Region2
    }
  } else if t > 863.15 && t <= 1073.15 {
    if p > 100.0 {
      raise OutOfRange("p = \{p} MPa is above 100 MPa")
    }
    Region2
  } else if t > 1073.15 && t <= 2273.15 {
    if p > 50.0 {
      raise OutOfRange(
        "p = \{p} MPa is above 50 MPa, the limit for T > 1073.15 K",
      )
    }
    Region5
  } else {
    raise OutOfRange("T = \{t} K is outside 273.15..2273.15 K")
  }
}

///|
/// Properties at pressure `p` (MPa) and temperature `t` (K), choosing the
/// region automatically. In region 3 the density is found by solving
/// Eq. (28) for p at the given T.
pub fn props_pt(p : Double, t : Double) -> State raise If97Error {
  match region_pt(p, t) {
    Region1 => region1(p, t)
    Region2 => region2(p, t)
    Region3 => region3_pt(p, t)
    Region5 => region5(p, t)
    Region4 => raise OutOfRange("unreachable")
  }
}

///|
/// Region 3 properties at pressure `p` (MPa) and temperature `t` (K), solving
/// Eq. (28) for the density. No region check: the caller makes sure (p, T)
/// is in or next to region 3 (623.15 K <= T <= 863.15 K, p up to 100 MPa).
pub fn region3_pt(p : Double, t : Double) -> State raise If97Error {
  region3(region3_density(p, t), t)
}

///|
fn region3_pressure(rho : Double, t : Double) -> Double {
  region3(rho, t).p
}

///|
/// Density in region 3 at (p, T), by bracketing a root of
/// p(rho, T) - p on the branch that contains the state and then bisecting.
///
/// Below the critical temperature the isotherm of Eq. (28) has a loop between
/// the vapor and liquid branches. A vapor-like state (p below the saturation
/// pressure) is searched upward in density from the B23 boundary, a
/// liquid-like or supercritical state downward from the highest density of
/// region 3.
fn region3_density(p : Double, t : Double) -> Double raise If97Error {
  region3_density_on(p, t, t < t_crit && p < psat(t))
}

///|
/// Density in region 3 on the vapor branch (`vapor` true) or on the liquid or
/// supercritical branch.
fn region3_density_on(
  p : Double,
  t : Double,
  vapor : Bool,
) -> Double raise If97Error {
  let mut lo = 0.0
  let mut hi = 0.0
  if vapor {
    // Start a little below the region 2 density on the B23 line, so the
    // first bracket is below the root even where Eqs. (15) and (28) differ.
    let mut rho = region2(b23_pressure(t), t).rho * 0.98
    let step = 2.0
    let mut prev = region3_pressure(rho, t)
    if prev >= p {
      raise NoConvergence("region 3: start density too high at p = \{p} MPa")
    }
    while prev < p {
      let next = region3_pressure(rho + step, t)
      if next <= prev {
        raise NoConvergence(
          "region 3: no vapor root at p = \{p} MPa, T = \{t} K",
        )
      }
      lo = rho
      rho = rho + step
      hi = rho
      prev = next
    }
  } else {
    // Region 3 is densest at 623.15 K, 100 MPa (region 1 side).
    let mut rho = region1(100.0, 623.15).rho * 1.01
    let step = 2.0
    let mut prev = region3_pressure(rho, t)
    if prev < p {
      raise NoConvergence("region 3: start density too low at p = \{p} MPa")
    }
    while prev > p {
      let next = region3_pressure(rho - step, t)
      if next >= prev || rho - step <= 0.0 {
        raise NoConvergence(
          "region 3: no liquid root at p = \{p} MPa, T = \{t} K",
        )
      }
      rho = rho - step
      prev = next
    }
    lo = rho
    hi = rho + step
  }
  // Bisection to the last bit.
  for _ in 0..<200 {
    let mid = 0.5 * (lo + hi)
    if mid <= lo || mid >= hi {
      break
    }
    let pm = region3_pressure(mid, t)
    // Both branches are increasing in density.
    if pm < p {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

// ---------------------------------------------------------------------------
// Saturated states

///|
fn check_saturation_t(t : Double) -> Unit raise If97Error {
  if !(t >= 273.15 && t < t_crit) {
    raise OutOfRange("saturation: T = \{t} K is outside 273.15..647.096 K")
  }
}

///|
/// Saturated liquid at temperature `t` (K), 273.15 K <= T < 647.096 K: region 1
/// at the saturation pressure of Eq. (30) up to 623.15 K, region 3 above.
pub fn saturated_liquid(t : Double) -> State raise If97Error {
  check_saturation_t(t)
  let p = psat(t)
  if t <= 623.15 {
    region1(p, t)
  } else {
    region3(region3_density_on(p, t, false), t)
  }
}

///|
/// Saturated vapor at temperature `t` (K), 273.15 K <= T < 647.096 K: region 2
/// at the saturation pressure of Eq. (30) up to 623.15 K, region 3 above.
pub fn saturated_vapor(t : Double) -> State raise If97Error {
  check_saturation_t(t)
  let p = psat(t)
  if t <= 623.15 {
    region2(p, t)
  } else {
    region3(region3_density_on(p, t, true), t)
  }
}

///|
/// Saturated liquid at pressure `p` (MPa), from the saturation temperature of
/// Eq. (31).
pub fn saturated_liquid_p(p : Double) -> State raise If97Error {
  saturated_liquid(saturation_temperature(p))
}

///|
/// Saturated vapor at pressure `p` (MPa), from the saturation temperature of
/// Eq. (31).
pub fn saturated_vapor_p(p : Double) -> State raise If97Error {
  saturated_vapor(saturation_temperature(p))
}
