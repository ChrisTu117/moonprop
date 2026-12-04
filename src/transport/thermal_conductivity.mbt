// Thermal conductivity of water and steam, IAPWS R15-11, in the form the
// release recommends for industrial use (Section 3): cp, cv and
// (d rho / d p)_T from IAPWS-IF97, viscosity from the industrial form of
// IAPWS R12-08, and zeta(T_R, rho) from Eq. (25).

///|
/// Dilute-gas term, Eq. (16), reduced (lambda* = 1e-3 W/(m K)).
fn lambda0(tr : Double) -> Double {
  let mut sum = 0.0
  for k in 0..<5 {
    sum = sum + thcond_l0[k] / @math.pow(tr, k.to_double())
  }
  tr.sqrt() / sum
}

///|
/// Finite-density factor, Eq. (17).
fn lambda1(tr : Double, dr : Double) -> Double {
  let a = 1.0 / tr - 1.0
  let b = dr - 1.0
  let mut sum = 0.0
  let mut ai = 1.0
  for i in 0..<5 {
    let mut inner = 0.0
    let mut bj = 1.0
    for j in 0..<6 {
      inner = inner + thcond_l1[6 * i + j] * bj
      bj = bj * b
    }
    sum = sum + ai * inner
    ai = ai * a
  }
  @math.exp(dr * sum)
}

///|
/// Reduced (d rho / d p)_T at T_R = 1.5, Eqs. (25) and (26).
fn zeta_tr(dr : Double) -> Double {
  let j = if dr <= 0.310559006 {
    0
  } else if dr <= 0.776397516 {
    1
  } else if dr <= 1.242236025 {
    2
  } else if dr <= 1.863354037 {
    3
  } else {
    4
  }
  let mut sum = 0.0
  let mut di = 1.0
  for i in 0..<6 {
    sum = sum + thcond_a[5 * i + j] * di
    di = di * dr
  }
  1.0 / sum
}

///|
/// The terms of Eq. (15), lambda = lambda0 * lambda1 + lambda2 (reduced,
/// lambda* = 1e-3 W/(m K)), and the intermediate values printed in Tables 7
/// to 9 of IAPWS R15-11.
pub(all) struct Conductivity {
  /// Dilute-gas term, Eq. (16).
  lambda0 : Double
  /// Finite-density factor, Eq. (17).
  lambda1 : Double
  /// Critical enhancement, Eq. (18).
  lambda2 : Double
  /// Correlation length, nm.
  xi : Double
  /// Z(y), Eq. (19).
  z : Double
  /// Viscosity, uPa s.
  mu : Double
}

///|
/// Clip at 1e13 as footnote 2 of the release prescribes for IF97 values of
/// zeta and cp that are negative or very large near the critical point.
fn clip(x : Double) -> Double {
  if x < 0.0 || x > 1.0e13 {
    1.0e13
  } else {
    x
  }
}

///|
/// Terms of the thermal conductivity of a single-phase state, with the
/// critical enhancement when `critical` is true. Used by
/// `thermal_conductivity`; useful to see how large the enhancement is.
pub fn conductivity_terms(
  s : @if97.State,
  critical~ : Bool = true,
) -> Conductivity {
  let tr = s.t / 647.096
  let dr = s.rho / 322.0
  let mu = viscosity(s.rho, s.t) * 1.0e6
  let l0 = lambda0(tr)
  let l1 = lambda1(tr, dr)
  if !critical {
    return { lambda0: l0, lambda1: l1, lambda2: 0.0, xi: 0.0, z: 0.0, mu, }
  }
  // Reduced cp (R = 0.46151805 kJ/(kg K), Eq. (6)) and kappa = cp/cv.
  let cp = clip(s.cp / 0.46151805)
  let kappa = s.cp / s.cv
  // zeta = (d rho / d p)_T reduced with rho* = 322, p* = 22.064, Eq. (24).
  let zeta = clip(s.rho * s.kappa_t * 22.064 / 322.0)
  // Eq. (23); negative values are set to zero.
  let dchi = dr * (zeta - zeta_tr(dr) * 1.5 / tr)
  let xi = if dchi > 0.0 {
    0.13 * @math.pow(dchi / 0.06, 0.630 / 1.239)
  } else {
    0.0
  }
  // Eq. (20) with q_D^-1 = 0.40 nm.
  let y = xi / 0.40
  // Eqs. (19), (21).
  let z = if y < 1.2e-7 {
    0.0
  } else {
    let ik = 1.0 / kappa
    2.0 /
    (@math.PI * y) *
    (
      (1.0 - ik) * @math.atan(y) +
      ik * y -
      (1.0 - @math.exp(-1.0 / (1.0 / y + y * y / (3.0 * dr * dr))))
    )
  }
  // Eq. (18) with Lambda = 177.8514.
  let l2 = 177.8514 * dr * cp * tr / mu * z
  { lambda0: l0, lambda1: l1, lambda2: l2, xi, z, mu, }
}

///|
/// Thermal conductivity (W/(m K)) of a single-phase state from
/// `@if97`, in the industrial form of IAPWS R15-11. In region 5 the
/// critical enhancement is zero (Section 3.4, footnote 3). Two-phase
/// states (`Region4`) raise `OutOfRange`.
pub fn thermal_conductivity(s : @if97.State) -> Double raise @if97.If97Error {
  if s.region == @if97.Region4 {
    raise @if97.OutOfRange(
      "thermal conductivity is not defined for a two-phase mixture",
    )
  }
  let c = conductivity_terms(s, critical=s.region != @if97.Region5)
  (c.lambda0 * c.lambda1 + c.lambda2) * 1.0e-3
}

///|
/// Thermal conductivity (W/(m K)) at pressure `p` (MPa) and temperature
/// `t` (K). Range of Eq. (27) of IAPWS R15-11: the IF97 range up to
/// 1073.15 K, and p <= 50 MPa up to 1173.15 K.
pub fn thermal_conductivity_pt(
  p : Double,
  t : Double,
) -> Double raise @if97.If97Error {
  if t > 1173.15 {
    raise @if97.OutOfRange(
      "T = \{t} K is above 1173.15 K, the upper limit of the thermal-conductivity correlation",
    )
  }
  thermal_conductivity(@if97.props_pt(p, t))
}
