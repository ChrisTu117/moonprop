// Viscosity of water and steam, IAPWS R12-08, in the form the release
// recommends for industrial use (Section 3): Eq. (10) with the critical
// enhancement mu2 set to 1, and densities from IAPWS-IF97.

///|
/// Viscosity (Pa s) at density `rho` (kg/m3) and temperature `t` (K),
/// Eq. (10) of IAPWS R12-08 with mu2 = 1: the product of the dilute-gas
/// term, Eq. (11), and the finite-density term, Eq. (12). No range check.
///
/// Leaving out mu2 changes the result by more than 2 % only within
/// 645.91 K < T < 650.77 K and 245.8 < rho < 405.3 kg/m3, Eq. (13).
pub fn viscosity(rho : Double, t : Double) -> Double {
  let tr = t / 647.096
  let dr = rho / 322.0
  // Eq. (11)
  let mut s0 = 0.0
  for i in 0..<4 {
    s0 = s0 + visc_h0[i] / @math.pow(tr, i.to_double())
  }
  let mu0 = 100.0 * tr.sqrt() / s0
  // Eq. (12)
  let a = 1.0 / tr - 1.0
  let b = dr - 1.0
  let mut sum = 0.0
  let mut ai = 1.0
  for i in 0..<6 {
    let mut inner = 0.0
    let mut bj = 1.0
    for j in 0..<7 {
      inner = inner + visc_h1[7 * i + j] * bj
      bj = bj * b
    }
    sum = sum + ai * inner
    ai = ai * a
  }
  let mu1 = @math.exp(dr * sum)
  // mu* = 1e-6 Pa s, Eq. (4)
  mu0 * mu1 * 1.0e-6
}

///|
/// Viscosity (Pa s) at pressure `p` (MPa) and temperature `t` (K), with
/// the density from `@if97.props_pt`. Valid over the IF97 range up to
/// 1073.15 K and in region 5 up to 1173.15 K, the upper limit of
/// IAPWS R12-08; higher temperatures raise `OutOfRange`.
pub fn viscosity_pt(p : Double, t : Double) -> Double raise @if97.If97Error {
  if t > 1173.15 {
    raise @if97.OutOfRange(
      "T = \{t} K is above 1173.15 K, the upper limit of the viscosity correlation",
    )
  }
  viscosity(@if97.props_pt(p, t).rho, t)
}
