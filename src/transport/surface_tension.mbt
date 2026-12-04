// Surface tension of water against its vapor, IAPWS R1-76(2014).

///|
/// Surface tension (N/m) of water against its saturated vapor at
/// temperature `t` (K):
///
///   sigma = B tau^mu (1 + b tau),  tau = 1 - T/Tc,
///
/// with Tc = 647.096 K, B = 235.8 mN/m, b = -0.625, mu = 1.256 (IAPWS
/// R1-76(2014)). Valid from the triple point, 273.16 K, to Tc. The release
/// also allows extrapolation into the supercooled liquid down to
/// -25 °C (248.15 K), so that is accepted too; outside 248.15 K..Tc this
/// raises `OutOfRange`.
pub fn surface_tension(t : Double) -> Double raise @if97.If97Error {
  if !(t >= 248.15 && t <= 647.096) {
    raise @if97.OutOfRange(
      "T = \{t} K is outside 248.15..647.096 K for surface tension",
    )
  }
  let tau = 1.0 - t / 647.096
  235.8e-3 * @math.pow(tau, 1.256) * (1.0 - 0.625 * tau)
}
