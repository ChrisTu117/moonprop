// Backward equations of IAPWS-IF97: temperature from (p, h) and from (p, s)
// without iteration, Sections 5.2 and 6.3 of the release. They agree with
// the basic equations to within 25 mK (Eqs. (12), (14), Tables 23 and 28).

///|
/// sum n_i * x^I_i * y^J_i.
fn backward_sum(
  x : Double,
  y : Double,
  ci : FixedArray[Int32],
  cj : FixedArray[Int32],
  cn : FixedArray[Double],
) -> Double {
  let mut sum = 0.0
  for k in 0..<cn.length() {
    sum = sum + cn[k] * powi(x, ci[k]) * powi(y, cj[k])
  }
  sum
}

///|
/// Region 1 temperature (K) from pressure `p` (MPa) and specific enthalpy `h`
/// (kJ/kg), backward equation (11). No range check.
pub fn region1_t_ph(p : Double, h : Double) -> Double {
  backward_sum(p, h / 2500.0 + 1.0, bw1_ph_i, bw1_ph_j, bw1_ph_n)
}

///|
/// Region 1 temperature (K) from pressure `p` (MPa) and specific entropy `s`
/// (kJ/(kg K)), backward equation (13). No range check.
pub fn region1_t_ps(p : Double, s : Double) -> Double {
  backward_sum(p, s + 2.0, bw1_ps_i, bw1_ps_j, bw1_ps_n)
}

///|
/// Pressure (MPa) on the boundary between subregions 2b and 2c at enthalpy
/// `h` (kJ/kg), Eq. (20).
pub fn b2bc_pressure(h : Double) -> Double {
  b2bc_n[0] + b2bc_n[1] * h + b2bc_n[2] * h * h
}

///|
/// Enthalpy (kJ/kg) on the boundary between subregions 2b and 2c at
/// pressure `p` (MPa), Eq. (21).
pub fn b2bc_enthalpy(p : Double) -> Double {
  b2bc_n[3] + ((p - b2bc_n[4]) / b2bc_n[2]).sqrt()
}

///|
/// Saturation pressure (MPa) where the B2bc line starts, Section 6.3.
let b2bc_p_sat : Double = 6.5467

///|
/// Region 2 temperature (K) from pressure `p` (MPa) and specific enthalpy `h`
/// (kJ/kg), backward equations (22) to (24). The subregion is 2a for
/// p <= 4 MPa, otherwise 2b or 2c depending on the B2bc line, Eq. (21).
/// No range check.
pub fn region2_t_ph(p : Double, h : Double) -> Double {
  let eta = h / 2000.0
  if p <= 4.0 {
    backward_sum(p, eta - 2.1, bw2a_ph_i, bw2a_ph_j, bw2a_ph_n)
  } else if p <= b2bc_p_sat || h >= b2bc_enthalpy(p) {
    // The B2bc line starts on the saturation line at 6.54670 MPa
    // (Section 6.3); below that pressure all of region 2 above 4 MPa is 2b.
    // (Eq. (21) has no real solution below n5 = 4.5258 MPa.)
    backward_sum(p - 2.0, eta - 2.6, bw2b_ph_i, bw2b_ph_j, bw2b_ph_n)
  } else {
    backward_sum(p + 25.0, eta - 1.8, bw2c_ph_i, bw2c_ph_j, bw2c_ph_n)
  }
}

///|
/// Region 2 temperature (K) from pressure `p` (MPa) and specific entropy `s`
/// (kJ/(kg K)), backward equations (25) to (27). The subregion is 2a for
/// p <= 4 MPa, otherwise 2b for s >= 5.85 kJ/(kg K) and 2c below. No range
/// check.
pub fn region2_t_ps(p : Double, s : Double) -> Double {
  if p <= 4.0 {
    // Eq. (25) has fractional exponents of pi.
    let y = s / 2.0 - 2.0
    let mut sum = 0.0
    for k in 0..<bw2a_ps_n.length() {
      sum = sum +
        bw2a_ps_n[k] * @math.pow(p, bw2a_ps_i[k]) * powi(y, bw2a_ps_j[k])
    }
    sum
  } else if s >= 5.85 {
    backward_sum(p, 10.0 - s / 0.7853, bw2b_ps_i, bw2b_ps_j, bw2b_ps_n)
  } else {
    backward_sum(p, 2.0 - s / 2.9251, bw2c_ps_i, bw2c_ps_j, bw2c_ps_n)
  }
}
