// Ideal Rankine cycle: steam leaves the boiler at 10 MPa and 500 °C, expands
// isentropically in the turbine to 10 kPa, condenses to saturated liquid and
// is pumped back to 10 MPa.
//
// The program checks its thermal efficiency against the same cycle computed
// from NIST Chemistry WebBook values (IAPWS-95, a different equation of
// state), and exits with an error if they disagree by more than 0.05
// percentage points.

///|
/// Efficiency of this cycle from NIST WebBook (IAPWS-95) values:
/// 10 MPa, 773.15 K: h = 3375.12743 kJ/kg, s = 6.59947030 kJ/(kg K);
/// 10 kPa saturation: hf = 191.805945, hg = 2583.85867 kJ/kg,
/// sf = 0.649195605, sg = 8.14882019 kJ/(kg K), vf = 0.00101027115 m3/kg.
let nist_efficiency : Double = 0.401909586

///|
fn round(x : Double, digits : Int32) -> String {
  let scale = @math.pow(10.0, digits.to_double())
  let r = @math.round(x * scale) / scale
  r.to_string()
}

///|
fn main {
  let p_high = 10.0 // MPa
  let p_low = 0.01 // MPa
  let t_boiler = 773.15 // K
  try {
    // 1: turbine inlet
    let s1 = @if97.props_pt(p_high, t_boiler)
    // 2: turbine outlet, wet steam at p_low with the same entropy
    let s2 = @if97.props_ps(p_low, s1.s)
    let x2 = s2.quality.unwrap()
    let h2 = s2.h
    // 3: condenser outlet, saturated liquid
    let f = @if97.saturated_liquid_p(p_low)
    // 3 -> 4: pump, liquid treated as incompressible (w = v dp)
    let w_pump = f.v * (p_high - p_low) * 1000.0
    let h4 = f.h + w_pump
    let w_turbine = s1.h - h2
    let q_in = s1.h - h4
    let eta = (w_turbine - w_pump) / q_in
    println("Ideal Rankine cycle, 10 MPa / 500 °C -> 10 kPa (IAPWS-IF97)")
    println(
      "  turbine inlet h = \{round(s1.h, 2)} kJ/kg, s = \{round(s1.s, 4)} kJ/(kg K)",
    )
    println("  condenser Tsat = \{round(f.t - 273.15, 2)} °C")
    println(
      "  turbine exit quality x = \{round(x2, 4)}, h = \{round(h2, 2)} kJ/kg",
    )
    println(
      "  turbine work = \{round(w_turbine, 2)} kJ/kg, pump work = \{round(w_pump, 2)} kJ/kg",
    )
    println("  heat in = \{round(q_in, 2)} kJ/kg")
    println("  thermal efficiency = \{round(100.0 * eta, 2)} %")
    println(
      "  same cycle from NIST (IAPWS-95): \{round(100.0 * nist_efficiency, 2)} %",
    )
    let diff = (eta - nist_efficiency).abs()
    if diff > 0.0005 {
      println("ERROR: differs from the NIST result by \{diff}")
      panic()
    }
  } catch {
    e => {
      println("ERROR: \{e}")
      panic()
    }
  }
}
