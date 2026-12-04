///|
/// True when `x` rounds to `reference` at nine significant digits.
fn agrees9(x : Double, reference : Double) -> Bool {
  let mag = @math.floor(@math.log10(reference.abs()))
  let half_unit = 0.5 * @math.pow(10.0, mag - 8.0)
  (x - reference).abs() <= half_unit * (1.0 + 1.0e-6)
}

///|
fn check9(what : String, x : Double, reference : Double) -> Unit raise {
  if !agrees9(x, reference) {
    fail("\{what}: got \{x}, IAPWS table gives \{reference}")
  }
}

///|
test "Table 4 of IAPWS R15-11: lambda0 * lambda1" {
  for k in 0..<4 {
    let t = thcond_table4[3 * k]
    let rho = thcond_table4[3 * k + 1]
    let got = lambda0(t / 647.096) * lambda1(t / 647.096, rho / 322.0)
    check9("Table 4 T = \{t} rho = \{rho}", got, thcond_table4[3 * k + 2])
  }
}

///|
/// Compare every printed row of Tables 7 to 9 for one column.
fn check_column(
  name : String,
  s : @if97.State,
  table : FixedArray[Double],
  col : Int32,
  has_rho : Bool,
) -> Unit raise {
  let c = conductivity_terms(s)
  let dr = s.rho / 322.0
  let rows : Array[(String, Double)] = [
    ("lambda", c.lambda0 * c.lambda1 + c.lambda2),
    ("lambda0", c.lambda0),
    ("lambda1", c.lambda1),
    ("lambda2", c.lambda2),
  ]
  if has_rho {
    rows.push(("rho", s.rho))
  }
  rows.push(("drho/dp at T", s.rho * s.kappa_t))
  rows.push(("drho/dp at TR", zeta_tr(dr) * 322.0 / 22.064))
  rows.push(("xi", c.xi))
  rows.push(("cp", s.cp))
  rows.push(("cv", s.cv))
  rows.push(("Z", c.z))
  rows.push(("mu", c.mu))
  for r in 0..<rows.length() {
    let (label, x) = rows[r]
    check9("\{name} column \{col + 1} \{label}", x, table[2 * r + col])
  }
}

///|
test "Table 7 of IAPWS R15-11: region 1" {
  check_column("Table 7", @if97.region1(20.0, 620.0), thcond_table7, 0, true)
  check_column("Table 7", @if97.region1(50.0, 620.0), thcond_table7, 1, true)
}

///|
test "Table 8 of IAPWS R15-11: region 2" {
  check_column("Table 8", @if97.region2(0.3, 650.0), thcond_table8, 0, true)
  check_column("Table 8", @if97.region2(50.0, 800.0), thcond_table8, 1, true)
}

///|
test "Table 9 of IAPWS R15-11: region 3" {
  check_column("Table 9", @if97.region3(222.0, 647.35), thcond_table9, 0, false)
  check_column("Table 9", @if97.region3(322.0, 647.35), thcond_table9, 1, false)
}

///|
test "public functions agree with the tables" {
  // Table 7 column 1 through props_pt, in W/(m K).
  let l = thermal_conductivity_pt(20.0, 620.0)
  check9("thermal_conductivity_pt(20, 620)", l * 1.0e3, thcond_table7[0])
  let l3 = thermal_conductivity(@if97.region3(322.0, 647.35))
  check9(
    "thermal_conductivity(region3(322, 647.35))",
    l3 * 1.0e3,
    thcond_table9[1],
  )
}
