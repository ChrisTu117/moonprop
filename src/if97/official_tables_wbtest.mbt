// Computer-program verification tables of IAPWS R7-97(2012). The release
// prints each value to nine significant digits; a test passes only when our
// result rounds to exactly the printed digits.

///|
/// True when `x` rounds to `reference` at nine significant digits.
fn agrees9(x : Double, reference : Double) -> Bool {
  let mag = @math.floor(@math.log10(reference.abs()))
  let half_unit = 0.5 * @math.pow(10.0, mag - 8.0)
  // Allow 1e-6 of the half unit for binary rounding of the printed value.
  (x - reference).abs() <= half_unit * (1.0 + 1.0e-6)
}

///|
fn check9(what : String, x : Double, reference : Double) -> Unit raise {
  if !agrees9(x, reference) {
    fail("\{what}: got \{x}, IAPWS table gives \{reference}")
  }
}

///|
/// Check a 6 x 3 property table laid out row by row (property-major).
fn check_table(
  name : String,
  states : Array[State],
  table : FixedArray[Double],
  first : (State) -> Double,
) -> Unit raise {
  let rows : Array[(String, (State) -> Double)] = [
    ("first row", first),
    ("h", fn(s) { s.h }),
    ("u", fn(s) { s.u }),
    ("s", fn(s) { s.s }),
    ("cp", fn(s) { s.cp }),
    ("w", fn(s) { s.w }),
  ]
  for r in 0..<6 {
    let (label, get) = rows[r]
    for c in 0..<3 {
      check9(
        "\{name} \{label} column \{c + 1}",
        get(states[c]),
        table[3 * r + c],
      )
    }
  }
}

///|
test "Table 5: region 1" {
  let states = [region1(3.0, 300.0), region1(80.0, 300.0), region1(3.0, 500.0)]
  check_table("Table 5", states, table5, fn(s) { s.v })
}

///|
test "Table 15: region 2" {
  let states = [
    region2(0.0035, 300.0),
    region2(0.0035, 700.0),
    region2(30.0, 700.0),
  ]
  check_table("Table 15", states, table15, fn(s) { s.v })
}

///|
test "Table 18: metastable-vapor region" {
  let states = [
    region2_metastable(1.0, 450.0),
    region2_metastable(1.0, 440.0),
    region2_metastable(1.5, 450.0),
  ]
  check_table("Table 18", states, table18, fn(s) { s.v })
}

///|
test "Table 33: region 3" {
  let states = [
    region3(500.0, 650.0),
    region3(200.0, 650.0),
    region3(500.0, 750.0),
  ]
  check_table("Table 33", states, table33, fn(s) { s.p })
}

///|
test "Table 42: region 5" {
  let states = [
    region5(0.5, 1500.0),
    region5(30.0, 1500.0),
    region5(30.0, 2000.0),
  ]
  check_table("Table 42", states, table42, fn(s) { s.v })
}

///|
test "Table 35: saturation pressure" {
  let ts = [300.0, 500.0, 600.0]
  for k in 0..<3 {
    check9("Table 35 T = \{ts[k]}", psat(ts[k]), table35[k])
  }
}

///|
test "Table 36: saturation temperature" {
  let ps = [0.1, 1.0, 10.0]
  for k in 0..<3 {
    check9("Table 36 p = \{ps[k]}", tsat(ps[k]), table36[k])
  }
}

///|
test "Section 4: B23 check point" {
  let t = b23_check[0]
  let p = b23_check[1]
  check9("B23 p(T)", b23_pressure(t), p)
  check9("B23 T(p)", b23_temperature(p), t)
}
