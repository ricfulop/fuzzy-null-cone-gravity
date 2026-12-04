import Init

def scale : Nat := 1000000000000000
-- Columns: nearest 1e-15 gain, nearest 1e-15 Re Z threshold.
def gainRows : List (Nat × Nat) := [
  (1000002535713613, 1267855199),
  (1000002538464528, 1269230653),
  (1001142998433713, 571172792053),
  (1001174551657905, 586931138481),
  (1000017593157453, 8796501348),
  (1000020884453937, 10442117930),
  (1000006326600092, 3163290040),
  (1000006327644101, 3163812041),
  (1004991141835849, 2489358547130),
  (1005318844075952, 2652368271342),
  (1000125094857246, 62543516687),
  (1000161899053837, 80942974623),
  (1000002265691156, 1132844295),
  (1000002268869006, 1134433216),
  (1000967519960679, 483526069778),
  (1000991403726878, 495456264845),
  (1000014101986392, 7050943480),
  (1000016610742383, 8305302213),
  (1000002527285999, 1263641403),
  (1000002530050483, 1265023641),
  (1001137340455246, 568347025590),
  (1001168634782317, 583976163730),
  (1000017477665235, 8738756251),
  (1000020742457006, 10371120942),
  (1000001998212992, 999105498),
  (1000002001784877, 1000891437),
  (1000805479919418, 402577825532),
  (1000822984962936, 411323225054),
  (1000011057324681, 5528631774),
  (1000012918802789, 6459359671)]
def encloses (x : Nat × Nat) : Bool :=
  let (g, d) := x
  let target := (g - scale) * scale
  decide ((d - 1) * (g + scale) ≤ target ∧ target ≤ (d + 1) * (g + scale))
theorem every_damping_inversion : gainRows.all encloses = true := by decide

def mirrorTol : Nat := 100000
def minWitness : Nat := 999105498
def maxBand : Nat := 2652368271342
def weakScan : Nat := 3000000000000
theorem mirror_separated : mirrorTol + 1 < minWitness := by decide
theorem weak_above_peak : maxBand + 1 < weakScan := by decide

-- Conservative ceiling for the larger first-echo reference proxy in millionths.
def proxyCeiling : Nat := 970496
theorem weak_above_proxy : proxyCeiling * 1003 < 997 * 1000000 := by decide

#print axioms every_damping_inversion
#print axioms mirror_separated
#print axioms weak_above_peak
#print axioms weak_above_proxy
