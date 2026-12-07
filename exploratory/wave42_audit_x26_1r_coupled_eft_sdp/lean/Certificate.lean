namespace Wave42

structure Ratio where
  n : Int
  d : Int

def q (n d : Int) : Ratio := ⟨n,d⟩
def add (a b : Ratio) : Ratio := q (a.n*b.d+b.n*a.d) (a.d*b.d)
def sc (n d : Int) (a : Ratio) : Ratio := q (n*a.n) (d*a.d)
abbrev eqv (a b : Ratio) : Prop := 0 < a.d ∧ 0 < b.d ∧ a.n*b.d = b.n*a.d
instance (a b : Ratio) : Decidable (eqv a b) := instDecidableAnd
abbrev lt (a b : Ratio) : Prop := 0 < a.d ∧ 0 < b.d ∧ a.n*b.d < b.n*a.d
instance (a b : Ratio) : Decidable (lt a b) := instDecidableAnd
def mon (n : Int) (k : Nat) : Ratio := q n (Int.ofNat (k+1))
def integral (coeff : List Int) (k : Nat := 0) : Ratio :=
  match coeff with
  | [] => q 0 1
  | a :: rest => add (mon a k) (integral rest (k+1))

def phi : List Int := [0, 23, -108, 560, -2380, 5670, -7588, 5768, -2340, 395]
def betaWeight (m0 m2 : Ratio) : Ratio := sc 3 1 (add m0 (sc (-1) 1 m2))

theorem normalization : eqv (integral phi) (q 1 1) := by decide +kernel
theorem secondMoment : eqv (integral phi 2) (q 221 1980) := by decide +kernel
theorem compton : eqv (betaWeight (integral phi) (integral phi 2)) (q 1759 660) := by decide +kernel
theorem constantTrial : eqv (add (sc 1 4 (integral phi)) (sc (-1) 1 (integral phi 2))) (q 137 990) := by decide +kernel
theorem envelope : lt (q 137 990) (q 1759 7920) := by decide +kernel

def net (gamma weight : Ratio) : Ratio := add gamma (sc (-1759) 660 weight)
def gPure := q 52875176287 72072000000
def gRN := q 43597405141 64864800000

theorem pureOffset : eqv (net gPure (q 2753 10000)) (q (-5218553) 72072000000) := by decide +kernel
theorem rnOffset : eqv (net gRN (q 1261 5000)) (q (-1548803) 64864800000) := by decide +kernel
theorem rnLargeOffset : eqv (net gRN (q 7 25)) (q (-4807460459) 64864800000) := by decide +kernel
theorem pureMinimal : lt (q 0 1) (net gPure (q 2752 10000)) := by decide +kernel
theorem rnMinimal : lt (q 0 1) (net gRN (q 2521 10000)) := by decide +kernel

theorem pureC1 : eqv (add (q 3054739 200000) (q (23*2753) 10000)) (q 4321119 200000) := by decide +kernel
theorem rnC1 : eqv (add (q 1263409 20000) (q (23*1261) 5000)) (q 1379421 20000) := by decide +kernel
theorem rnFourC1 : eqv (add (q 1263409 20000) (sc 23 1 (add (q 7 25) (q 3 25)))) (q 1447409 20000) := by decide +kernel
theorem rnFiveC1 : eqv (add (q 1263409 20000) (sc 23 1 (q 12 25))) (q 1484209 20000) := by decide +kernel

theorem nativeSeam : lt (add (q 20 1) (q 60 403)) (q 21 1) := by decide +kernel
theorem angularSeam : lt (q (20*10005) 10000) (q 130 1) := by decide +kernel

theorem jacobiCoefficient : (2*9+7 : Int)^2 - 4*(9-3)*(9+7+3) = (7+2*3 : Int)^2 := by decide +kernel

end Wave42
