import Init

def tails : List (Int × Int × Int × Int) :=
  [-1, 0, 1].flatMap fun b =>
  [-1, 0, 1].flatMap fun c =>
  [-1, 0, 1].flatMap fun d =>
  [-1, 0, 1].map fun e => (b, c, d, e)

def rootTail (v : Int × Int × Int × Int) : Bool :=
  let (b, c, d, e) := v
  decide (b*b + c*c + d*d + e*e = 2 ∧ (b+c+d+e) % 2 = 0)

def rootInvariants (v : Int × Int × Int × Int) : Bool :=
  let (b, c, d, e) := v
  let a := -(b+c+d+e) / 2
  let c₁ := -a
  let self := a*a - c₁*c₁ - b*b - c*c - d*d - e*e
  let degree := 3*a + c₁+b+c+d+e
  decide (self = -2 ∧ degree = 0 ∧ a+c₁ = 0 ∧ 2*a+b+c+d+e = 0 ∧
    1 + (self + degree) / 2 = 0 ∧ (1-1+2*a) % 2 = 0)

theorem rootChecks :
    (tails.filter rootTail).length = 24 ∧
    (tails.filter rootTail).all rootInvariants = true := by decide

def extDims (sourceDual target : Nat × Nat × Nat) : List Nat :=
  let (s₀, s₁, s₂) := sourceDual
  let (t₀, t₁, t₂) := target
  [8*s₂, 8*(s₁+t₀), 8*(s₀+t₁), 8*t₂]

theorem extChecks :
    extDims (0, 0, 0) (0, 0, 0) = [0, 0, 0, 0] ∧
    extDims (1, 0, 0) (1, 0, 0) = [0, 8, 8, 0] ∧
    (0 : Nat) + 0 = 0 := by decide

def boundFraction (e z p factor : Nat) : Nat × Nat :=
  (729*9^3*z*e*1000000^3, 8^3*32*1000000*(2*p)^3*4^2*factor^3)

def ltFrac (x y : Nat × Nat) : Prop := x.1*y.2 < y.1*x.2

def inSourceConvention (b : Nat × Nat) : Nat × Nat := (8^3*b.1, b.2)

instance (x y : Nat × Nat) : Decidable (ltFrac x y) :=
  inferInstanceAs (Decidable (x.1*y.2 < y.1*x.2))

theorem controlChecks :
    ltFrac (85962, 10000000) (boundFraction 56 1202056 3141593 4) ∧
    ltFrac (boundFraction 56 1202057 3141592 4) (85963, 10000000) ∧
    ltFrac (44012, 10000) (inSourceConvention (boundFraction 56 1202056 3141593 4)) ∧
    ltFrac (inSourceConvention (boundFraction 56 1202057 3141592 4)) (44014, 10000) ∧
    ltFrac (1, 1000) (boundFraction 56 1202056 3141593 4) ∧
    ltFrac (boundFraction 56 1202057 3141592 4) (100, 1) := by decide

#print axioms rootChecks
#print axioms extChecks
#print axioms controlChecks
