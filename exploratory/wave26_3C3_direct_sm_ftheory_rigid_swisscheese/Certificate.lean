import Init

set_option maxRecDepth 4096
set_option maxHeartbeats 1000000

namespace W26

theorem f11Necessary (k : Int) (h : 8*k ∣ 5*k*k-180) : k ∣ 180 := by
  have dividesNumerator := Int.dvd_trans (Int.dvd_mul_left 8 k) h
  have dividesLeading := Int.dvd_mul_left (5*k) k
  have difference := Int.dvd_sub dividesLeading dividesNumerator
  simpa only [Int.sub_sub_self] using difference

def onePointCube : Int := 56
def twoPointCube : Int := 48
def threePointCube : Int := 40
def lineBlowupCube : Int := 46

theorem f11OnePoint : ¬ (8*onePointCube ∣ 5*onePointCube*onePointCube-180) := by decide

theorem f11TwoPoints : ¬ (8*twoPointCube ∣ 5*twoPointCube*twoPointCube-180) := by decide

theorem f11ThreePoints : ¬ (8*threePointCube ∣ 5*threePointCube*threePointCube-180) := by decide

theorem f11LineBlowup : ¬ (8*lineBlowupCube ∣ 5*lineBlowupCube*lineBlowupCube-180) := by decide

def visibleIndexData : List (Int × Int) :=
  [(-2,0), (-2,0), (-2,0), (-2,0), (-2,0), (-2,0), (-2,0), (-2,0), (-2,0)]

theorem exceptionalIndexAndDisjointness :
    (visibleIndexData.all fun (kD2, wD) => -kD2 == 2 && wD == 0) = true := by decide

def row31 : List (Int × Int × Int × Int) :=
  [(1,3,7,3),(3,1,5,1),(1,2,5,3),(2,1,5,2),(3,1,5,2)]

def row32 : List (Int × Int × Int × Int) :=
  [(1,3,7,4),(3,1,5,4),(1,2,5,4),(2,1,5,4),(3,1,5,3)]

def coeffs (top32 : Bool) (K W U S V : Int) : List Int :=
  if top32 then
    [3*K-S-V-W,2*K-V-W,K+S-V-W-U,2*K-S,K,S-U,K+V-S,V-U,S+V-K-2*U]
  else
    [3*K-S-V-W,2*K-V-W-U,K+S-V-W-2*U,2*K-S,K,S-U,K+V-S,V,S+V-K-U]

def nefOnPointBlowup (top32 : Bool) (row : Int × Int × Int × Int) (s v : Int) : Bool :=
  let (w, u, sH, vH) := row
  let lineE := coeffs top32 2 0 0 s v
  let lineThroughPoint := coeffs top32 2 w u (sH-s) (vH-v)
  (lineE ++ lineThroughPoint).all fun d => decide (0 ≤ d)

def pointLifts (top32 : Bool) (rows : List (Int × Int × Int × Int)) :
    List ((Int × Int × Int × Int) × Int × Int) :=
  rows.flatMap fun row => (List.range 5).flatMap fun s => (List.range 5).filterMap fun v =>
    if nefOnPointBlowup top32 row (Int.ofNat s) (Int.ofNat v) then
      some (row,Int.ofNat s,Int.ofNat v) else none

theorem uniqueLift31 : pointLifts false row31 = [((2,1,5,2),2,1)] := by decide

theorem uniqueLift32 : pointLifts true row32 = [((2,1,5,4),2,3)] := by decide

theorem joiningWallVeto :
    ((row31 ++ row32).all fun (w,u,_,_) => decide (-(w+u) < 0)) = true := by decide

theorem lineBlowupWallVeto :
    ((row31 ++ row32).all fun (w,u,_,_) => decide (2-(w+u) < 0)) = true := by decide

def matterParityEuler : Int := 846
def fluxNormNumerator : Int := 1979
def fluxNormDenominator : Int := 790
def tadpoleNumerator : Int := 13429
def tadpoleDenominator : Int := 395
def hrrChi : Int := 2

theorem tadpoleFormula :
    (matterParityEuler * fluxNormDenominator - 12 * fluxNormNumerator) * tadpoleDenominator
      = 24 * fluxNormDenominator * tadpoleNumerator := by decide

theorem nonintegralTadpole : tadpoleNumerator % tadpoleDenominator ≠ 0 := by decide

def wuNumerator : Int := -74258

theorem wuDifference :
    (12*fluxNormNumerator - (matterParityEuler+720*hrrChi)*fluxNormDenominator) * tadpoleDenominator
      = 12*fluxNormDenominator*wuNumerator := by decide

-- HRR: c2^2=(chi+720 chi_O)/3. Thus x^2-x c2=G4^2-c2^2/4.
theorem wuFailure :
    (12*fluxNormNumerator - (matterParityEuler+720*hrrChi)*fluxNormDenominator)
    % (24*fluxNormDenominator) ≠ 0 := by decide

def shiftOrder : Int := 9480
def productDisc : Int := 8190720

theorem saturationVeto : productDisc % (shiftOrder*shiftOrder) ≠ 0 := by decide

end W26
