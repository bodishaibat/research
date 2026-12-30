import Init
set_option autoImplicit false
set_option maxHeartbeats 4000000
open Lean.Grind

namespace SupersymmetryGap

/- These are small exact certificates for selected implications, not a
   formalization of the geometric or representation-theoretic arguments.
   No 'sorry', unsafe proof, additional axiom or external tactic library.
   The ring identities involving operators are componentwise identities
   in their actions on a single test vector, with denominators cleared. -/

variable {R : Type} [CommRing R]

/- SG5, corrected (33). a = T0, b = T_[1], c = T_[2], d = T2.
   The term b+c is mandatory in the doubled mean. -/
def k1 (a b c d : R) := -a + 2*b - c + 2*d
def k2 (a b c d : R) := -a - b + 2*c + 2*d

theorem planeMean (a b c d : R) :
    k1 a b c d + k2 a b c d = -2*a + (b+c) + 4*d ∧
    k1 a b c d - k2 a b c d = 3*(b-c) := by
  unfold k1 k2
  grind

theorem oldMeanFails :
    k1 (0:Int) 1 0 0 + k2 (0:Int) 1 0 0 ≠ 0 := by decide

/- After T2 vanishes, the corrected relation gives
     2 T w = -2 J w + 3 T1 w.
   q(a) denotes squared norm. c=0 is the skew cross term. -/
theorem meanOnW (a b c j : R)
    (u : k1 a b c 0 = j) (v : k2 a b c 0 = j) :
    2*(a+b+c) = -2*j + 3*(b+c) := by
  unfold k1 at u
  unfold k2 at v
  grind

theorem polarized (x y : R) :
    (-2*x+3*y)^2 = 4*x^2 + 9*y^2 - 12*x*y := by grind

/- SG3, (26). The two frequency polynomials factor without any
   inverses. Read the factors over the reals with a nonzero scale. -/
theorem frequencies (a b : R) :
    (3*b+a)^2-4*a^2 = 3*(3*b-a)*(b+a) ∧
    (3*b+a)^2-16*a^2 = 3*(3*b+5*a)*(b-a) ∧
    (3*b+a)^2-(3*a+b)^2 = 8*(b^2-a^2) := by grind

/- SG3 and MB5. h and l are HALF the multiplicities. -/
theorem spectra (s h l : Nat) (cap : 2*h+2*l ≤ 6)
    (trace : 3*s+2*l=9+4*h) :
    (s=3 ∧ h=0 ∧ l=0) ∨
    (s=1 ∧ h=0 ∧ l=3) ∨ (s=3 ∧ h=1 ∧ l=2) ∨
    (s=5 ∧ h=2 ∧ l=1) ∨ (s=7 ∧ h=3 ∧ l=0) := by omega

theorem gap (s h l : Nat) (cap : 2*h+2*l ≤ 5)
    (trace : 3*s+2*l=9+4*h) : s=3 ∧ h=0 ∧ l=0 := by omega

/- SG8. Dimension bounds on intersections of affine quadrics
   from the independently obtained projective incidence estimates. -/
theorem incidence (k p r : Nat) (size : 11 ≤ r)
    (bounds : (k ≤ 4 ∧ p ≤ 5) ∨ (k ≤ 8 ∧ p ≤ 1) ∨
              (k ≤ 6 ∧ p ≤ 3)) :
    k+p < r-1 := by omega

/- SG8(b) and NE3. A nonvanishing torus weight, without taking ratios. -/
theorem nonzero (a b c d : Int)
    (hc : c=1 ∨ c= -1) (hd : d=1 ∨ d= -1)
    (ha : a=1 ∨ a= -1) (hb : b=1 ∨ b= -1) :
    a+b+2*c ≠ 0 ∨ a-b+2*d ≠ 0 := by omega

/- MB4. The final trace bound is an equality only if the three
   remaining eigenvalues coincide. The six-slot case cannot attain it. -/
theorem threeSquares (x y z : R) :
    3*(x^2+y^2+z^2)-(x+y+z)^2 = (x-y)^2+(x-z)^2+(y-z)^2 := by grind

theorem twoSquares (x y : R) :
    2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

/- MB7, corrected (50). Coefficients of C, i_xD, R_x C and
   y exterior i_x C. c=(1-b |y|^2/2). The last term is required. -/
theorem mixed (c t b u v w z : R) :
    c*u+c*t*v+b*(c^2*t^2*w+c*t*z)
       = c*(u+t*(v+b*z)+b*c*t^2*w) := by grind

theorem oldMixedFails :
    (1:Int)*0+1*1*0+1*(1^2*1^2*0+1*1*1) ≠
      1*(0+1*0+1*1*1^2*0) := by decide

/- MB8. Trace partition, including overlap of high and low eigenspaces. -/
theorem extrema (a b : Nat) (high : 4 ≤ a) (low : 5 ≤ b) :
    8 < a+b := by omega

/- NE1. Both dimension branches of (52), including equality. -/
theorem tilt (x y : Nat) (hx : x ≤ 4) (hy : y+ x=9) : 5 ≤ y := by omega
theorem lastPair (y : Nat) (hy : y ≤ 7)
    (bound : 9-y-2 ≤ 4) : 3 ≤ y := by omega

#print axioms planeMean
#print axioms oldMeanFails
#print axioms meanOnW
#print axioms polarized
#print axioms frequencies
#print axioms spectra
#print axioms gap
#print axioms incidence
#print axioms nonzero
#print axioms threeSquares
#print axioms twoSquares
#print axioms mixed
#print axioms oldMixedFails
#print axioms extrema
#print axioms tilt
#print axioms lastPair
end SupersymmetryGap

