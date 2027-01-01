import Init
set_option autoImplicit false
set_option maxHeartbeats 4000000
open Lean.Grind
namespace Half

/- Selected algebraic implications. The geometric, analytical and Lie
  theoretical reductions to these systems are outside this certificate. -/

variable {R : Type} [Field R] [IsCharP R 0] [NoNatZeroDivisors R]

/- HA17. In the alternating case the cyclic system determines the
   entire symmetric tensor, not just its values on a single line. -/
theorem alternating (a b c f g h : R)
    (ab : a+b= -f-g) (bc : b+c=g+h) (ca : c+a=f-h) :
    a= -g-h ∧ b= -f+h ∧ c=f+g := by grind

/- HA19. a is the active rotation coefficient, u and v the two
   magnetic coefficients, after removing the constant fifth rate.
   The k=0 rows can have either sign of the common frequency. -/
theorem rates (a u v : R)
    (k1 : (4*(a-v)+6*u)^2=(2*(a+v))^2)
    (k2 : (4*(a-v)-6*u)^2=(2*(a+v))^2)
    (ein : 4*a^2=3*(6*u^2+4*v^2)) :
    a=0 ∧ u=0 ∧ v=0 := by
  have z : u*(a-v)=0 := by grind
  rcases Field.of_mul_eq_zero z with h | h
  · have r : (a-3*v)*(3*a-v)=0 := by grind
    rcases Field.of_mul_eq_zero r with r' | r'
    · have r2 : v^2=0 := by grind
      have := Field.of_pow_eq_zero v 2 r2
      grind
    · have r2 : v^2=0 := by grind
      have := Field.of_pow_eq_zero v 2 r2
      grind
  · have r2 : v^2=0 := by grind
    have u2 : u^2=0 := by grind
    have := Field.of_pow_eq_zero v 2 r2
    have := Field.of_pow_eq_zero u 2 u2
    grind

/- Without the Einstein relation there really is a positive rotation. -/
theorem signControl :
    (4*((3:Int)-1)+6*0)^2=(2*((3:Int)+1))^2 ∧
    (4*((3:Int)-1)-6*0)^2=(2*((3:Int)+1))^2 ∧
    4*(3:Int)^2≠3*(6*0^2+4*1^2) := by decide

/- HA18-19. Independent check of the signs for the isotropy lift
   and time pairing, with scalar denominators cleared. -/
omit [NoNatZeroDivisors R] in
theorem pairing (tilt ellZ ellH k : R)
    (weight : 1+tilt= -5) (kill : ellH+tilt*ellZ=0) :
    k*(10*ellZ-4*ellZ-ellH)=0 := by grind

/- HA24. Complete supports with both sides nonempty and size <= 16,
   expressed by their common-neighbor restriction. Values >= 3
   leave the unique rectangular size. -/
theorem rectangles (a b : Nat)
    (s : a ≥ 1 ∧ b ≥ 1) (cap : a = 1 ∨ b = 1 ∨ (a ≤ 2 ∧ b ≤ 2))
    (high : a + b ≤ a*b) : a=2 ∧ b=2 := by
  rcases cap with h | h | h
  · subst a
    simp at high <;> omega
  · subst b
    simp at high <;> omega
  · obtain a1 | a2 : a = 1 ∨ a = 2 := by omega
    · subst a
      simp at high <;> omega
    · subst a
      omega

/- Coefficient test for mass variations. The u and v terms
   account for first derivatives at an interior maximum. -/
omit [NoNatZeroDivisors R] [IsCharP R 0] in
theorem bothDirections (p q r s u v t d : R) :
    let gain := fun x => 4*(x*u+x^2*d)
                     -((p+x)^2+(q-x)^2-p^2-q^2)
                     -((r+x)^2+(s-x)^2-r^2-s^2)+x*v
    gain t+gain (-t)=8*t^2*(d-1) := by grind

omit [NoNatZeroDivisors R] in
theorem normEquation (a b e : R)
    (h : a+b+e=1) (stress : 2*a=6*b+3*e) :
    8*a=3*(1+a+b) := by grind

#print axioms rectangles
#print axioms bothDirections
#print axioms normEquation
#print axioms alternating
#print axioms rates
#print axioms signControl
#print axioms pairing
end Half
