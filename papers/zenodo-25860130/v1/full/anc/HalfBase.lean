import Init
set_option autoImplicit false
set_option maxHeartbeats 2000000
open Lean.Grind
namespace HalfBase
variable {R : Type} [CommRing R]

/- Two signed rank-one orbit elements, simultaneous conjugation by
 a real plane rotation with cosine a and sine d. Scalars represent
 the coefficients of the fixed quaternion i. -/
theorem shifted (a d b h r : R)
    (circle : a^2+d^2=1)
    (tilt : b = r*(a^2-d^2)) (height : h = 2*r*a*d) :
    let upper := a^2*(r*a^2)+d^2*(-r*d^2)
    let lower := a^2*(r*d^2)+d^2*(-r*a^2)
    let cross := a^2*(r*a*d)+d^2*(r*a*d)
    upper=b ∧ lower=0 ∧ 2*cross=h ∧ b^2+h^2=r^2 := by
  grind

/- Scalar numerator on a triple after clearing 4xyz,
 based directly on the six ordered Koszul products.
 x,y,z are the positive metric coefficients, not their roots.
 For c_ij^k=z f/sqrt(x y z), Γ_ij^k=(z-x+y) f/(2 sqrt(x y z)). -/
theorem contraction (x y z : R) :
    let term := fun (a b c : R) =>
      -(c-a+b)*(a-b+c) - 2*c*(-a+c-b)
    term x y z + term y z x + term z x y +
    term y x z + term z y x + term x z y =
    2*(2*x*y+2*y*z+2*z*x-x^2-y^2-z^2) := by
  grind

theorem exceptional (x z d : R) (hz : 2*x = z+d) :
    2*x*x+2*x*z+2*z*x-x^2-x^2-z^2=z*(z+2*d) := by grind

/- In the stationary submersion the gain of three on the horizontal
 contraction and the two negative time contributions leave one Ric_00.
 These equations use six times the indicated scalars. -/
theorem stationary (s b a f e : R) (trace : s=f)
    (time : a=3*e+f) (sum : s=b+3*a-2*a) : b= -3*e := by grind

#print axioms shifted
#print axioms contraction
#print axioms exceptional
#print axioms stationary
end HalfBase
