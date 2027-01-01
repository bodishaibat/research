import Init
set_option autoImplicit false
set_option maxHeartbeats 1600000
open Lean.Grind
namespace HalfGraph

/- HA33, January 1. Arbitrary set X in a paired space. No imported
   geometry, no basis, no dimension or surjectivity of the graph.
   Rows of H are assumptions evaluated against arbitrary test vectors.
   The maps are functions with the listed adjoint and intertwining laws.
   The part of the proof using rank and triality is outside this lemma. -/

variable {V R : Type} [Field R] [IsCharP R 0] [NoNatZeroDivisors R]

theorem partialPlane (p : V → V → R) (X : V → Prop) (H T y z t : V → V)
    (sym : ∀ a b, p a b = p b a)
    (origin : V) (rightZero : ∀ a, p a origin = 0)
    (definite : ∀ a, p a a = 0 → a = origin)
    (hSym : ∀ a b, p a (H b) = p (H a) b)
    (tSk : ∀ a b, p a (t b) = -p (t a) b)
    (ySk : ∀ a b, p a (y b) = -p (y a) b)
    (zSk : ∀ a b, p a (z b) = -p (z a) b)
    (TSk : ∀ a b, p a (T b) = -p (T a) b)
    (Tiso : ∀ a b, p (T a) (T b) = p a b)
    (yzX : ∀ a, X a → X (y a) ∧ X (z a))
    (ytT : ∀ a, X a → y (T a) = T (y a) ∧ t (T a) = T (t a))
    (row1 : ∀ a, X a → ∀ b, p b (H a) =
       p b (z a) + p b (y (T a)) - p b (t (T a)))
    (row2 : ∀ a, X a → ∀ b, p b (H (T a)) =
       p b (y a) + p b (t a) - p b (z (T a))) :
    ∀ a, X a → z a = origin ∧ y a = origin := by
  have zz : ∀ a, X a → ∀ b, X b → p b (z a) = 0 := by
    intro a ha b hb
    have e : p b (H a) = p a (H b) := (hSym _ _).trans (sym _ _)
    rw [row1 a ha, row1 b hb] at e
    have eY : p b (y (T a)) = p a (y (T b)) := by
      rw [ySk, TSk, (ytT b hb).1.symm, sym (y (T b)) a ]
      grind
    have et : p b (t (T a)) = p a (t (T b)) := by
      rw [tSk, TSk, (ytT b hb).2.symm, sym (t (T b)) a ]
      grind
    have ez := zSk a b
    rw [sym (z a) b] at ez
    grind
  have z0 : ∀ a, X a → z a = origin := by
    intro a ha
    exact definite _ (zz a ha _ (yzX a ha).2)
  have yy : ∀ a, X a → ∀ b, X b → p b (y a) = 0 := by
    intro a ha b hb
    have e : p b (H (T a)) = p (T a) (H b) := (hSym _ _).trans (sym _ _)
    rw [row2 a ha, row1 b hb, (ytT b hb).1, (ytT b hb).2, Tiso, Tiso] at e
    have ez := zSk b (T a)
    rw [z0 b hb, sym origin (T a), rightZero] at ez
    rw [z0 b hb, rightZero, ez] at e
    have ey := ySk a b
    rw [sym (y a) b] at ey
    have et := tSk a b
    rw [sym (t a) b] at et
    grind
  intro a ha
  exact ⟨z0 a ha, definite _ (yy a ha _ (yzX a ha).1)⟩

theorem rankBounds (h N kp km : Nat) (large : N > 16)
    (top : N ≤ h + 2*kp) (bottom : h ≤ 8 + km) :
    kp + km > 4 := by omega

theorem bothObstructions (h N : Nat) (large : N > 16)
    (top : N ≤ h + 12) (mixed : h ≤ 8) :
    h ≥ 5 ∧ N-h > 8 := by omega

#print axioms partialPlane
#print axioms rankBounds
#print axioms bothObstructions
end HalfGraph
