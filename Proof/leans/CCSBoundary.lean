import Lean

/-! Exact, denominator-cleared checks of the CCS formulas. Integer variables
    model the polynomial identities. This file uses Lean core only. -/
namespace CCSBoundary

def det (a b c d : Int) : Int := a*d - b*c

/-- Columns of A are the position derivatives in a tangent frame.
    Columns of B are the derivatives of the normal in the same frame.
    Thus g = AᵀA and II = -AᵀB in a regular chart. -/
theorem fundamental_forms (a b c d p q r s : Int) :
    det (a*a+c*c) (a*b+c*d) (a*b+c*d) (b*b+d*d) =
      det a b c d * det a b c d ∧
    det (-(a*p+c*r)) (-(a*q+c*s)) (-(b*p+d*r)) (-(b*q+d*s)) =
      det a b c d * det p q r s := by
  constructor <;> unfold det <;> grind

/-- An orientation-preserving change of tangent frame preserves the density. -/
theorem density_rotation (a b c d p q r s : Int) (h : det a b c d = 1) :
    det (a*p+b*r) (a*q+b*s) (c*p+d*r) (c*q+d*s) = det p q r s := by
  have hm : det (a*p+b*r) (a*q+b*s) (c*p+d*r) (c*q+d*s) =
      det a b c d * det p q r s := by unfold det; grind
  rw [hm, h, Int.one_mul]

/-- For skew 3×3 connections the tangent rotation entries cancel from
    the (0,1) component of the commutator for any chart. -/
theorem skew_commutator (p q r s : Int) :
    p * (-s) - r * (-q) = -det p r q s := by
  unfold det
  grind

def cubic (a b c d t : Int) : Int := a + b*t + c*t*t + d*t*t*t

/-- The forward numerator has error -4 d h³ on a local cubic,
    i.e. derivative error -2 d h² after division by 2h. -/
theorem forward_second_order (a b c d h : Int) :
    -3*cubic a b c d 0 + 4*cubic a b c d h - cubic a b c d (2*h)
      - 2*h*b = -4*d*h*h*h := by
  unfold cubic
  grind

theorem backward_second_order (a b c d h : Int) :
    3*cubic a b c d 0 - 4*cubic a b c d (-h) + cubic a b c d (-2*h)
      - 2*h*b = -4*d*h*h*h := by
  unfold cubic
  grind

theorem nested_forward_in_bounds (x high h i j : Int)
    (hh : 0 ≤ h) (hi : 0 ≤ i ∧ i ≤ 2) (hj : 0 ≤ j ∧ j ≤ 2)
    (hb : x + 4*h ≤ high) :
    x ≤ x + i*h + j*h ∧ x + i*h + j*h ≤ high := by
  have h₁ := Int.mul_nonneg hi.1 hh
  have h₂ := Int.mul_nonneg hj.1 hh
  have h₃ := Int.mul_le_mul_of_nonneg_right hi.2 hh
  have h₄ := Int.mul_le_mul_of_nonneg_right hj.2 hh
  omega

/-- For F(u,v)=(u,v,v²), the boundary v=0 has the same positions and
    first derivatives as the plane. The second transverse derivatives
    differ, hence the mean curvatures at that boundary differ. -/
theorem boundary_first_jet_ambiguity (u : Int) :
    (u, (0 : Int), cubic 0 0 1 0 0) = (u, (0 : Int), cubic 0 0 0 0 0) ∧
    2 * (1 : Int) ≠ 2 * 0 := by
  exact ⟨rfl, by decide⟩

/-- At zero area the density/area relation alone cannot select a K. -/
theorem collapsed_area_does_not_determine_K (k₁ k₂ : Int) :
    k₁ * 0 = k₂ * 0 := by simp

#print axioms fundamental_forms
#print axioms density_rotation
#print axioms skew_commutator
#print axioms forward_second_order
#print axioms backward_second_order
#print axioms nested_forward_in_bounds
#print axioms boundary_first_jet_ambiguity
#print axioms collapsed_area_does_not_determine_K
end CCSBoundary
