import Std

set_option autoImplicit false

/-!
Algebraic verification of selected claims in CCS_Frame.md.

The scalar field is Rat, so every equality below is exact. The proofs are
polynomial identities and do not use numerical approximations. Smoothness,
surface existence, and O(h^2) estimates are outside this file's scope.
-/

namespace CCSFrame

structure Vec3 where
  x : Rat
  y : Rat
  z : Rat
  deriving DecidableEq, Repr

def dot (v w : Vec3) : Rat := v.x * w.x + v.y * w.y + v.z * w.z
def scale (a : Rat) (v : Vec3) : Vec3 := ⟨a * v.x, a * v.y, a * v.z⟩
def vadd (v w : Vec3) : Vec3 := ⟨v.x + w.x, v.y + w.y, v.z + w.z⟩
def cross (v w : Vec3) : Vec3 :=
  ⟨v.y * w.z - v.z * w.y,
   v.z * w.x - v.x * w.z,
   v.x * w.y - v.y * w.x⟩

theorem cross_orthogonal_left (v w : Vec3) : dot v (cross v w) = 0 := by
  cases v; cases w
  simp only [dot, cross]
  grind

theorem cross_orthogonal_right (v w : Vec3) : dot w (cross v w) = 0 := by
  cases v; cases w
  simp only [dot, cross]
  grind

theorem dot_add_right (v w z : Vec3) :
    dot v (vadd w z) = dot v w + dot v z := by
  simp only [dot, vadd]
  grind

theorem dot_scale_left (a : Rat) (v w : Vec3) :
    dot (scale a v) w = a * dot v w := by
  simp only [dot, scale]
  grind

theorem dot_scale_right (a : Rat) (v w : Vec3) :
    dot v (scale a w) = a * dot v w := by
  simp only [dot, scale]
  grind

structure AdaptedTangent where
  e1 : Vec3
  e2 : Vec3
  s1 : Rat
  s2 : Rat
  unit1 : dot e1 e1 = 1
  unit2 : dot e2 e2 = 1
  orthogonal : dot e1 e2 = 0

def tau1 (f : AdaptedTangent) : Vec3 := scale f.s1 f.e1
def tau2 (f : AdaptedTangent) : Vec3 := scale f.s2 f.e2
def g11 (f : AdaptedTangent) : Rat := dot (tau1 f) (tau1 f)
def g12 (f : AdaptedTangent) : Rat := dot (tau1 f) (tau2 f)
def g22 (f : AdaptedTangent) : Rat := dot (tau2 f) (tau2 f)

theorem scaled_metric_diagonal (f : AdaptedTangent) :
    g11 f = f.s1 * f.s1 ∧ g12 f = 0 ∧ g22 f = f.s2 * f.s2 := by
  simp only [g11, g12, g22, tau1, tau2, dot_scale_left, dot_scale_right]
  grind [f.unit1, f.unit2, f.orthogonal]

/- Product rule for a scaled tangent vector, with the derivative values
   supplied explicitly. The normal component has no scale-derivative term. -/
def differentiatedScaled (s ds : Rat) (e de : Vec3) : Vec3 :=
  vadd (scale ds e) (scale s de)

theorem normal_coupling (s ds : Rat) (e de n : Vec3)
    (tangent : dot e n = 0) :
    dot (differentiatedScaled s ds e de) n = s * dot de n := by
  simp only [differentiatedScaled, dot, vadd, scale] at *
  grind

/- A concrete 2 by 2 matrix model for tangent metric and second form. -/
structure Mat2 where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  deriving DecidableEq, Repr

def mmul (X Y : Mat2) : Mat2 :=
  ⟨X.a * Y.a + X.b * Y.c, X.a * Y.b + X.b * Y.d,
   X.c * Y.a + X.d * Y.c, X.c * Y.b + X.d * Y.d⟩
def transpose (X : Mat2) : Mat2 := ⟨X.a, X.c, X.b, X.d⟩
def det (X : Mat2) : Rat := X.a * X.d - X.b * X.c
def trace (X : Mat2) : Rat := X.a + X.d
def one : Mat2 := ⟨1, 0, 0, 1⟩

theorem mmul_assoc (X Y Z : Mat2) :
    mmul (mmul X Y) Z = mmul X (mmul Y Z) := by
  cases X; cases Y; cases Z
  simp only [mmul, Mat2.mk.injEq]
  grind

theorem mmul_one (X : Mat2) : mmul X one = X := by
  cases X
  simp only [mmul, one, Mat2.mk.injEq]
  grind

theorem one_mmul (X : Mat2) : mmul one X = X := by
  cases X
  simp only [mmul, one, Mat2.mk.injEq]
  grind

theorem transpose_mmul (X Y : Mat2) :
    transpose (mmul X Y) = mmul (transpose Y) (transpose X) := by
  cases X; cases Y
  simp only [mmul, transpose, Mat2.mk.injEq]
  grind

theorem det_mmul (X Y : Mat2) : det (mmul X Y) = det X * det Y := by
  simp only [det, mmul]
  grind

theorem det_transpose (X : Mat2) : det (transpose X) = det X := by
  simp [det, transpose]
  grind

theorem trace_cyclic (X Y : Mat2) : trace (mmul X Y) = trace (mmul Y X) := by
  simp only [trace, mmul]
  grind

theorem trace_conjugate (P Q S : Mat2) (h : mmul P Q = one) :
    trace (mmul (mmul Q S) P) = trace S := by
  calc
    trace (mmul (mmul Q S) P) = trace (mmul P (mmul Q S)) :=
      trace_cyclic (mmul Q S) P
    _ = trace (mmul (mmul P Q) S) := by rw [mmul_assoc]
    _ = trace S := by rw [h, one_mmul]

theorem det_conjugate (P Q S : Mat2) (h : mmul P Q = one) :
    det (mmul (mmul Q S) P) = det S := by
  have hpq : det P * det Q = 1 := by
    calc
      det P * det Q = det (mmul P Q) := (det_mmul P Q).symm
      _ = det one := congrArg det h
      _ = 1 := by native_decide
  simp only [det_mmul]
  grind

/- The change-of-basis convention is: old coordinates = P * new coordinates.
   Thus both metric and second form transform as Pᵀ * form * P. -/
def transport (P B : Mat2) : Mat2 := mmul (mmul (transpose P) B) P

theorem shape_transport (P Q ginv B : Mat2)
    (h : mmul (transpose Q) (transpose P) = one) :
    mmul (mmul (mmul Q ginv) (transpose Q)) (transport P B) =
      mmul (mmul Q (mmul ginv B)) P := by
  simp only [transport, mmul_assoc]
  rw [← mmul_assoc (transpose Q) (transpose P) (mmul B P), h, one_mmul]

theorem metric_and_second_form_transport (P g B : Mat2) :
    transport P g = mmul (mmul (transpose P) g) P ∧
    transport P B = mmul (mmul (transpose P) B) P := by
  exact ⟨rfl, rfl⟩

theorem determinant_transport (P B : Mat2) :
    det (transport P B) = det P * det P * det B := by
  simp only [transport, det_mmul, det_transpose]
  grind

/- This records the algebraic invariance underlying Gaussian curvature:
   det(B)/det(g) is unchanged whenever det(P) is nonzero. -/
theorem gaussian_ratio_transport (P g B : Mat2) (hp : det P ≠ 0)
    (hg : det g ≠ 0) :
    det (transport P B) / det (transport P g) = det B / det g := by
  rw [determinant_transport, determinant_transport]
  have hp2 : det P * det P ≠ 0 := by grind
  grind

/- Section 7.8 says equality of (g,B) is "equivalently" equality of S.
   The converse is false: (I,I) and (2I,2I) both have S=I. -/
def twoI : Mat2 := ⟨2, 0, 0, 2⟩
def halfI : Mat2 := ⟨1 / 2, 0, 0, 1 / 2⟩

theorem equal_shape_does_not_determine_metric :
    mmul one one = mmul halfI twoI ∧ one ≠ twoI := by
  constructor
  · native_decide
  · native_decide

/- Curvature of an induced connection in two commuting parameter directions.
   duGv and dvGu are the two actual derivative terms. -/
def commutator (X Y : Mat2) : Mat2 :=
  ⟨(mmul X Y).a - (mmul Y X).a,
   (mmul X Y).b - (mmul Y X).b,
   (mmul X Y).c - (mmul Y X).c,
   (mmul X Y).d - (mmul Y X).d⟩

def msub (X Y : Mat2) : Mat2 :=
  ⟨X.a - Y.a, X.b - Y.b, X.c - Y.c, X.d - Y.d⟩

def zero : Mat2 := ⟨0, 0, 0, 0⟩

/- For the RIGHT trivialization G_mu = (∂_mu C) C⁻¹, mixed derivatives
   commute and the differentiated inverse contributes the two product terms.
   Its Maurer–Cartan identity has a MINUS commutator sign. -/
theorem right_maurer_cartan (mixed Gu Gv : Mat2) :
    msub
      (msub (msub mixed (mmul Gv Gu))
        (msub mixed (mmul Gu Gv)))
      (commutator Gu Gv) = zero := by
  cases mixed; cases Gu; cases Gv
  simp only [msub, commutator, mmul, zero, Mat2.mk.injEq]
  grind

def curvature (duGv dvGu Gu Gv : Mat2) : Mat2 :=
  ⟨duGv.a - dvGu.a + (commutator Gu Gv).a,
   duGv.b - dvGu.b + (commutator Gu Gv).b,
   duGv.c - dvGu.c + (commutator Gu Gv).c,
   duGv.d - dvGu.d + (commutator Gu Gv).d⟩

theorem pure_commutator_when_derivatives_agree
    (duGv dvGu Gu Gv : Mat2) (h : duGv = dvGu) :
    curvature duGv dvGu Gu Gv = commutator Gu Gv := by
  subst dvGu
  cases duGv
  cases hc : commutator Gu Gv
  simp only [curvature, hc, Mat2.mk.injEq]
  grind

/- A counterexample to an unconditional pure-commutator formula. -/
theorem pure_commutator_not_general :
    curvature ⟨1, 0, 0, 0⟩ ⟨0, 0, 0, 0⟩ one one ≠
      commutator one one := by
  native_decide

end CCSFrame
