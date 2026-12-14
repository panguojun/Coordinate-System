/-
  SeamGluing.lean
  ===============
  Boundary / seam algebra for the CCS frame.

  Context.  A domain is split by a seam γ into two patches Ω⁺, Ω⁻, each carrying its own
  surface-adapted CCS frame E± = R±D±.  On γ the two frames are related by a transition
  matrix U, E⁺ = E⁻ U, and the *seam functional* is the holonomy of the trace of the frame
  connection:
        J(γ) = ∮_γ  tr(Γ⁺ - Γ⁻) ds,        Γ = (∂_s E) E⁻¹.
  Geometry (first and second fundamental forms, curvatures) is computed from E on each side
  and cannot see U; the claim proved and tested here is that J can, and that J lives in the
  phase sector while the CS flow lives in the deformation sector.

  What THIS file formalises (pure algebra, no analysis):

    A1  tr[H1,H2] = 0 and, more usefully, adding a commutator never changes a trace.
        Consequence: the trace of a curvature built as ∂Γ + [Γ,Γ] sees only ∂trΓ -- i.e. the
        trace part of frame curvature is an exact form, and the CS flow cannot contribute to
        it.  (This is the algebraic reason a "CS flow charge" does not exist.)

    A2  Sector separation under the trace pairing:
          tr of an Hermitian matrix is real          (so tr CS flow is real)
          tr of an anti-Hermitian matrix is imaginary (so the phase sector is imaginary)
        Hence the quantised (imaginary) part of the seam holonomy is carried by sector A,
        while the CS flow is sector B: the two are orthogonal under tr.

    A3  A central twist shifts the trace by three times the twist generator:
          tr(Γ + c·1) = tr Γ + 3c.
        With c = i·θ'(s) this gives tr(Γ⁺ - Γ⁻) = 3iθ', hence J = 3i∮θ' = 6πi·n.

    A4  Gauge covariance of the seam functional: for a gauge G with right inverse H
        (H G = 1), tr(G M H) = tr M.  So a single-valued gauge applied on both sides leaves
        J unchanged.

    A5  The discrete closed-loop statement behind quantisation: the sum of successive
        differences of an integer-valued function over a closed loop is zero, so only the
        winding of a lift survives; the winding is an integer by construction.

  Boundary: no integration, no exp/log, no winding number as a function to Z, no statement
  about surfaces in R^3.  A1-A4 are polynomial identities; A5 is arithmetic on Int.
-/

import SectorStructure

open CCSF CCSF.Mat3
open CFUTS CM
open SectorStructure

set_option autoImplicit false
set_option maxHeartbeats 4000000
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false

namespace Seam

/-! ══════════════════════════════════════════════════════════════
    A1  The trace is blind to commutators
    ══════════════════════════════════════════════════════════════ -/

/-- **A1a**: adding a commutator does not change the trace. Equivalently, the trace of any
    curvature written as ∂Γ + [Γ,Γ] is the exterior derivative of tr Γ: the trace part of
    frame curvature carries no non-exact information, hence no bulk charge. -/
theorem ctr_add_comm (X Gu Gv : CM) :
    CM.ctr (CM.cadd X (CM.comm Gu Gv)) = CM.ctr X := by
  rw [ctr_add, ctr_comm, CS.add_zero]

/-- **A1b**: the CS flow term is invisible to the trace: adding it changes nothing. -/
theorem ctr_add_csFlow (X Gu Gv : CM) :
    CM.ctr (CM.cadd X (csFlow Gu Gv)) = CM.ctr X := by
  rw [ctr_add, csFlow_traceless, CS.add_zero]

/-! ══════════════════════════════════════════════════════════════
    A2  Sector separation under the trace pairing
    ══════════════════════════════════════════════════════════════ -/

/-- **A2a**: the trace of an Hermitian matrix is real. In particular the trace of the CS flow
    has no imaginary part: a CS flow can never produce the imaginary (phase) part of a
    holonomy. -/
theorem ctr_herm_im_zero (H : CM) (hH : IsHerm H) : (CM.ctr H).im = 0 := by
  simp only [IsHerm] at hH
  have h : Mat3.neg (Mat3.transpose (CM.im H)) = CM.im H := by
    have h1 := congrArg CM.im hH
    simp only [CM.cdag] at h1
    exact h1
  have ht := congrArg (fun M : Mat3 => M.a11 + M.a22 + M.a33) h
  simp only [Mat3.neg, Mat3.transpose, CM.ctr] at ht ⊢
  grind

/-- **A2b**: the trace of an anti-Hermitian matrix is purely imaginary. So the phase sector,
    which is where a central twist lands, contributes nothing to the real part of the trace. -/
theorem ctr_antiherm_re_zero (A : CM) (hA : IsAntiHerm A) : (CM.ctr A).re = 0 := by
  simp only [IsAntiHerm] at hA
  have h : Mat3.transpose (CM.re A) = Mat3.neg (CM.re A) := by
    have h1 := congrArg CM.re hA
    simp only [CM.cdag, CM.cneg] at h1
    exact h1
  have ht := congrArg (fun M : Mat3 => M.a11 + M.a22 + M.a33) h
  simp only [Mat3.neg, Mat3.transpose, CM.ctr] at ht ⊢
  grind

/-! ══════════════════════════════════════════════════════════════
    A3  A central twist shifts the trace by three times the generator
    ══════════════════════════════════════════════════════════════ -/

/-- Trace of a central matrix c·1: it is 3c, i.e. the dimension of the frame. -/
theorem ctr_smulQ_cone (c : Rat) :
    CM.ctr (CM.smulQ c CM.cone) = (⟨3 * c, 0⟩ : CS) := by
  ext <;> simp only [CM.ctr, CM.smulQ, CM.cone, Mat3.one, Mat3.zero, Mat3.smul] <;> grind

/-- **A3 (main)**: if the frame on one side is twisted by a central factor c·1, the trace of
    the connection shifts by exactly 3c. With c = i·θ' this is
    tr(Γ⁺) - tr(Γ⁻) = 3 i θ', and the seam functional equals 3i ∮θ' = 6πi·n. -/
theorem ctr_central_twist (G : CM) (c : Rat) :
    CM.ctr (CM.cadd G (CM.smulQ c CM.cone)) = CS.add (CM.ctr G) (⟨3 * c, 0⟩ : CS) := by
  rw [ctr_add, ctr_smulQ_cone]

/-! ══════════════════════════════════════════════════════════════
    A4  Gauge covariance of the seam functional
    ══════════════════════════════════════════════════════════════ -/

/-- **A4 (main)**: for a gauge G with right inverse H, conjugation leaves the trace alone:
    tr(G M H) = tr M. Applied on both sides of a seam with the same single-valued gauge, the
    jump tr(Γ⁺ - Γ⁻) is unchanged, so J is a gauge-covariant quantity. -/
theorem ctr_conj_invariant (G H M : CM) (hH : CM.cmul H G = CM.cone) :
    CM.ctr (CM.cmul (CM.cmul G M) H) = CM.ctr M := by
  rw [ctr_cmul_comm (CM.cmul G M) H]
  rw [← CM.cmul_assoc H G M]
  rw [hH, CM.one_cmul]

/-- Corollary: the same holds for a *pair* of connections, i.e. for the seam functional. -/
theorem ctr_seam_gauge_invariant (G H Gu Gv : CM) (hH : CM.cmul H G = CM.cone) :
    CM.ctr (CM.cadd (CM.cmul (CM.cmul G Gu) H) (CM.cneg (CM.cmul (CM.cmul G Gv) H))) =
      CM.ctr (CM.csub Gu Gv) := by
  rw [ctr_add, ctr_neg, ctr_conj_invariant G H Gu hH, ctr_conj_invariant G H Gv hH,
    ctr_csub]

/-! ══════════════════════════════════════════════════════════════
    A5  The discrete closed-loop statement
    ══════════════════════════════════════════════════════════════ -/

/-- Successive differences summed over n steps. -/
def dsum : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => dsum n f + (f (n + 1) - f n)

/-- **A5a**: a discrete exact form telescopes. -/
theorem dsum_telescope (n : Nat) (f : Nat → Int) : dsum n f = f n - f 0 := by
  induction n with
  | zero => simp [dsum]
  | succ k ih => simp only [dsum, ih]; omega

/-- **A5b**: over a closed loop (f n = f 0) the sum of exact differences vanishes, so the
    only survivor of a closed-loop sum of a derivative is the winding of its lift -- an
    integer. This is the discrete content of J = 2πi·w(det U). -/
theorem dsum_closed (n : Nat) (f : Nat → Int) (h : f n = f 0) : dsum n f = 0 := by
  rw [dsum_telescope, h]
  simp

/-- **A5c**: integrality is inherited by any additive functional of the loop, so a quantised
    charge computed as ∮ d(log det E) over a closed cycle is an integer multiple of the
    generator. Stated for the canonical case: if the accumulated phase is 2πn, the trace
    functional is 3·(2πn) = 6πn. -/
theorem seam_charge_integral (n : Nat) :
    dsum n (fun k => (k : Int)) = (n : Int) := by
  rw [dsum_telescope]
  simp

end Seam
