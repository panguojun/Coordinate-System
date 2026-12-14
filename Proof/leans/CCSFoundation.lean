/-
  CCSFoundation.lean
  =================
  标架对象（Computable Coordinate System, CCS）数学基础的 Lean 4 机器验证。

  验证对象（对应 CCS_Frame.md 第 2–7 章与 框架-复标架代数.md 第 1–3 章、附录 A）：

    §1  可计算标架对象的群代数        （coord3 = {o, s, R}, E = R D, 齐次表示与逆）
    §2  右平凡化变分的精确分裂        （B_μ = A_μ + S_μ，斜 + 对称，唯一，Darboux 形式）
    §3  切丛层：度量、第二基本形式、形算子与不变量
    §4  Maurer–Cartan 恒等式与曲率    （全变分平坦 ≠ 曲面曲率；纯交换子不是曲率）
    §5  复标架代数                    （ℂ^× = U(1) × ℝ⁺，傅里叶相位，共形标度）
    §6  U(3) 纤维上的实度量互补性
    §7  有限维谱分解的代数核心

  标量域取有理数 ℚ（§5 取高斯有理数 ℚ[i]）。所有命题都是多项式恒等式，
  因此在 ℝ / ℂ 上同样成立，且证明不含任何数值近似。

  ── 符号约定（两个对象、两条公式，必须分开记）────────────────
  记 [A,B] := AB − BA。曲率公式的符号由 Γ 乘在哪一侧决定：

  (a) 环境对象（ambient）：G_μ := (∂_μM)M⁻¹，即 ∂_μM = G_μ·M（Γ 在左）。
      则 ∂_u∂_vM − ∂_v∂_uM = [∂_uG_v − ∂_vG_u − [G_u,G_v]]·M，
      故曲率取 **减号**；对 C² 场混合偏导交换即得**规范平坦**（G 是纯规范）。
      见 §4 `maurer_cartan_identity` / `maurer_cartan_flat`。

  (b) 切向对象（tangential）：Γ_μ := g⁻¹Tᵀ(∂_μT)，g = TᵀT。
      因 Tᵀ∂_μT = gΓ_μ，即 ∂_μT = T·Γ_μ + (法向项)（Γ 在右），
      则切向部分为 T[∂_uΓ_v − ∂_vΓ_u + [Γ_u,Γ_v]]，
      故曲率取 **加号**，且不为零——这就是 Gauss 方程。
      见 §4 `left_trivialized_plus_identity`，以及 §3
      `metric_adapted_is_right_action`（g⁻¹Tᵀ∂T = T⁻¹∂T，把两套约定接起来）。

  两式的差恰为 2[Γ_u,Γ_v]（`plus_minus_differ_by_2comm`）；把加号用于 (a)
  或把减号用于 (b) 都会得到非零的假曲率（`plus_sign_inconsistent_with_right_trivialization`）。

  本文件只使用 Lean 4 核心库（import Std），不依赖 Mathlib。
  未形式化的部分（光滑性、曲面存在性、O(h²) 估计、实数闭域上的特征值存在性）
  在 verification/验证报告.md 中明确列出。
-/

import Std

set_option autoImplicit false
set_option maxHeartbeats 1000000
set_option linter.unusedSimpArgs false
set_option linter.unusedVariables false

namespace CCSF

/-! ══════════════════════════════════════════════════════════════
    §0   ℝ³ 向量与 3×3 矩阵（标架对象的载体）
    ══════════════════════════════════════════════════════════════ -/

structure Vec3 where
  x : Rat
  y : Rat
  z : Rat
  deriving DecidableEq, Repr

def dot (v w : Vec3) : Rat := v.x * w.x + v.y * w.y + v.z * w.z
def scale (a : Rat) (v : Vec3) : Vec3 := ⟨a * v.x, a * v.y, a * v.z⟩
def vadd (v w : Vec3) : Vec3 := ⟨v.x + w.x, v.y + w.y, v.z + w.z⟩
def vneg (v : Vec3) : Vec3 := ⟨-v.x, -v.y, -v.z⟩
def vsub (v w : Vec3) : Vec3 := ⟨v.x - w.x, v.y - w.y, v.z - w.z⟩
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

theorem dot_add_right (v w z : Vec3) : dot v (vadd w z) = dot v w + dot v z := by
  simp only [dot, vadd]
  grind

theorem vadd_assoc (u v w : Vec3) : vadd (vadd u v) w = vadd u (vadd v w) := by
  cases u; cases v; cases w
  simp only [vadd, Vec3.mk.injEq]
  grind

theorem vadd_comm (u v : Vec3) : vadd u v = vadd v u := by
  cases u; cases v
  simp only [vadd, Vec3.mk.injEq]
  grind

theorem vadd_zero_right (v : Vec3) : vadd v ⟨0,0,0⟩ = v := by
  cases v
  simp only [vadd, Vec3.mk.injEq]
  grind

theorem vadd_zero_left (v : Vec3) : vadd ⟨0,0,0⟩ v = v := by
  cases v
  simp only [vadd, Vec3.mk.injEq]
  grind

theorem vadd_neg_self (v : Vec3) : vadd (vneg v) v = ⟨0,0,0⟩ := by
  cases v
  simp only [vadd, vneg, Vec3.mk.injEq]
  grind

theorem vadd_self_neg (v : Vec3) : vadd v (vneg v) = ⟨0,0,0⟩ := by
  cases v
  simp only [vadd, vneg, Vec3.mk.injEq]
  grind

theorem vsub_eq (v w : Vec3) : vsub v w = vadd v (vneg w) := by
  cases v; cases w
  simp only [vsub, vadd, vneg, Vec3.mk.injEq]
  grind

theorem dot_scale_left (a : Rat) (v w : Vec3) :
    dot (scale a v) w = a * dot v w := by
  simp only [dot, scale]
  grind

theorem dot_scale_right (a : Rat) (v w : Vec3) :
    dot v (scale a w) = a * dot v w := by
  simp only [dot, scale]
  grind

/-- 3×3 实矩阵，行优先列出九个元素。 -/
structure Mat3 where
  a11 : Rat
  a12 : Rat
  a13 : Rat
  a21 : Rat
  a22 : Rat
  a23 : Rat
  a31 : Rat
  a32 : Rat
  a33 : Rat
  deriving DecidableEq, Repr

namespace Mat3

def zero : Mat3 := ⟨0,0,0,0,0,0,0,0,0⟩
def one : Mat3 := ⟨1,0,0,0,1,0,0,0,1⟩

def add (X Y : Mat3) : Mat3 :=
  ⟨X.a11+Y.a11, X.a12+Y.a12, X.a13+Y.a13,
   X.a21+Y.a21, X.a22+Y.a22, X.a23+Y.a23,
   X.a31+Y.a31, X.a32+Y.a32, X.a33+Y.a33⟩

def neg (X : Mat3) : Mat3 :=
  ⟨-X.a11, -X.a12, -X.a13, -X.a21, -X.a22, -X.a23, -X.a31, -X.a32, -X.a33⟩

def sub (X Y : Mat3) : Mat3 := add X (neg Y)

def smul (a : Rat) (X : Mat3) : Mat3 :=
  ⟨a*X.a11, a*X.a12, a*X.a13,
   a*X.a21, a*X.a22, a*X.a23,
   a*X.a31, a*X.a32, a*X.a33⟩

def mmul (X Y : Mat3) : Mat3 :=
  ⟨X.a11*Y.a11 + X.a12*Y.a21 + X.a13*Y.a31,
   X.a11*Y.a12 + X.a12*Y.a22 + X.a13*Y.a32,
   X.a11*Y.a13 + X.a12*Y.a23 + X.a13*Y.a33,
   X.a21*Y.a11 + X.a22*Y.a21 + X.a23*Y.a31,
   X.a21*Y.a12 + X.a22*Y.a22 + X.a23*Y.a32,
   X.a21*Y.a13 + X.a22*Y.a23 + X.a23*Y.a33,
   X.a31*Y.a11 + X.a32*Y.a21 + X.a33*Y.a31,
   X.a31*Y.a12 + X.a32*Y.a22 + X.a33*Y.a32,
   X.a31*Y.a13 + X.a32*Y.a23 + X.a33*Y.a33⟩

def transpose (X : Mat3) : Mat3 :=
  ⟨X.a11, X.a21, X.a31,
   X.a12, X.a22, X.a32,
   X.a13, X.a23, X.a33⟩

/-- 对角矩阵 diag(a,b,c)。 -/
def diag (a b c : Rat) : Mat3 := ⟨a,0,0,0,b,0,0,0,c⟩

/-- Darboux 型斜对称矩阵：参数 α,β,γ。 -/
def darboux (al be ga : Rat) : Mat3 :=
  ⟨0, -al, -be, al, 0, -ga, be, ga, 0⟩

/-- 斜对称：Aᵀ = -A。 -/
def IsSkew (A : Mat3) : Prop := transpose A = neg A

/-- 对称：Aᵀ = A。 -/
def IsSym (A : Mat3) : Prop := transpose A = A

/-- 矩阵作用于向量：E v。 -/
def matVec (X : Mat3) (v : Vec3) : Vec3 :=
  ⟨X.a11*v.x + X.a12*v.y + X.a13*v.z,
   X.a21*v.x + X.a22*v.y + X.a23*v.z,
   X.a31*v.x + X.a32*v.y + X.a33*v.z⟩

theorem mmul_assoc (X Y Z : Mat3) : mmul (mmul X Y) Z = mmul X (mmul Y Z) := by
  cases X; cases Y; cases Z
  simp only [mmul, Mat3.mk.injEq]
  grind

theorem mmul_one (X : Mat3) : mmul X one = X := by
  cases X
  simp only [mmul, one, Mat3.mk.injEq]
  grind

theorem one_mmul (X : Mat3) : mmul one X = X := by
  cases X
  simp only [mmul, one, Mat3.mk.injEq]
  grind

theorem mmul_add (X Y Z : Mat3) : mmul X (add Y Z) = add (mmul X Y) (mmul X Z) := by
  cases X; cases Y; cases Z
  simp only [mmul, add, Mat3.mk.injEq]
  grind

theorem add_mmul (X Y Z : Mat3) : mmul (add X Y) Z = add (mmul X Z) (mmul Y Z) := by
  cases X; cases Y; cases Z
  simp only [mmul, add, Mat3.mk.injEq]
  grind

theorem transpose_mmul (X Y : Mat3) :
    transpose (mmul X Y) = mmul (transpose Y) (transpose X) := by
  cases X; cases Y
  simp only [mmul, transpose, Mat3.mk.injEq]
  grind

theorem transpose_transpose (X : Mat3) : transpose (transpose X) = X := by
  cases X; simp [transpose]

theorem transpose_add (X Y : Mat3) : transpose (add X Y) = add (transpose X) (transpose Y) := by
  cases X; cases Y; simp [transpose, add]

theorem transpose_neg (X : Mat3) : transpose (neg X) = neg (transpose X) := by
  cases X; simp [transpose, neg]

theorem transpose_one : transpose (one : Mat3) = one := by native_decide

theorem add_comm3 (X Y : Mat3) : add X Y = add Y X := by
  cases X; cases Y; simp only [add, Mat3.mk.injEq]; grind

theorem add_assoc3 (X Y Z : Mat3) : add (add X Y) Z = add X (add Y Z) := by
  cases X; cases Y; cases Z
  simp only [add, Mat3.mk.injEq]
  grind

theorem add_zero3 (X : Mat3) : add X zero = X := by
  cases X
  simp only [add, zero, Mat3.mk.injEq]
  grind

theorem zero_add3 (X : Mat3) : add zero X = X := by
  cases X
  simp only [add, zero, Mat3.mk.injEq]
  grind

theorem add_neg3 (X : Mat3) : add X (neg X) = zero := by
  cases X; simp only [add, neg, zero, Mat3.mk.injEq]; grind

theorem neg_add3 (X : Mat3) : add (neg X) X = zero := by
  cases X; simp only [add, neg, zero, Mat3.mk.injEq]; grind

theorem sub_add_cancel (X Y : Mat3) : add (sub X Y) Y = X := by
  cases X; cases Y; simp only [sub, add, neg, Mat3.mk.injEq]; grind

theorem mmul_zero (X : Mat3) : mmul X zero = zero := by
  cases X
  simp only [mmul, zero, Mat3.mk.injEq]
  grind

theorem zero_mmul (X : Mat3) : mmul zero X = zero := by
  cases X
  simp only [mmul, zero, Mat3.mk.injEq]
  grind

theorem neg_neg3 (X : Mat3) : neg (neg X) = X := by
  cases X; simp [neg]

/-- X + Y = 0 等价于 X = −Y。 -/
theorem add_eq_zero_iff (X Y : Mat3) : add X Y = zero ↔ X = neg Y := by
  constructor
  · intro h
    cases X; cases Y
    simp only [add, neg, zero, Mat3.mk.injEq] at *
    grind
  · intro h
    rw [h, neg_add3]

theorem mmul_neg_right (X Y : Mat3) : mmul X (neg Y) = neg (mmul X Y) := by
  cases X; cases Y
  simp only [mmul, neg, Mat3.mk.injEq]
  grind

theorem mmul_neg_left (X Y : Mat3) : mmul (neg X) Y = neg (mmul X Y) := by
  cases X; cases Y
  simp only [mmul, neg, Mat3.mk.injEq]
  grind

theorem matVec_add (X Y : Mat3) (v : Vec3) :
    matVec (add X Y) v = vadd (matVec X v) (matVec Y v) := by
  cases X; cases Y; cases v
  simp only [matVec, add, vadd, Vec3.mk.injEq]
  grind

theorem matVec_mmul (X Y : Mat3) (v : Vec3) :
    matVec (mmul X Y) v = matVec X (matVec Y v) := by
  cases X; cases Y; cases v
  simp only [matVec, mmul, Vec3.mk.injEq]
  grind

theorem matVec_vadd (X : Mat3) (u v : Vec3) :
    matVec X (vadd u v) = vadd (matVec X u) (matVec X v) := by
  cases X; cases u; cases v
  simp only [matVec, vadd, Vec3.mk.injEq]
  grind

theorem matVec_zero (X : Mat3) : matVec X ⟨0,0,0⟩ = ⟨0,0,0⟩ := by
  cases X
  simp only [matVec, Vec3.mk.injEq]
  grind

theorem matVec_neg (X : Mat3) (v : Vec3) : matVec X (vneg v) = vneg (matVec X v) := by
  cases X; cases v
  simp only [matVec, vneg, Vec3.mk.injEq]
  grind

theorem matVec_one (v : Vec3) : matVec one v = v := by
  cases v
  simp only [matVec, one, Vec3.mk.injEq]
  grind

/-- 逆的唯一性：若 A 同时有左逆 B 和右逆 C，则 B = C。 -/
theorem inverse_unique (A B C : Mat3)
    (hl : mmul B A = one) (hr : mmul A C = one) : B = C := by
  calc B = mmul B one := (mmul_one B).symm
    _ = mmul B (mmul A C) := by rw [hr]
    _ = mmul (mmul B A) C := (mmul_assoc B A C).symm
    _ = mmul one C := by rw [hl]
    _ = C := one_mmul C

/-- 乘积的逆：(AB)(B⁻¹A⁻¹) = I。 -/
theorem mmul_inv_product (A Ai B Bi : Mat3)
    (hA : mmul A Ai = one) (hB : mmul B Bi = one) :
    mmul (mmul A B) (mmul Bi Ai) = one := by
  rw [mmul_assoc, ← mmul_assoc B Bi Ai, hB, one_mmul, hA]

/-- 转置与求逆交换：(A⁻¹)ᵀ 是 Aᵀ 的逆。 -/
theorem transpose_inverse (A Ai : Mat3) (h : mmul A Ai = one) :
    mmul (transpose Ai) (transpose A) = one := by
  rw [← transpose_mmul, h, transpose_one]

end Mat3

/-! ══════════════════════════════════════════════════════════════
    §1  可计算标架对象：齐次表示与群结构
    ══════════════════════════════════════════════════════════════ -/

open Mat3

/-- 标架对象的线性部分 E = R D（旋转 × 正标度）。 -/
def linearPart (R : Mat3) (d1 d2 d3 : Rat) : Mat3 := mmul R (diag d1 d2 d3)

/-- E = RD 的右逆就是 D⁻¹Rᵀ：这是 §2.1 中 `C = (o,E), E ∈ GL⁺(3)` 的代数依据。
    条件 dᵢeᵢ = 1 表示 D⁻¹ = diag(e₁,e₂,e₃)，RRᵀ = 1 表示 R ∈ O(3)。 -/
theorem hom_inverse_witness (R : Mat3) (d1 d2 d3 e1 e2 e3 : Rat)
    (h1 : d1 * e1 = 1) (h2 : d2 * e2 = 1) (h3 : d3 * e3 = 1)
    (hR : mmul R (transpose R) = one) :
    mmul (linearPart R d1 d2 d3) (mmul (diag e1 e2 e3) (transpose R)) = one := by
  have hD : mmul (diag d1 d2 d3) (diag e1 e2 e3) = one := by
    simp only [mmul, diag, one, Mat3.mk.injEq]
    grind
  rw [linearPart,
    mmul_assoc R (diag d1 d2 d3) (mmul (diag e1 e2 e3) (transpose R)),
    ← mmul_assoc (diag d1 d2 d3) (diag e1 e2 e3) (transpose R),
    hD, one_mmul, hR]

/-- 标架对象的齐次（仿射）实现：C = (E, o)，作用 x ↦ E x + o。
    这是 coord3 = {o,s,R} 作为 SE(3) 元素的代数骨架。 -/
structure Aff where
  E : Mat3
  o : Vec3

namespace Aff

/-- 复合：C₂ ∘ C₁，即先 C₁ 后 C₂。 -/
def comp (C₂ C₁ : Aff) : Aff :=
  ⟨mmul C₂.E C₁.E, vadd (matVec C₂.E C₁.o) C₂.o⟩

/-- 恒等标架。 -/
def id : Aff := ⟨one, ⟨0,0,0⟩⟩

theorem comp_assoc (C₃ C₂ C₁ : Aff) :
    comp (comp C₃ C₂) C₁ = comp C₃ (comp C₂ C₁) := by
  cases C₃; cases C₂; cases C₁
  simp only [comp, mmul_assoc, matVec_mmul, matVec_vadd, vadd_assoc]

theorem comp_id (C : Aff) : comp C id = C := by
  cases C with
  | mk E o =>
    simp only [comp, id, mmul_one, matVec_zero, vadd_zero_left, Vec3.mk.injEq]

theorem id_comp (C : Aff) : comp id C = C := by
  cases C with
  | mk E o =>
    simp only [comp, id, one_mmul, matVec_one, vadd_zero_right, Vec3.mk.injEq]

/-- 逆标架：E⁻¹ 与 −E⁻¹o。给出左右逆见证。 -/
def inv (C : Aff) (Ei : Mat3) (Eio : Vec3) : Aff := ⟨Ei, vneg Eio⟩

theorem comp_inv (C : Aff) (Ei : Mat3) (Eio : Vec3)
    (hE : mmul C.E Ei = one) (ho : Eio = matVec Ei C.o) :
    comp C (inv C Ei Eio) = id := by
  cases C with
  | mk E o =>
    have hE' : mmul E Ei = one := hE
    have h1 : matVec E (vneg Eio) = vneg o := by
      rw [ho, matVec_neg, ← matVec_mmul E Ei o, hE', matVec_one]
    simp only [comp, inv, id, hE, h1, vadd_neg_self]

theorem inv_comp (C : Aff) (Ei : Mat3) (Eio : Vec3)
    (hE : mmul Ei C.E = one) (ho : Eio = matVec Ei C.o) :
    comp (inv C Ei Eio) C = id := by
  cases C with
  | mk E o =>
    have h1 : matVec Ei o = Eio := ho.symm
    simp only [comp, inv, id, hE, h1, vadd_self_neg]

end Aff

/-! ══════════════════════════════════════════════════════════════
    §2  右平凡化变分的精确分裂（CCS_Frame.md 定理 1）
    ══════════════════════════════════════════════════════════════ -/

theorem transpose_diag (a b c : Rat) : transpose (diag a b c) = diag a b c := by
  simp [transpose, diag]

/-- A_μ = (∂R)Rᵀ 是斜对称的，条件是正交性 RRᵀ = 1 的微分 R dRᵀ + dR Rᵀ = 0。
    （这是正交群在 SO(3) 处的切空间 so(3) 的代数形式。） -/
theorem rotation_derivative_skew (R dR : Mat3)
    (hd : add (mmul R (transpose dR)) (mmul dR (transpose R)) = zero) :
    IsSkew (mmul dR (transpose R)) := by
  unfold IsSkew
  rw [transpose_mmul, transpose_transpose]
  exact (add_eq_zero_iff _ _).mp hd

/-- 对称矩阵在正交共轭下保持对称。 -/
theorem conj_sym (R S : Mat3) (hS : IsSym S) :
    IsSym (mmul (mmul R S) (transpose R)) := by
  unfold IsSym at *
  rw [transpose_mmul, transpose_mmul, transpose_transpose, hS,
    mmul_assoc R S (transpose R)]

/-- 斜对称矩阵在正交共轭下保持斜对称。 -/
theorem conj_skew (R A : Mat3) (hA : IsSkew A) :
    IsSkew (mmul (mmul R A) (transpose R)) := by
  unfold IsSkew at *
  rw [transpose_mmul, transpose_mmul, transpose_transpose, hA,
    mmul_neg_left A (transpose R), mmul_neg_right R (mmul A (transpose R)),
    ← mmul_assoc R A (transpose R)]

/-- S_μ = R((∂D)D⁻¹)Rᵀ 是对称的（D 对角）。 -/
theorem diag_conj_sym (R : Mat3) (a b c : Rat) :
    IsSym (mmul (mmul R (diag a b c)) (transpose R)) := by
  unfold IsSym
  rw [transpose_mmul, transpose_mmul, transpose_transpose, transpose_diag,
    mmul_assoc R (diag a b c) (transpose R)]

/-- 斜对称矩阵恰是 Darboux 型：三个自由系数 α,β,γ。 -/
theorem skew_darboux (A : Mat3) (hA : IsSkew A) :
    A = darboux A.a21 (-A.a13) (-A.a23) := by
  cases A
  simp only [IsSkew, transpose, neg, darboux, Mat3.mk.injEq] at *
  grind

/-- 定理 1（精确分裂）：E = RD，dE = dR·D + R·dD，则
    (dE)E⁻¹ = (dR Rᵀ) + R((dD)D⁻¹)Rᵀ，
    即斜对称的切向联络项 + 对称的标度演化项。 -/
theorem ccs_splitting (R dR dD : Mat3) (d1 d2 d3 e1 e2 e3 : Rat)
    (dE : Mat3)
    (hD : mmul (diag d1 d2 d3) (diag e1 e2 e3) = one)
    (hdE : dE = add (mmul dR (diag d1 d2 d3)) (mmul R dD)) :
    mmul dE (mmul (diag e1 e2 e3) (transpose R)) =
      add (mmul dR (transpose R))
          (mmul (mmul R dD) (mmul (diag e1 e2 e3) (transpose R))) := by
  rw [hdE, add_mmul,
    mmul_assoc dR (diag d1 d2 d3) (mmul (diag e1 e2 e3) (transpose R)),
    ← mmul_assoc (diag d1 d2 d3) (diag e1 e2 e3) (transpose R),
    hD, one_mmul]

/-- 斜 + 对称分解的唯一性：若 A + S = A' + S'，A,A' 斜、S,S' 对称，则 A = A' 且 S = S'。
    证明：X = A − A' 斜、Y = S − S' 对称且 X + Y = 0；转置得 −X = Y，故 X = 0、Y = 0。 -/
theorem skew_sym_decomp_unique (A A' S S' : Mat3)
    (hA : IsSkew A) (hA' : IsSkew A') (hS : IsSym S) (hS' : IsSym S')
    (h : add A S = add A' S') : A = A' ∧ S = S' := by
  cases A; cases A'; cases S; cases S'
  simp only [IsSkew, IsSym, transpose, neg, add, Mat3.mk.injEq] at *
  grind

/-! ══════════════════════════════════════════════════════════════
    §3  切丛层：度量、第二基本形式、形算子与不变量
        （CCS_Frame.md 定理 2–5，第 7 章）
    ══════════════════════════════════════════════════════════════ -/

/-- 2×2 矩阵（切平面上的度量 / 第二基本形式 / 形算子）。 -/
structure Mat2 where
  a : Rat
  b : Rat
  c : Rat
  d : Rat
  deriving DecidableEq, Repr

def mul2 (X Y : Mat2) : Mat2 :=
  ⟨X.a*Y.a + X.b*Y.c, X.a*Y.b + X.b*Y.d,
   X.c*Y.a + X.d*Y.c, X.c*Y.b + X.d*Y.d⟩

def tr2 (X : Mat2) : Mat2 := ⟨X.a, X.c, X.b, X.d⟩
def det2 (X : Mat2) : Rat := X.a*X.d - X.b*X.c
def trace2 (X : Mat2) : Rat := X.a + X.d
def one2 : Mat2 := ⟨1,0,0,1⟩
def zero2 : Mat2 := ⟨0,0,0,0⟩
def add2 (X Y : Mat2) : Mat2 :=
  ⟨X.a+Y.a, X.b+Y.b, X.c+Y.c, X.d+Y.d⟩
def neg2 (X : Mat2) : Mat2 := ⟨-X.a, -X.b, -X.c, -X.d⟩
def sub2 (X Y : Mat2) : Mat2 := add2 X (neg2 Y)
def smul2 (k : Rat) (X : Mat2) : Mat2 := ⟨k*X.a, k*X.b, k*X.c, k*X.d⟩
def diag2 (a b : Rat) : Mat2 := ⟨a,0,0,b⟩

/-- 度量的合同传输：g̃ = Pᵀ g P（P 为旧基到新基的换基矩阵）。 -/
def transport (P B : Mat2) : Mat2 := mul2 (mul2 (tr2 P) B) P

/-- 两列切向量 τ₁,τ₂ 的 Gram 矩阵 g = TᵀT。 -/
def gram2 (t1 t2 : Vec3) : Mat2 :=
  ⟨dot t1 t1, dot t1 t2, dot t2 t1, dot t2 t2⟩

theorem mul2_assoc (X Y Z : Mat2) : mul2 (mul2 X Y) Z = mul2 X (mul2 Y Z) := by
  cases X; cases Y; cases Z
  simp only [mul2, Mat2.mk.injEq]
  grind

theorem mul2_one (X : Mat2) : mul2 X one2 = X := by
  cases X; simp only [mul2, one2, Mat2.mk.injEq]; grind

theorem one_mul2 (X : Mat2) : mul2 one2 X = X := by
  cases X; simp only [mul2, one2, Mat2.mk.injEq]; grind

theorem tr2_mul2 (X Y : Mat2) : tr2 (mul2 X Y) = mul2 (tr2 Y) (tr2 X) := by
  cases X; cases Y; simp only [mul2, tr2, Mat2.mk.injEq]; grind

theorem tr2_one : tr2 (one2 : Mat2) = one2 := by native_decide

theorem det2_mul2 (X Y : Mat2) : det2 (mul2 X Y) = det2 X * det2 Y := by
  simp only [det2, mul2]; grind

theorem det2_tr2 (X : Mat2) : det2 (tr2 X) = det2 X := by
  cases X; simp [det2, tr2]; grind

theorem det2_one : det2 (one2 : Mat2) = 1 := by native_decide

theorem det2_diag2 (a b : Rat) : det2 (diag2 a b) = a * b := by
  simp only [det2, diag2]
  grind

theorem det2_smul2 (k : Rat) (X : Mat2) : det2 (smul2 k X) = k * k * det2 X := by
  simp only [det2, smul2]; grind

theorem trace2_cyclic (X Y : Mat2) : trace2 (mul2 X Y) = trace2 (mul2 Y X) := by
  simp only [trace2, mul2]; grind

/-- 形算子的共轭：S̃ = P⁻¹ S P。trace 与 det 不变，故 K,H,k₁,k₂ 不变。 -/
theorem trace_conjugate (P Q S : Mat2) (h : mul2 P Q = one2) :
    trace2 (mul2 (mul2 Q S) P) = trace2 S := by
  calc trace2 (mul2 (mul2 Q S) P) = trace2 (mul2 P (mul2 Q S)) :=
        trace2_cyclic (mul2 Q S) P
    _ = trace2 (mul2 (mul2 P Q) S) := by rw [mul2_assoc]
    _ = trace2 S := by rw [h, one_mul2]

theorem det_conjugate (P Q S : Mat2) (h : mul2 P Q = one2) :
    det2 (mul2 (mul2 Q S) P) = det2 S := by
  have hpq : det2 P * det2 Q = 1 := by
    calc det2 P * det2 Q = det2 (mul2 P Q) := (det2_mul2 P Q).symm
      _ = det2 one2 := congrArg det2 h
      _ = 1 := det2_one
  rw [det2_mul2, det2_mul2]
  calc det2 Q * det2 S * det2 P = det2 S * (det2 P * det2 Q) := by grind
    _ = det2 S := by rw [hpq]; grind

/-- 度量在换基下的行列式：det(PᵀgP) = (det P)² det g。 -/
theorem determinant_transport (P g : Mat2) :
    det2 (transport P g) = det2 P * det2 P * det2 g := by
  simp only [transport, det2_mul2, det2_tr2]
  grind

/-- 高斯曲率比 det(B)/det(g) 是换基不变量（要求 det P ≠ 0，det g ≠ 0）。 -/
theorem gaussian_ratio_transport (P g B : Mat2) (hp : det2 P ≠ 0) (hg : det2 g ≠ 0) :
    det2 (transport P B) / det2 (transport P g) = det2 B / det2 g := by
  rw [determinant_transport, determinant_transport]
  have hp2 : det2 P * det2 P ≠ 0 := by
    intro h; apply hp; grind
  grind

/-- 形算子传输：g̃ = PᵀgP，B̃ = PᵀBP，则 S̃ = g̃⁻¹B̃ = Q S P（Q = P⁻¹）。
    该引理给出右逆形式，避免显式除法。 -/
theorem shape_transport (P Q g ginv B : Mat2) (hPQ : mul2 P Q = one2) :
    mul2 (mul2 (mul2 Q ginv) (tr2 Q)) (mul2 (mul2 (tr2 P) B) P) =
      mul2 (mul2 Q (mul2 ginv B)) P := by
  simp only [mul2_assoc]
  rw [← mul2_assoc (tr2 Q) (tr2 P) (mul2 B P), ← tr2_mul2 P Q, hPQ, tr2_one,
    one_mul2]

/-- 幺半群中的双逆唯一性：若 `AB = I`、`BA = I`，则任何满足 `AC = I` 的右逆 C 都等于 B。 -/
theorem mat2_inv_unique (A B C : Mat2) (hAB : mul2 A B = one2)
    (hBA : mul2 B A = one2) (hAC : mul2 A C = one2) : B = C := by
  calc B = mul2 B one2 := (mul2_one B).symm
    _ = mul2 B (mul2 A C) := by rw [hAC]
    _ = mul2 (mul2 B A) C := (mul2_assoc B A C).symm
    _ = mul2 one2 C := by rw [hBA]
    _ = C := one_mul2 C

/-- **两套约定的桥梁（定理 2 的关键）**：`g = TᵀT` 且 T 可逆时
      `g⁻¹Tᵀ = T⁻¹`，于是度量适配联络 `Γ_μ = g⁻¹Tᵀ(∂_μT)` 就是 `T⁻¹(∂_μT)`，
    即 `∂_μT = T·Γ_μ`：**Γ 乘在 T 的右边**，这正是切向曲率取加号
    （`left_trivialized_plus_identity`）的根源，也说明它与环境的
    `G_μ=(∂_μM)M⁻¹`（Γ 在左、取减号）是两个不同对象。 -/
theorem metric_adapted_is_right_action (T Tinv g ginv : Mat2)
    (hg : mul2 (tr2 T) T = g) (hginv : mul2 ginv g = one2)
    (hT : mul2 T Tinv = one2) :
    mul2 ginv (tr2 T) = Tinv := by
  have h : mul2 (mul2 ginv (tr2 T)) (mul2 T Tinv) = mul2 ginv (tr2 T) := by
    rw [hT, mul2_one]
  rw [mul2_assoc, ← mul2_assoc (tr2 T) T Tinv, hg, ← mul2_assoc ginv g Tinv, hginv,
    one_mul2] at h
  exact h.symm

/-- g̃ = PᵀgP 的逆是 Q ginv Qᵀ（Q = P⁻¹），即换基后度量的逆矩阵。 -/

theorem transport_inverse (P Q g ginv : Mat2)
    (hPQ : mul2 P Q = one2) (hQP : mul2 Q P = one2)
    (hg : mul2 g ginv = one2) :
    mul2 (transport P g) (mul2 (mul2 Q ginv) (tr2 Q)) = one2 := by
  simp only [transport, mul2_assoc]
  rw [← mul2_assoc P Q (mul2 ginv (tr2 Q)), hPQ, one_mul2,
    ← mul2_assoc g ginv (tr2 Q), hg, one_mul2,
    ← tr2_mul2 Q P, hQP, tr2_one]

/-- 定理 2 的代数核心：若 dτ_a = Σ_b τ_b Γ_{ba}，即 TᵀdT = gΓ，则 Γ = g⁻¹(TᵀdT)。
    这里给出无需除法的乘法形式 g Γ = Tᵀ dT。 -/
theorem connection_from_expansion (t1 t2 dt1 dt2 : Vec3) (G : Mat2)
    (h1 : dt1 = vadd (scale G.a t1) (scale G.c t2))
    (h2 : dt2 = vadd (scale G.b t1) (scale G.d t2)) :
    mul2 (gram2 t1 t2) G =
      ⟨dot t1 dt1, dot t1 dt2, dot t2 dt1, dot t2 dt2⟩ := by
  rw [h1, h2]
  simp only [mul2, gram2, Mat2.mk.injEq, dot_add_right, dot_scale_left, dot_scale_right]
  grind

/-- 缩放后的切基：τ_a = s_a e_a，正交单位方向下 g = diag(s₁², s₂²)。 -/
theorem scaled_metric_diagonal (s1 s2 : Rat) (e1 e2 : Vec3)
    (h1 : dot e1 e1 = 1) (h2 : dot e2 e2 = 1) (h12 : dot e1 e2 = 0) :
    gram2 (scale s1 e1) (scale s2 e2) = diag2 (s1*s1) (s2*s2) := by
  have h21 : dot e2 e1 = 0 := by
    simp only [dot] at *
    grind
  simp only [gram2, diag2, Mat2.mk.injEq, dot_scale_left, dot_scale_right]
  rw [h1, h2, h12, h21]
  grind

/-- 第二基本形式的法向耦合：∂_μ(s e) 的法向分量 = s⟨∂_μ e, n⟩（条件 ⟨e,n⟩=0）。 -/
theorem normal_coupling (s ds : Rat) (e de n : Vec3)
    (h : dot e n = 0) :
    dot (vadd (scale ds e) (scale s de)) n = s * dot de n := by
  simp only [dot, vadd, scale] at *
  grind

/-- 共形变换的度量律：τ_a → λτ_a 时 g → λ² g。 -/
theorem conformal_metric (l : Rat) (t1 t2 : Vec3) :
    gram2 (scale l t1) (scale l t2) = smul2 (l*l) (gram2 t1 t2) := by
  simp only [gram2, smul2, Mat2.mk.injEq, dot_scale_left, dot_scale_right]
  grind

/-- 共形变换的曲率律（分子）：B → λB 时 det B → λ² det B，即 K 的分子按 λ² 缩放。 -/
theorem conformal_det_B (l K : Rat) (g B : Mat2) (hK : det2 B = K * det2 g) :
    det2 (smul2 l B) = (l*l*K) * det2 g := by
  rw [det2_smul2, hK]; grind

/-- 共形变换的曲率律（分母）：g → λ²g 时 det g → λ⁴ det g。二者相除即 K → λ⁻²K。 -/
theorem conformal_det_g (l : Rat) (g : Mat2) :
    det2 (smul2 (l*l) g) = ((l*l)*(l*l)) * det2 g := by
  rw [det2_smul2]

/-- 相同的形算子不足以确定度量：(I,I) 与 (2I,2I) 都满足 B = S·g 且 S = I，但 g 不同。 -/
theorem equal_shape_does_not_determine_metric :
    mul2 one2 one2 = (one2 : Mat2) ∧
    mul2 one2 (⟨2,0,0,2⟩ : Mat2) = ⟨2,0,0,2⟩ ∧
    one2 ≠ (⟨2,0,0,2⟩ : Mat2) := by
  refine ⟨?_, ?_, ?_⟩ <;> native_decide

/-! ══════════════════════════════════════════════════════════════
    §4  Maurer–Cartan 恒等式与曲率（CCS_Frame.md 第 5–6 章）

    ── 约定钉死（本项目唯一约定，Lean 与 coordinate_system 共用）──
    标架 e 为列向量，联络矩阵 Γ_μ 由
        ∂_μ e = Γ_μ · e                    （左作用 / 右平凡化）
    定义，即 Γ_μ = (∂_μ e) e⁻¹，与文稿 G_μ = (∂_μĈ)Ĉ⁻¹ 完全一致。
    交换子 [A,B] := AB − BA。
    于是曲率为
        R_uv = ∂_uΓ_v − ∂_vΓ_u − [Γ_u,Γ_v]。
    （另一套约定 Γ̃_μ = e⁻¹∂_μe —— 左平凡化 / 右作用 —— 对应
      R_uv = ∂_uΓ̃_v − ∂_vΓ̃_u + [Γ̃_u,Γ̃_v]。
      两式都对，但必须与各自的平凡化配套；本文件把两者都证出来，
      并把二者关系 Γ̃_μ = e⁻¹Γ_μe 一并证明，避免任何混用。）
    ══════════════════════════════════════════════════════════════ -/

def commutator3 (X Y : Mat3) : Mat3 := sub (mmul X Y) (mmul Y X)

/-- **本项目约定的曲率公式**（右平凡化 Γ_μ = (∂_μP)P⁻¹）：
      ∂_uG_v − ∂_vG_u − [G_u,G_v] = (∂_u∂_vP − ∂_v∂_uP)P⁻¹。
    即曲率 = 负号版交换子。混合偏导可交换时右端为零，故平坦性有据。 -/
theorem maurer_cartan_identity
    (P duP dvP duvP dvuP Pinv duPinv dvPinv duGv dvGu Gu Gv : Mat3)
    (hGu : Gu = mmul duP Pinv)
    (hGv : Gv = mmul dvP Pinv)
    (hduPinv : duPinv = neg (mmul (mmul Pinv duP) Pinv))
    (hdvPinv : dvPinv = neg (mmul (mmul Pinv dvP) Pinv))
    (hduGv : duGv = add (mmul duvP Pinv) (mmul dvP duPinv))
    (hdvGu : dvGu = add (mmul dvuP Pinv) (mmul duP dvPinv)) :
    sub (sub duGv dvGu) (commutator3 Gu Gv) = mmul (sub duvP dvuP) Pinv := by
  rw [hGu, hGv, hduGv, hdvGu, hduPinv, hdvPinv]
  simp only [commutator3, sub, add, neg, mmul, Mat3.mk.injEq]
  grind

/-- 推论（平坦性）：混合偏导交换 ⇒ 本约定下 MC 残差为零。 -/
theorem maurer_cartan_flat
    (P duP dvP duvP dvuP Pinv duPinv dvPinv duGv dvGu Gu Gv : Mat3)
    (hGu : Gu = mmul duP Pinv)
    (hGv : Gv = mmul dvP Pinv)
    (hduPinv : duPinv = neg (mmul (mmul Pinv duP) Pinv))
    (hdvPinv : dvPinv = neg (mmul (mmul Pinv dvP) Pinv))
    (hduGv : duGv = add (mmul duvP Pinv) (mmul dvP duPinv))
    (hdvGu : dvGu = add (mmul dvuP Pinv) (mmul duP dvPinv))
    (hcomm : duvP = dvuP) :
    sub (sub duGv dvGu) (commutator3 Gu Gv) = zero := by
  rw [maurer_cartan_identity P duP dvP duvP dvuP Pinv duPinv dvPinv duGv dvGu Gu Gv
      hGu hGv hduPinv hdvPinv hduGv hdvGu, hcomm]
  simp only [sub, neg, add, zero, mmul, Mat3.mk.injEq]
  grind

/-- **另一套约定的曲率公式**（左平凡化 Γ̃_μ = P⁻¹∂_μP）：
      ∂_uΓ̃_v − ∂_vΓ̃_u + [Γ̃_u,Γ̃_v] = P⁻¹(∂_u∂_vP − ∂_v∂_uP)。
    这就是「加号版」，它在自己那套约定下同样精确成立。
    与 `maurer_cartan_identity` 合起来给出完整结论：
    符号不绝对，取决于 Γ 由 ∂e 左乘还是右乘单位化。 -/
theorem left_trivialized_plus_identity
    (P duP dvP duvP dvuP Pinv duPinv dvPinv dGuT dGvT GuT GvT : Mat3)
    (hGuT : GuT = mmul Pinv duP)
    (hGvT : GvT = mmul Pinv dvP)
    (hduPinv : duPinv = neg (mmul (mmul Pinv duP) Pinv))
    (hdvPinv : dvPinv = neg (mmul (mmul Pinv dvP) Pinv))
    (hdGuT : dGuT = add (mmul Pinv duvP) (mmul duPinv dvP))
    (hdGvT : dGvT = add (mmul Pinv dvuP) (mmul dvPinv duP)) :
    add (sub dGuT dGvT) (commutator3 GuT GvT) = mmul Pinv (sub duvP dvuP) := by
  rw [hGuT, hGvT, hdGuT, hdGvT, hduPinv, hdvPinv]
  simp only [commutator3, sub, add, neg, mmul, Mat3.mk.injEq]
  grind

/-- 两套平凡化的换算：Γ̃_μ = P⁻¹Γ_μP。这正是不能把两套公式混用的原因——
    交换子在该共轭下不变，负号与加号相差 2[G_u,G_v]，仅在交换子为零时才重合。 -/
theorem conventions_conjugate (P duP Pinv : Mat3) (hPQ : mmul Pinv P = one) :
    mmul Pinv (mmul (mmul duP Pinv) P) = mmul Pinv duP := by
  have h : mmul (mmul duP Pinv) P = duP := by
    rw [mmul_assoc, hPQ, mmul_one]
  rw [h]

/-- 两式之差恰为 2[G_u,G_v]（本约定下的精确换算）：
      (∂_uG_v − ∂_vG_u + [G_u,G_v]) = (∂_uG_v − ∂_vG_u − [G_u,G_v]) + 2[G_u,G_v]。 -/
theorem plus_minus_differ_by_2comm
    (P duP dvP duvP dvuP Pinv duPinv dvPinv duGv dvGu Gu Gv : Mat3)
    (hGu : Gu = mmul duP Pinv)
    (hGv : Gv = mmul dvP Pinv)
    (hduPinv : duPinv = neg (mmul (mmul Pinv duP) Pinv))
    (hdvPinv : dvPinv = neg (mmul (mmul Pinv dvP) Pinv))
    (hduGv : duGv = add (mmul duvP Pinv) (mmul dvP duPinv))
    (hdvGu : dvGu = add (mmul dvuP Pinv) (mmul duP dvPinv)) :
    add (sub duGv dvGu) (commutator3 Gu Gv) =
      add (mmul (sub duvP dvuP) Pinv)
          (add (commutator3 Gu Gv) (commutator3 Gu Gv)) := by
  rw [hGu, hGv, hduGv, hdvGu, hduPinv, hdvPinv]
  simp only [commutator3, sub, add, neg, mmul, Mat3.mk.injEq]
  grind

/-- 反例（说明符号不能随手互换）：在 P = I、混合偏导为零的平凡情形，
    若把加号版用于右平凡化联络，取 G_u = E₁₂, G_v = E₂₁ 得到的"曲率"非零，
    而真实曲率为零。 -/
theorem plus_sign_inconsistent_with_right_trivialization :
    add (sub zero zero) (commutator3 ⟨0,1,0,0,0,0,0,0,0⟩ ⟨0,0,0,1,0,0,0,0,0⟩) ≠
      (zero : Mat3) := by
  native_decide

/-! ══════════════════════════════════════════════════════════════
    §5  复标架代数（框架-复标架代数.md 第 3 章）
    ══════════════════════════════════════════════════════════════ -/

/-- 高斯有理数 ℚ[i]：复标架因子的代数模型。 -/
structure Cplx where
  re : Rat
  im : Rat
  deriving DecidableEq, Repr

def cmul (z w : Cplx) : Cplx :=
  ⟨z.re*w.re - z.im*w.im, z.re*w.im + z.im*w.re⟩
def cadd (z w : Cplx) : Cplx := ⟨z.re + w.re, z.im + w.im⟩
def cneg (z : Cplx) : Cplx := ⟨-z.re, -z.im⟩
def cconj (z : Cplx) : Cplx := ⟨z.re, -z.im⟩
def normSq (z : Cplx) : Rat := z.re*z.re + z.im*z.im
def czero : Cplx := ⟨0,0⟩
def cone : Cplx := ⟨1,0⟩
def ci : Cplx := ⟨0,1⟩

theorem cmul_comm (z w : Cplx) : cmul z w = cmul w z := by
  cases z; cases w
  simp only [cmul, Cplx.mk.injEq]
  grind

theorem cmul_assoc (z w v : Cplx) : cmul (cmul z w) v = cmul z (cmul w v) := by
  cases z; cases w; cases v
  simp only [cmul, Cplx.mk.injEq]
  grind

theorem cmul_one (z : Cplx) : cmul z cone = z := by
  cases z; simp only [cmul, cone, Cplx.mk.injEq]; grind

theorem cconj_mul (z w : Cplx) : cconj (cmul z w) = cmul (cconj z) (cconj w) := by
  cases z; cases w
  simp only [cconj, cmul, Cplx.mk.injEq]
  grind

/-- 模长平方是乘性函数：这是 ℂ^× → ℝ⁺ 群同态的核心。 -/
theorem normSq_mul (z w : Cplx) : normSq (cmul z w) = normSq z * normSq w := by
  cases z; cases w
  simp only [normSq, cmul]
  grind

/-- i² = −1：傅里叶变换作为乘 i 的相位旋转。 -/
theorem i_sq : cmul ci ci = cneg cone := by native_decide

/-- F⁴ = 1：四次傅里叶变换回到恒等。 -/
theorem fourier_fourth : cmul (cmul ci ci) (cmul ci ci) = cone := by native_decide

/-- U(1) 在乘法下封闭：|z| = |w| = 1 ⇒ |zw| = 1。 -/
theorem u1_closed (z w : Cplx) (hz : normSq z = 1) (hw : normSq w = 1) :
    normSq (cmul z w) = 1 := by
  rw [normSq_mul, hz, hw]
  grind

/-- 实标度 λ（λ + 0i）的模长平方是 λ²：共形变换对应 |λ|² 的度量权重。 -/
theorem normSq_real (l : Rat) : normSq ⟨l, 0⟩ = l * l := by
  simp only [normSq]
  grind

/-- 复标架群作用的结合律：C·(Ω₁Ω₂) = (C·Ω₁)·Ω₂（Ω 部分）。 -/
theorem phase_action_assoc (z w v : Cplx) :
    cmul z (cmul w v) = cmul (cmul z w) v := (cmul_assoc z w v).symm

/-- 傅里叶相位叠加：乘 e^{iθ} 四次等于乘 i⁴ = 1。 -/
theorem phase_fourth (z : Cplx) : cmul (cmul (cmul (cmul z ci) ci) ci) ci = z := by
  simp only [cmul_assoc]
  have hconst : cmul ci (cmul ci (cmul ci ci)) = cone := by native_decide
  rw [hconst, cmul_one]

/-! ══════════════════════════════════════════════════════════════
    §6  U(3) 纤维上的实度量互补性
    ══════════════════════════════════════════════════════════════ -/

def trace3 (X : Mat3) : Rat := X.a11 + X.a22 + X.a33

theorem trace3_add (X Y : Mat3) : trace3 (add X Y) = trace3 X + trace3 Y := by
  cases X; cases Y; simp [trace3, add]; grind

theorem trace3_one : trace3 (one : Mat3) = 3 := by native_decide

/-- U = A + iB 单位性 U†U = I 的实形式：AᵀA + BᵀB = I。
    于是实部度量的迹被虚部补足：tr(AᵀA) = 3 − tr(BᵀB)。 -/
theorem unitary_metric_complement (A B : Mat3)
    (h : add (mmul (transpose A) A) (mmul (transpose B) B) = one) :
    trace3 (mmul (transpose A) A) = 3 - trace3 (mmul (transpose B) B) := by
  have h2 := congrArg trace3 h
  rw [trace3_add, trace3_one] at h2
  grind

/-! ══════════════════════════════════════════════════════════════
    §7  有限维谱分解的代数核心（框架-复标架代数.md 第 5 章 / 附录 A.2）
    ══════════════════════════════════════════════════════════════ -/

/-- 由正交归一基 {q₁,q₂,q₃} 与坐标 c 张成的向量。 -/
def spanVec (c1 c2 c3 : Rat) (q1 q2 q3 : Vec3) : Vec3 :=
  vadd (vadd (scale c1 q1) (scale c2 q2)) (scale c3 q3)

theorem dot_comm (v w : Vec3) : dot v w = dot w v := by
  cases v; cases w
  simp only [dot]
  grind

theorem dot_add_left (u v w : Vec3) : dot (vadd u v) w = dot u w + dot v w := by
  rw [dot_comm, dot_add_right, dot_comm u w, dot_comm v w]

/-- 谱算子的谱展开形式：H x = Σ_i λ_i ⟨q_i,x⟩ q_i（q_i 正交归一）。 -/
def specOp (lam1 lam2 lam3 : Rat) (q1 q2 q3 x : Vec3) : Vec3 :=
  vadd (vadd (scale (lam1 * dot q1 x) q1) (scale (lam2 * dot q2 x) q2))
       (scale (lam3 * dot q3 x) q3)

theorem dot_span1 (c1 c2 c3 : Rat) (q1 q2 q3 : Vec3)
    (h11 : dot q1 q1 = 1) (h12 : dot q1 q2 = 0) (h13 : dot q1 q3 = 0) :
    dot q1 (spanVec c1 c2 c3 q1 q2 q3) = c1 := by
  simp only [spanVec, dot_add_right, dot_scale_right, h11, h12, h13]
  grind

theorem dot_span2 (c1 c2 c3 : Rat) (q1 q2 q3 : Vec3)
    (h22 : dot q2 q2 = 1) (h21 : dot q2 q1 = 0) (h23 : dot q2 q3 = 0) :
    dot q2 (spanVec c1 c2 c3 q1 q2 q3) = c2 := by
  simp only [spanVec, dot_add_right, dot_scale_right, h22, h21, h23]
  grind

theorem dot_span3 (c1 c2 c3 : Rat) (q1 q2 q3 : Vec3)
    (h33 : dot q3 q3 = 1) (h31 : dot q3 q1 = 0) (h32 : dot q3 q2 = 0) :
    dot q3 (spanVec c1 c2 c3 q1 q2 q3) = c3 := by
  simp only [spanVec, dot_add_right, dot_scale_right, h33, h31, h32]
  grind

/-- 特征方程：H q₁ = λ₁ q₁。 -/
theorem specOp_eigen1 (l1 l2 l3 : Rat) (q1 q2 q3 : Vec3)
    (h11 : dot q1 q1 = 1) (h21 : dot q2 q1 = 0) (h31 : dot q3 q1 = 0) :
    specOp l1 l2 l3 q1 q2 q3 q1 = scale l1 q1 := by
  simp only [specOp, vadd, scale, Vec3.mk.injEq]
  rw [h11, h21, h31]
  grind

theorem specOp_eigen2 (l1 l2 l3 : Rat) (q1 q2 q3 : Vec3)
    (h22 : dot q2 q2 = 1) (h12 : dot q1 q2 = 0) (h32 : dot q3 q2 = 0) :
    specOp l1 l2 l3 q1 q2 q3 q2 = scale l2 q2 := by
  simp only [specOp, vadd, scale, Vec3.mk.injEq]
  rw [h22, h12, h32]
  grind

theorem specOp_eigen3 (l1 l2 l3 : Rat) (q1 q2 q3 : Vec3)
    (h33 : dot q3 q3 = 1) (h13 : dot q1 q3 = 0) (h23 : dot q2 q3 = 0) :
    specOp l1 l2 l3 q1 q2 q3 q3 = scale l3 q3 := by
  simp only [specOp, vadd, scale, Vec3.mk.injEq]
  rw [h33, h13, h23]
  grind

/-- 谱算子的迹（以正交基的二次型求和定义）等于特征值之和。 -/
theorem specOp_trace (l1 l2 l3 : Rat) (q1 q2 q3 : Vec3)
    (h11 : dot q1 q1 = 1) (h22 : dot q2 q2 = 1) (h33 : dot q3 q3 = 1)
    (h12 : dot q1 q2 = 0) (h13 : dot q1 q3 = 0)
    (h21 : dot q2 q1 = 0) (h23 : dot q2 q3 = 0)
    (h31 : dot q3 q1 = 0) (h32 : dot q3 q2 = 0) :
    dot q1 (specOp l1 l2 l3 q1 q2 q3 q1) +
    dot q2 (specOp l1 l2 l3 q1 q2 q3 q2) +
    dot q3 (specOp l1 l2 l3 q1 q2 q3 q3) = l1 + l2 + l3 := by
  rw [specOp_eigen1 l1 l2 l3 q1 q2 q3 h11 h21 h31,
      specOp_eigen2 l1 l2 l3 q1 q2 q3 h22 h12 h32,
      specOp_eigen3 l1 l2 l3 q1 q2 q3 h33 h13 h23]
  simp only [dot_scale_right, h11, h22, h33]
  grind

/-- 谱算子保持 {q_i} 张成的子空间，且对角化为 λ_i c_i。 -/
theorem specOp_span (l1 l2 l3 c1 c2 c3 : Rat) (q1 q2 q3 : Vec3)
    (h11 : dot q1 q1 = 1) (h22 : dot q2 q2 = 1) (h33 : dot q3 q3 = 1)
    (h12 : dot q1 q2 = 0) (h13 : dot q1 q3 = 0)
    (h21 : dot q2 q1 = 0) (h23 : dot q2 q3 = 0)
    (h31 : dot q3 q1 = 0) (h32 : dot q3 q2 = 0) :
    specOp l1 l2 l3 q1 q2 q3 (spanVec c1 c2 c3 q1 q2 q3) =
      spanVec (l1*c1) (l2*c2) (l3*c3) q1 q2 q3 := by
  simp only [specOp]
  show vadd (vadd (scale (l1 * dot q1 (spanVec c1 c2 c3 q1 q2 q3)) q1)
      (scale (l2 * dot q2 (spanVec c1 c2 c3 q1 q2 q3)) q2))
      (scale (l3 * dot q3 (spanVec c1 c2 c3 q1 q2 q3)) q3) = spanVec (l1*c1) (l2*c2) (l3*c3) q1 q2 q3
  rw [dot_span1 c1 c2 c3 q1 q2 q3 h11 h12 h13,
      dot_span2 c1 c2 c3 q1 q2 q3 h22 h21 h23,
      dot_span3 c1 c2 c3 q1 q2 q3 h33 h31 h32]
  simp only [spanVec, vadd, scale, Vec3.mk.injEq]

/-- 谱二次型：⟨x, Hx⟩ = Σ_i λ_i c_i²（x = Σ c_i q_i）。 -/
theorem specOp_quadratic (l1 l2 l3 c1 c2 c3 : Rat) (q1 q2 q3 : Vec3)
    (h11 : dot q1 q1 = 1) (h22 : dot q2 q2 = 1) (h33 : dot q3 q3 = 1)
    (h12 : dot q1 q2 = 0) (h13 : dot q1 q3 = 0)
    (h21 : dot q2 q1 = 0) (h23 : dot q2 q3 = 0)
    (h31 : dot q3 q1 = 0) (h32 : dot q3 q2 = 0) :
    dot (spanVec c1 c2 c3 q1 q2 q3)
        (specOp l1 l2 l3 q1 q2 q3 (spanVec c1 c2 c3 q1 q2 q3)) =
      l1*(c1*c1) + l2*(c2*c2) + l3*(c3*c3) := by
  rw [specOp_span l1 l2 l3 c1 c2 c3 q1 q2 q3
      h11 h22 h33 h12 h13 h21 h23 h31 h32]
  simp only [spanVec, dot_add_right, dot_add_left, dot_scale_left, dot_scale_right,
    h11, h22, h33, h12, h13, h21, h23, h31, h32]
  grind

end CCSF
