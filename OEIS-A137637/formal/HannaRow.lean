import Mathlib.Data.Nat.Choose.Cast
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! A telescoping proof of R. J. Mathar's recurrence for OEIS A137637. -/

namespace HannaRow
open Nat Finset

/-- The original binomial sum, with natural number values. -/
def row (n : ℕ) : ℕ :=
  ∑ k ∈ range (n + 1), (2*k+2).choose k * (2*k+2).choose (n-k)

/-- Zero extension, so that subtraction of indices does not truncate. -/
def a (n : ℤ) : ℚ := if n < 0 then 0 else (row n.toNat : ℚ)

/-- Reciprocal factorial, including the zero convention for negative inputs. -/
def h (t : ℤ) : ℚ := if t < 0 then 0 else (t.toNat.factorial : ℚ)⁻¹

lemma h_neg {t : ℤ} (ht : t < 0) : h t = 0 := if_pos ht

lemma h_nat (n : ℕ) : h n = (n.factorial : ℚ)⁻¹ := by
  simp [h]

lemma h_step (t : ℤ) : h (t-1) = t * h t := by
  by_cases hn : t < 0
  · rw [h_neg (by omega : t-1 < 0), h_neg hn, mul_zero]
  by_cases hz : t = 0
  · subst t
    norm_num [h]
  obtain ⟨k,hk⟩ : ∃ k : ℕ, t = ↑(k+1 : ℕ) := ⟨(t-1).toNat, by omega⟩
  rw [hk, show (↑(k+1 : ℕ) : ℤ) - 1 = k by omega, h_nat, h_nat, factorial_succ]
  push_cast
  have hf : (k.factorial : ℚ) ≠ 0 := by exact_mod_cast factorial_ne_zero k
  have hp : (k : ℚ) + 1 ≠ 0 := by positivity
  field_simp

lemma choose_h (m j : ℕ) :
    (m.choose j : ℚ) = (m.factorial : ℚ) * h j * h ((m : ℤ)-j) := by
  by_cases hj : j ≤ m
  · rw [Nat.cast_choose ℚ hj, ← Int.natCast_sub hj, h_nat, h_nat]
    simp only [div_eq_mul_inv, mul_inv_rev]
    ring
  · rw [Nat.choose_eq_zero_of_lt (by omega : m < j), h_neg (by omega : (m : ℤ)-j < 0)]
    simp

def Z (k : ℕ) : ℚ := ((factorial (2*k+2) : ℚ) / factorial (k+1))^2

def F (n : ℤ) (k : ℕ) : ℚ :=
  Z k * ((k : ℚ) + 1) / (k+2) * h (n-k) * h (3*(k : ℤ)+2-n)

lemma Z_step (k : ℕ) : Z (k+1) = 4 * (2*(k : ℚ)+3)^2 * Z k := by
  unfold Z
  rw [show 2*(k+1)+2 = (2*k+2)+1+1 by omega, factorial_succ (2*k+2+1),
    factorial_succ (2*k+2), factorial_succ (k+1)]
  push_cast
  have hf : ((k+1).factorial : ℚ) ≠ 0 := by exact_mod_cast factorial_ne_zero _
  have hp : (k : ℚ) + 1 + 1 ≠ 0 := by positivity
  field_simp
  ring

lemma F_eq (n k : ℕ) (hk : k ≤ n) :
    F n k = ((2*k+2).choose k : ℚ) * ((2*k+2).choose (n-k) : ℚ) := by
  rw [choose_h, choose_h, show (↑(2*k+2 : ℕ) : ℤ) - k = ↑(k+2 : ℕ) by omega,
    show (↑(2*k+2 : ℕ) : ℤ) - ↑(n-k : ℕ) = 3*(k : ℤ)+2-n by omega,
    Int.natCast_sub hk, h_nat, h_nat]
  unfold F Z
  rw [factorial_succ (k+1), factorial_succ k]
  push_cast
  have hf : (k.factorial : ℚ) ≠ 0 := by exact_mod_cast factorial_ne_zero _
  have hp : (k : ℚ) + 1 ≠ 0 := by positivity
  have hq : (k : ℚ) + 1 + 1 ≠ 0 := by positivity
  have hr : (k : ℚ) + 2 ≠ 0 := by positivity
  field_simp
  ring

lemma sum_F (n : ℤ) (N : ℕ) (hn : n ≤ N) :
    ∑ k ∈ range (N+1), F n k = a n := by
  unfold a
  split
  · apply sum_eq_zero
    intro k _
    simp [F, h_neg (show n - k < 0 by omega)]
  · obtain ⟨m, rfl⟩ : ∃ m : ℕ, n = ↑m := ⟨n.toNat, by omega⟩
    simp only [Int.toNat_natCast, row, Nat.cast_sum, Nat.cast_mul]
    have hsub : range (m+1) ⊆ range (N+1) := range_mono (by omega)
    rw [← sum_subset hsub (f := F m) (by
      intro k _ hk
      rw [mem_range] at hk
      simp [F, h_neg (show (m : ℤ) - k < 0 by omega)])]
    apply sum_congr rfl
    intro k hk
    rw [mem_range] at hk
    exact F_eq _ _ (by omega)

/-- Six multipliers, stored as a linear form on the six sequence values. -/
def L (n a₀ a₁ a₂ a₃ a₄ a₅ : ℚ) : ℚ :=
  (-(n+2)*(73*n-24)) * a₀ + (2*(70*n^2+184*n+211)) * a₁ +
    (1113*n^2+126*n+604) * a₂ + (4*(456*n^2-525*n+122)) * a₃ +
    (4*(310*n^2-696*n+291)) * a₄ + (2*(79*n-63)*(2*n-5)) * a₅

/-- Numerator of the certificate. -/
def C (n k : ℚ) : ℚ :=
  (280*n^2 + 1034*n + 180)*k^2 +
  (12*n^3 + 172*n^2 + 1394*n - 60)*k + 12*(n-2)*(n-3)*(n-4)

def G (n : ℤ) (k : ℕ) : ℚ :=
  Z k * C n k * h (n-k) * h (3*(k : ℤ)+4-n)

def fall (x : ℚ) : ℕ → ℚ
  | 0 => 1
  | j+1 => fall x j * (x - j)

lemma h_shift (t : ℤ) (j : ℕ) : h (t-j) = fall t j * h t := by
  induction j with
  | zero => simp [fall]
  | succ j ih =>
    rw [show t - ↑(j+1 : ℕ) = (t-j)-1 by omega, h_step, ih, fall]
    push_cast
    ring

def W (n : ℤ) (k : ℕ) : ℚ := Z k * h (n-k) * h (3*(k : ℤ)+7-n)

def B (n k : ℚ) (j : ℕ) : ℚ := fall (n-k) j * fall (3*k+7-n) (5-j)

lemma F_shift (n : ℤ) (k j : ℕ) (hj : j ≤ 5) :
    F (n-j) k = ((k : ℚ)+1) / (k+2) * W n k * B n k j := by
  unfold F W B
  rw [show n - j - k = n - k - j by omega,
    show 3*(k : ℤ)+2-(n-j) = 3*(k : ℤ)+7-n-↑(5-j : ℕ) by omega,
    h_shift (n-k) j, h_shift (3*(k : ℤ)+7-n) (5-j)]
  push_cast
  ring

lemma G_right (n : ℤ) (k : ℕ) :
    G n (k+1) = W n k * (4*(2*(k : ℚ)+3)^2 * (n-k) * C n (k+1)) := by
  unfold G W
  rw [Z_step, show n-↑(k+1 : ℕ) = n-k-1 by omega, h_step,
    show 3*↑(k+1 : ℕ)+4-n = 3*(k : ℤ)+7-n by omega]
  push_cast
  ring

lemma G_left (n : ℤ) (k : ℕ) :
    G n k = W n k * (fall (3*(k : ℚ)+7-n) 3 * C n k) := by
  unfold G W
  rw [show 3*(k : ℤ)+4-n = 3*(k : ℤ)+7-n-↑(3 : ℕ) by omega, h_shift (3*(k : ℤ)+7-n) 3]
  push_cast
  ring

set_option maxHeartbeats 3000000 in
lemma polynomial_certificate (n k : ℚ) :
    (k+1) * L n (B n k 0) (B n k 1) (B n k 2) (B n k 3) (B n k 4) (B n k 5) =
      (k+2) * (4*(2*k+3)^2 * (n-k) * C n (k+1) - fall (3*k+7-n) 3 * C n k) := by
  norm_num [L, B, C, fall]
  ring

lemma L_scale (n r b₀ b₁ b₂ b₃ b₄ b₅ : ℚ) :
    L n (r*b₀) (r*b₁) (r*b₂) (r*b₃) (r*b₄) (r*b₅) =
    r * L n b₀ b₁ b₂ b₃ b₄ b₅ := by
  simp only [L]
  ring

lemma telescope (n : ℤ) (k : ℕ) :
    L n (F n k) (F (n-1) k) (F (n-2) k) (F (n-3) k) (F (n-4) k) (F (n-5) k) =
      G n (k+1) - G n k := by
  have hs := F_shift n k
  have s₀ := hs 0 (by decide)
  have s₁ := hs 1 (by decide)
  have s₂ := hs 2 (by decide)
  have s₃ := hs 3 (by decide)
  have s₄ := hs 4 (by decide)
  have s₅ := hs 5 (by decide)
  norm_num only [Nat.cast_zero, Nat.cast_one, Nat.cast_ofNat, sub_zero] at s₀ s₁ s₂ s₃ s₄ s₅
  rw [s₀, s₁, s₂, s₃, s₄, s₅, L_scale, G_right, G_left, ← mul_sub]
  have hp : (k : ℚ) + 2 ≠ 0 := by positivity
  have hc := polynomial_certificate n k
  rw [show ∀ x y z t : ℚ, x / y * z * t = z * ((x*t)/y) from
    fun x y z t => by ring, hc, mul_div_cancel_left₀ _ hp]

lemma lower_boundary (n : ℕ) :
    G n 0 = if n < 2 then -48 else 0 := by
  by_cases hn : 4 < n
  · simp [G, h_neg (show (4 : ℤ)-n < 0 by omega), show ¬n < 2 by omega]
  · have hc : n = 0 ∨ n = 1 ∨ n = 2 ∨ n = 3 ∨ n = 4 := by omega
    rcases hc with rfl | rfl | rfl | rfl | rfl <;> norm_num [G, C, Z, h, show (4 : ℤ).toNat = 4 by rfl, show (3 : ℤ).toNat = 3 by rfl, factorial]

/-- The exact residual including the two exceptional indices. -/
theorem residual (n : ℕ) :
    L n (a n) (a (n-1)) (a (n-2)) (a (n-3)) (a (n-4)) (a (n-5)) =
      if n < 2 then 48 else 0 := by
  have hsum := sum_congr (s₁ := range (n+1)) rfl (fun k _ => telescope n k)
  rw [sum_range_sub, lower_boundary] at hsum
  have htop : G n (n+1) = 0 := by
    simp [G, h_neg (show (-1 : ℤ) < 0 by decide)]
  rw [htop] at hsum
  simp only [L, sum_add_distrib, ← mul_sum,
    sum_F (n : ℤ) n (le_refl _), sum_F ((n : ℤ)-1) n (by omega),
    sum_F ((n : ℤ)-2) n (by omega), sum_F ((n : ℤ)-3) n (by omega),
    sum_F ((n : ℤ)-4) n (by omega), sum_F ((n : ℤ)-5) n (by omega), Int.cast_natCast] at hsum
  unfold L
  rw [hsum]
  split <;> norm_num

/-- Mathar's conjecture, valid from 2 when all negative subscripts give zero. -/
theorem mathar (n : ℕ) (hn : 2 ≤ n) :
    (-((n : ℚ)+2)*(73*n-24)) * a n + (2*(70*(n : ℚ)^2+184*n+211)) * a (n-1) +
    (1113*(n : ℚ)^2+126*n+604) * a (n-2) + (4*(456*(n : ℚ)^2-525*n+122)) * a (n-3) +
    (4*(310*(n : ℚ)^2-696*n+291)) * a (n-4) + (2*(79*(n : ℚ)-63)*(2*n-5)) * a (n-5) = 0 :=
  (residual n).trans (if_neg (by omega))

#print axioms residual
#print axioms mathar
end HannaRow
