import Std

set_option autoImplicit false
set_option maxHeartbeats 0

namespace Harmonic6

-- Natural-number part of the path argument. The high digits separate.
theorem ordered (s i j h k : Nat) (hi : i ≤ s) (hj : j < k) :
    (s+1)*j+i < (s+1)*k+h := by
  have lo : (s+1)*j+i < (s+1)*(j+1) := by
    rw [Nat.mul_succ]
    exact Nat.add_lt_add_left (Nat.lt_succ_of_le hi) _
  have mid := Nat.mul_le_mul_left (s+1) hj
  exact Nat.lt_of_lt_of_le lo (Nat.le_trans mid (Nat.le_add_right _ h))
#print axioms ordered

theorem pathInjective (s i j h k : Nat) (hi : i ≤ s) (hh : h ≤ s)
    (e : (s+1)*j+i = (s+1)*k+h) : i = h ∧ j = k := by
  have he : j = k := by
    apply Nat.le_antisymm
    · apply Nat.le_of_not_gt
      intro bad
      exact (Nat.ne_of_lt (ordered s h k i j hh bad)) e.symm
    · apply Nat.le_of_not_gt
      intro bad
      exact (Nat.ne_of_lt (ordered s i j h k hi bad)) e
  subst k
  have hi' : i = h := by
    apply Nat.le_antisymm
    · apply Nat.le_of_not_gt
      intro bad
      exact (Nat.ne_of_lt (Nat.add_lt_add_left bad _)) e.symm
    · apply Nat.le_of_not_gt
      intro bad
      exact (Nat.ne_of_lt (Nat.add_lt_add_left bad _)) e
  exact ⟨hi',rfl⟩
#print axioms pathInjective

-- A 100*kappa gain pays the 6*kappa and kappa losses when 1000*kappa ≤ 1.
-- In units kappa = a/b the sufficient expansion is
-- 92*b*b ≥ 694*a*b, dropping a nonnegative cubic remainder.
theorem price (a b : Nat) (h : 1000*a ≤ b) :
    694*a*b ≤ 92*b*b := by
  have v := Nat.mul_le_mul_right a (show 694 ≤ 1000 by decide)
  have w := Nat.mul_le_mul_right b (show 1 ≤ 92 by decide)
  rw [Nat.one_mul] at w
  exact Nat.mul_le_mul_right b (Nat.le_trans (Nat.le_trans v h) w)
#print axioms price

-- The corrected weighted fraction lost after gluing is below half the gain.
theorem cleanup (d : Nat) : (4*3+1)*d ≤ 50*d :=
  Nat.mul_le_mul_right d (by decide)
#print axioms cleanup

-- A concrete prime-length counterexample to a fixed 1 percent gain.
theorem halfCut :
    let p := 1000000007
    let m := 5623413
    let c := 31618
    let S := p*m*m + (p*p-m*m)*c
    2*c*p*p < S ∧ S < p*p*p ∧ 100*p*m*(2*m-1) < 101*S := by
  decide +kernel
#print axioms halfCut

end Harmonic6
