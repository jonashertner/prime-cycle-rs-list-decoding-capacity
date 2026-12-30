import Std

set_option autoImplicit false
set_option maxHeartbeats 0

namespace Rate7

-- Clear denominators of one finite output coordinate of y_n^t M and
-- add the same large constant to all values so that they are natural.
theorem cyclic (p : Nat) (hp : 0 < p) (f : Nat → Nat)
    (step : ∀ n, n < p → f (n+1) + f 0 = f n + f 1)
    (period : f p = f 0) : f 1 = f 0 := by
  have mono : ∀ n, n < p → f 0 < f 1 → f 0 < f (n+1) := by
    intro n hn h
    induction n with
    | zero => exact h
    | succ n ih =>
      have u := Nat.add_lt_add_right (ih (Nat.lt_trans (Nat.lt_succ_self n) hn)) (f 1)
      rw [← step (n+1) hn, Nat.add_comm (f 0)] at u
      exact Nat.lt_trans h (Nat.lt_of_add_lt_add_right u)
  have anti : ∀ n, n < p → f 1 < f 0 → f (n+1) < f 0 := by
    intro n hn h
    induction n with
    | zero => exact h
    | succ n ih =>
      have u := Nat.add_lt_add_right (ih (Nat.lt_trans (Nat.lt_succ_self n) hn)) (f 1)
      rw [← step (n+1) hn, Nat.add_comm (f 0)] at u
      exact Nat.lt_trans (Nat.lt_of_add_lt_add_right u) h
  cases p with
  | zero => exact absurd hp (Nat.lt_irrefl _)
  | succ n =>
    apply Nat.le_antisymm
    · exact Nat.le_of_not_gt (fun h => Nat.ne_of_lt (mono n (Nat.lt_succ_self _) h) period.symm)
    · exact Nat.le_of_not_gt (fun h => Nat.ne_of_lt (anti n (Nat.lt_succ_self _) h) period)
#print axioms cyclic

theorem rowTest (p : Nat) (hp : 0 < p) (f : Nat → Nat)
    (period : f p = f 0) (lift : f 1 % p ≠ f 0 % p) :
    ∃ n, f (n+1) + f 0 ≠ f n + f 1 := by
  -- Use a bounded decision procedure via induction up to p below.
  have split (k : Nat) :
      (∃ n, f (n+1) + f 0 ≠ f n + f 1) ∨
      (∀ n, n < k → f (n+1) + f 0 = f n + f 1) := by
    induction k with
    | zero => exact Or.inr (fun n h => absurd h (Nat.not_lt_zero n))
    | succ k ih =>
      cases ih with
      | inl yes => exact Or.inl yes
      | inr no =>
        by_cases t : f (k+1) + f 0 = f k + f 1
        · apply Or.inr
          intro n hn
          cases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hn) with
          | inl he => subst n; exact t
          | inr lt => exact no n lt
        · exact Or.inl ⟨k,t⟩
  cases split p with
  | inl yes => exact yes
  | inr no =>
    exact False.elim (lift (congrArg (fun x => x % p) (cyclic p hp f no period)))
#print axioms rowTest

theorem sumsetLength (p u m : Nat) (h : p ≤ u*m) (hm : 2 ≤ m) :
    p ≤ u*(2*(m-1)) := by
  have a : m ≤ 2*(m-1) := by
    cases m with
    | zero => exact absurd hm (by decide)
    | succ t =>
      rw [Nat.succ_sub_one, Nat.two_mul]
      exact Nat.add_le_add_left (Nat.le_of_succ_le_succ hm) _
  exact Nat.le_trans h (Nat.mul_le_mul_left _ a)
#print axioms sumsetLength
end Rate7
