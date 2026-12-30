import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 65536

namespace Cycle

-- Cost of independent site constraints on the two shifted orders.
inductive Steps : Nat → Nat → Nat → Nat → Nat → Prop where
| start (a b : Nat) : Steps a b 0 a b
| left {a b l c d : Nat} : Steps a b l c d → Steps a b (l+1) (c+1) d
| right {a b l c d : Nat} : Steps a b l c d → Steps a b (l+1) c (d+1)

theorem orderSum {a b l c d : Nat} (h : Steps a b l c d) :
    c+d = a+b+l := by
  induction h with
  | start => rfl
  | left _ ih => rw [Nat.succ_add,ih]; rfl
  | right _ ih => rw [Nat.add_succ,ih]; rfl
#print axioms orderSum

private theorem cancel {a b c : Nat} (h : a+c = b+c) : a=b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.succ.inj h)

theorem balanced (c d e : Nat) (s : c+d=e+e) (x : c≤e) (y : d≤e) :
    c=e ∧ d=e := by
  have hx : c=e := by
    cases Nat.lt_or_ge c e with
    | inl v => exact False.elim (Nat.ne_of_lt (Nat.add_lt_add_of_lt_of_le v y) s)
    | inr v => exact Nat.le_antisymm x v
  rw [hx, Nat.add_comm] at s
  exact ⟨hx,cancel s⟩
#print axioms balanced

-- A portion of the cyclic walk. At a minimum, the difference
-- to any later endpoint is nonnegative, with or without a wrap.
theorem segment (e n start pre len count : Nat)
    (v : n*pre + e*(start+len) ≤ n*(pre+count) + e*start) :
    e*len ≤ n*count := by
  rw [Nat.mul_add, Nat.mul_add, ← Nat.add_assoc, Nat.add_assoc (n*pre) (n*count),
      Nat.add_comm (n*count), ← Nat.add_assoc] at v
  cases Nat.lt_or_ge (n*count) (e*len) with
  | inl w => exact False.elim (Nat.not_le_of_lt (Nat.add_lt_add_left w _) v)
  | inr w => exact w
#print axioms segment

-- Integer prefix counts. The accumulator stores R(j,i)
-- while stepping through the previous row.
def nextRow (cap : Nat) (row : List Nat) : List Nat :=
  let rec go : List Nat → Nat → Nat → List Nat
    | [], _, _ => []
    | h::t, i, s => s :: go t (i+1) (if i ≤ cap then s+h else s)
  go row 0 0

def count (n e l : Nat) : Nat :=
  let row := (List.range l).foldl (fun r i => nextRow (i*n/e) r) (List.replicate n 1)
  n * row.getLast?.getD 0

theorem deadlines :
    count 43 15 8 = 916674 ∧ 916674 < 145008513 ∧
    43 + 8 = 2*15 + 21 ∧ 28^2 < 43*21 ∧ 20*28 ≥ 13*43 ∧
    40^2 < 61*30 ∧ 20*40 ≥ 13*61 ∧ 2*(40-30) ≤ 61-40 ∧
    3*(40-30) > 61-40 := by decide +kernel
#print axioms deadlines

end Cycle
