import Std

set_option autoImplicit false
set_option maxHeartbeats 0

namespace JetGap

private theorem assoc (a b c : Nat) : a*b*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b c, Nat.mul_add, ih]

private theorem distrib (a b c : Nat) : (a+b)*c = a*c + b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem cancel (a : Nat) {b c : Nat} (h : b+a < c+a) : b < c := by
  cases Nat.lt_or_ge b c with
  | inl w => exact w
  | inr w => exact False.elim (Nat.not_le_of_lt h (Nat.add_le_add_right w a))

private theorem switch (a b c : Nat) : a*b*c = a*c*b := by
  rw [assoc, Nat.mul_comm b c, ←assoc]

-- Write a=l-h+1, b=h-1, t=M-m+1, u=m-1 and v=2d.
theorem incidence (a b t u v g p : Nat)
    (h : a*t ≤ (a+b)*v) (e : t+u = v+g) (z : v+g ≤ p) (pos : 0<p) :
    (a+b)*g < (b+1)*p + (a+b)*(u+1) := by
  have ub : t ≤ p := Nat.le_trans (Nat.le_add_right t u)
    (Nat.le_trans (Nat.le_of_eq e) z)
  have le := Nat.add_le_add h (Nat.mul_le_mul_left b ub)
  rw [←distrib] at le
  apply cancel ((a+b)*v)
  rw [Nat.add_comm ((a+b)*g), ← Nat.mul_add, ← e, Nat.mul_add]
  rw [Nat.add_comm _ ((a+b)*v), ← Nat.add_assoc, Nat.succ_mul, Nat.mul_succ,
      ← Nat.add_assoc ((a+b)*v) (b*p) p]
  exact Nat.add_lt_add_of_lt_of_le (Nat.lt_of_le_of_lt le
    (Nat.lt_add_of_pos_right pos)) (Nat.le_add_right _ _)

-- K*h = 6*l and K*l ≤ p.
theorem scale (K l h p g : Nat) (d : l*g < h*p + l*l) (e : K*h = 6*l)
    (b : K*l ≤ p) (positive : 0<K) : K*g < 7*p := by
  have x := Nat.mul_lt_mul_of_pos_left d positive
  rw [←assoc, Nat.mul_comm K l, assoc, Nat.mul_add, ←assoc K h, e, switch 6 l p,
      ← assoc K l l, ← distrib] at x
  have y := Nat.lt_of_lt_of_le x (Nat.mul_le_mul_right l
    (Nat.add_le_add_left b (6*p)))
  rw [Nat.mul_comm l, ←Nat.succ_mul] at y
  cases Nat.lt_or_ge (K*g) (7*p) with
  | inl u => exact u
  | inr u => exact False.elim (Nat.not_le_of_lt y (Nat.mul_le_mul_right l u))

#print axioms incidence
#print axioms scale
end JetGap
