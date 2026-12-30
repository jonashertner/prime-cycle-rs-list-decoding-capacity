import Std
set_option autoImplicit false
namespace Pivot6

-- a is the smaller block. x and y are pivot counts below a and b respectively.
theorem twice (a b e x y : Nat)
    (u : x+e ≤ a) (v : y+e ≤ b) (l : a ≤ x+y) : e+e ≤ b := by
  have k := Nat.add_le_add u v
  rw [← Nat.add_assoc, Nat.add_right_comm x e y, Nat.add_assoc] at k
  have h := Nat.le_trans (Nat.add_le_add_right l (e+e)) k
  cases Nat.lt_or_ge b (e+e) with
  | inl w => exact False.elim (Nat.not_le_of_lt (Nat.add_lt_add_left w a) h)
  | inr w => exact w

theorem contact (a b e x y d t : Nat)
    (u : x+e ≤ a) (v : y+e ≤ b) (l : a ≤ x+y) (m : t ≤ d+d+d) :
    e*t ≤ (a+b)*d := by
  have h : e+(e+e) ≤ a+b := Nat.add_le_add (Nat.le_trans
    (Nat.le_add_left e x) u) (twice a b e x y u v l)
  have k := Nat.mul_le_mul_right d h
  rw [Nat.mul_comm (e+(e+e)) d, Nat.mul_add, Nat.mul_add, Nat.mul_comm d e] at k
  apply Nat.le_trans (Nat.mul_le_mul_left e m)
  rw [Nat.mul_add, Nat.mul_add, Nat.add_assoc]
  exact k

theorem cells : (7*12+9)%31 = 0 ∧ (17*16^2)%37 = 97%37 ∧
    155463624%31 ≠ 0 ∧ 96889010407%31 ≠ 0 ∧
    5953107272711420%37 ≠ 0 ∧ 210161316140106903%37 ≠ 0 := by decide +kernel

#print axioms twice
#print axioms contact
#print axioms cells
end Pivot6
