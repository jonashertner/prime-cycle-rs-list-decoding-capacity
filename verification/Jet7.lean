import Std

set_option autoImplicit false
namespace Jet7

private theorem addmul (a b c : Nat) : (a+b)*c=a*c+b*c := by
  rw [Nat.mul_comm (a+b) c,Nat.mul_add,Nat.mul_comm c a,Nat.mul_comm c b]
private theorem massoc (a b c : Nat) : (a*b)*c=a*(b*c) := by
  induction c with
  | zero => rw [Nat.mul_zero, Nat.mul_zero, Nat.mul_zero]
  | succ i ih => rw [Nat.mul_succ, Nat.mul_succ b, Nat.mul_add, ih]
private theorem sqprod (a b : Nat) : (a*b)*(a*b)=(a*a)*(b*b) := by
  rw [massoc a b, ← massoc b a b, Nat.mul_comm b a,
      massoc a b b, massoc a a]
private theorem cancel {a b c : Nat} (v : a+b ≤ c+b) : a ≤ c := by
  cases Nat.lt_or_ge c a with
  | inl w => exact False.elim (Nat.not_le_of_lt (Nat.add_lt_add_right w b) v)
  | inr w => exact w

-- r = a+1. The two terms in the coefficient of s^2 cancel.
theorem contact (a T : Nat) :
    (a+1) * ((a+1)*a * (T*T)) = a * (((a+1)*T)*((a+1)*T)) := by
  rw [sqprod, ← massoc (a+1) ((a+1)*a), ← massoc a ((a+1)*(a+1)),
      Nat.mul_comm a ((a+1)*(a+1)), massoc (a+1) (a+1) a]

-- The leading coefficient at an endpoint of nonzero order.
theorem endpoint (a k : Nat) : (a+1)*(k*k) = a*(k*k)+k*k := by
  rw [addmul,Nat.one_mul]

-- Cross multiplication of two adjacent block means after clearing signs.
theorem meanGap (a r : Nat) :
    (a+1)*(r+2)+a*(2*(a+1)) =
    a*(r+2)+(a+1)*(2*a)+(r+2) := by
  rw [addmul a 1 (r+2), Nat.one_mul, Nat.add_right_comm,
      ← massoc a 2, Nat.mul_comm (a*2) (a+1), Nat.mul_comm a 2]

-- Zero count when the endpoint orders are added back.
theorem distinct (M r t z L d : Nat)
    (h : M+r+L+2*z ≤ 4*d+2) (v : r+t+z = 2*d) :
    M+L ≤ r+2*t+2 := by
  apply cancel (b := r + 2*z)
  have a : M+L+(r+2*z) = M+r+L+2*z := by
    rw [← Nat.add_assoc, Nat.add_right_comm M L r]
  have b : r+2*t+2+(r+2*z) = 4*d+2 := by
    rw [Nat.add_right_comm (r+2*t) 2, ← Nat.add_assoc (r+2*t),
        Nat.add_right_comm r (2*t) r, ← Nat.two_mul, ← Nat.mul_add,
        ← Nat.mul_add, v, ← massoc]
  rw [a,b]
  exact h

#print axioms contact
#print axioms endpoint
#print axioms meanGap
#print axioms distinct
end Jet7
