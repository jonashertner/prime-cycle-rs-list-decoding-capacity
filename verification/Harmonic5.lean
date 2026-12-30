import Std

set_option autoImplicit false
set_option maxHeartbeats 0

namespace Harmonic5

-- Twice a translated Fourier phase k*d*u with u=1/(2*d*k).
theorem halfTurn (d k : Nat) : 2*(d*k) = 2*d*k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [Nat.mul_succ, Nat.two_mul, Nat.mul_succ, ←ih,
        Nat.two_mul, Nat.two_mul, Nat.add_assoc, Nat.add_assoc,
        ←Nat.add_assoc d, Nat.add_comm d (d*k), Nat.add_assoc]
#print axioms halfTurn

-- If a shear changes the sign of a correlation to within an error,
-- that error pays for twice the absolute correlation (take x nonnegative).
theorem cancellation (x error : Nat) (h : x+x ≤ error) :
    2*x ≤ error := by
  rw [Nat.two_mul]
  exact h
#print axioms cancellation

-- A telescoping bound for a sequence of strict-loss rounds.
def Spend (cost : Nat) : Nat → Nat → List Nat → Prop
  | _, _, [] => True
  | start, cap, e :: t =>
    e + cost ≤ start ∧ e ≤ cap ∧ Spend cost e cap t

theorem telescope (cost cap start : Nat) (es : List Nat)
    (h : Spend cost start cap es) : es.length * cost ≤ start := by
  induction es generalizing start with
  | nil =>
    change 0 * cost ≤ start
    rw [Nat.zero_mul]
    exact Nat.zero_le _
  | cons a es ih =>
    have hs : a + cost ≤ start ∧ a ≤ cap ∧ Spend cost a cap es := h
    have v := Nat.add_le_add_right (ih a hs.2.2) cost
    rw [List.length_cons, Nat.succ_mul]
    exact Nat.le_trans v hs.1
#print axioms telescope

theorem constants :
    3*2000^2 < 10^9 ∧
    2*10^9*65536^2+1 < 2^64 ∧
    2*8*2+1 ≤ 40 ∧
    40 ≤ 7^2 ∧
    2*2+4 ≤ 8 ∧
    (200*65536*(10000*65536*2))^5*11*65536^2 <
      (100000*65536*(10000*65536*2)*5)^25 := by
  decide +kernel
#print axioms constants

end Harmonic5
