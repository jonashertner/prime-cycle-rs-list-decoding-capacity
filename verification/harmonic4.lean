import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 20000

namespace StripChain

-- Exponential margins after taking 3 < pi < 4 and log(2J) <= 2 eta H.
-- Also includes the disk discard constant and the vertex threshold.
theorem edgeMargins :
    1000 > 9*4+1+4+950 ∧
    2*256*4 < 64^2 ∧
    (20-3)*3 > 20+2 ∧
    20*3 = 15*4 ∧
    2*4+1 < 15 ∧
    3*2000 > 4*1000 ∧
    1001 > 1000 := by decide +kernel
#print axioms edgeMargins

-- Parent, ladder, tail and final retained fractions after clearing denominators.
theorem ladderMargins :
    2^14/8 > 2^14/128 + 32 + 2^14/64 + 2^14/32 ∧
    6*16*2^12 < (20*128)^3 ∧
    8*(2^4+1)*64 < 2^16 ∧
    1+1+4 < 8 ∧
    1*4+2 ≤ 32 := by decide +kernel
#print axioms ladderMargins

-- The middle block contradiction after rescaling frequencies by 4M, with integer bounds.
-- w is b-2, the budget is <= 4M, and the discrepancy costs 1 unit.
private theorem assoc (a b c : Nat) : a*b*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b c, Nat.mul_add, ih]

private theorem distrib (a b c : Nat) : (a+b)*c=a*c+b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

theorem middleBlock (M w budget mismatch : Nat)
    (hw : M ≤ w) (hpos : 0 < w)
    (hb : budget ≤ 4*M) (hgap : budget+75 ≤ mismatch) :
    budget*(w+2) < mismatch*w := by
  have h := Nat.le_trans hb (Nat.mul_le_mul_left 4 hw)
  have z := Nat.mul_le_mul_left 2 h
  have q := Nat.mul_lt_mul_of_pos_right (show 2*4 < 75 by decide +kernel) hpos
  rw [assoc] at q
  have endgap := Nat.lt_of_le_of_lt z q
  rw [Nat.mul_comm 2 budget] at endgap
  have t := Nat.add_lt_add_left endgap (budget*w)
  rw [←Nat.mul_add, ←distrib] at t
  exact Nat.lt_of_lt_of_le t (Nat.mul_le_mul_right w hgap)
#print axioms middleBlock

def phaseCheck (s d : Nat) : Bool :=
  let M := 2^s
  let b := M^(16*d)+1
  let H := M^(24*d)
  let R := 20*M*H
  let logBound := 9+64*s*d
  decide ((2*R)^2 ≤ M^(52*d) ∧
     128*H^2*b ≤ 2^logBound ∧ logBound ≤ M^d ∧
     (b*4*logBound+3*b)*256*M^3 < H ∧
     3+20*s*d ≤ M^2 ∧ 8*(16*d*s+4)*M^(15*d) < b-2 ∧
     (10*d+10)*M^(3*d) < M^(5*d) ∧
     16*d*M^3 < M^(4*d) ∧
     (3+14*s*M)^2 ≤ M^3 ∧ (12*16)^2 < M ∧
     2*(3*d+1) < M^d ∧ 160*d*d ≥ 2*(60*d*d+20*d*d) ∧
     4*(8*M^2+2) < M^3)

theorem finitePhaseMargins :
    [16,17,20,32,60].all (fun s =>
      [1,2,4,9,16].all (fun d => phaseCheck s d)) = true :=
    by decide +kernel
#print axioms finitePhaseMargins

end StripChain
