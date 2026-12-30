import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 65536

namespace Finite6

-- Numerical core of the one-exception Plotkin bound.
theorem noGain (n M r gap score base : Nat)
    (eq : base = gap*gap) (rle : r ≤ M)
    (gain : gap + 2*M ≤ score + 2*r)
    (pair : score*score + 2*n*(r*r.pred) ≤ base)
    (n2 : 0 < n) (M2 : 1 < M) : False := by
  have h : gap ≤ score := Nat.le_of_not_gt (fun l =>
    Nat.not_lt_of_ge gain (Nat.lt_of_le_of_lt
      (Nat.add_le_add_left (Nat.mul_le_mul_left 2 rle) score)
      (Nat.add_lt_add_right l _)))
  have p : score*score ≤ gap*gap := Nat.le_trans
    (Nat.le_add_right _ _) (Nat.le_trans pair (Nat.le_of_eq eq))
  have z : score ≤ gap := Nat.le_of_not_gt (fun l =>
    Nat.not_lt_of_ge p (Nat.lt_of_le_of_lt (Nat.mul_le_mul_left gap (Nat.le_of_lt l))
      (Nat.mul_lt_mul_of_pos_right l (Nat.lt_of_le_of_lt (Nat.zero_le _) l))))
  have mr : 2*M ≤ 2*r :=
    Nat.le_of_not_gt (fun l => Nat.not_lt_of_ge gain
      (Nat.lt_of_le_of_lt (Nat.add_le_add_right z _) (Nat.add_lt_add_left l _)))
  have u : 1 < r := Nat.lt_of_lt_of_le M2
    (Nat.le_of_mul_le_mul_left mr (by decide))
  have u0 : 0 < r := Nat.lt_trans (by decide) u
  have pos : 0 < 2*n*(r*r.pred) := Nat.mul_pos
    (Nat.mul_pos (by decide) n2) (Nat.mul_pos u0 (show 1 ≤ r.pred from Nat.pred_le_pred u))
  have x : score*score < base := Nat.lt_of_lt_of_le (Nat.lt_add_of_pos_right pos) pair
  exact (Nat.not_lt_of_ge (Nat.le_trans (Nat.le_of_eq eq) (Nat.mul_le_mul h h))) x
#print axioms noGain

def p : Nat := 82280195167144119832390568177
def j : Nat := 38397507803356792723533715208
def w : Nat := 5485179560430534385323137761
def k : Nat := (p-3)/2
def err : Nat := 286845246025003
def c : Nat := p/256-err
def n : Nat := 15*p/256-err
def s : Nat := k + 6*c - 7*w

theorem lift :
    ((List.range 58).all (fun i =>
        let x := 16^i*j % p
        decide (j ≤ x ∧ x ≤ j+w))) = true ∧
    2^232 % p = 1 ∧ 2^116 % p ≠ 1 ∧ 2^8 % p ≠ 1 ∧
    2^232 > 10^12*p^2 ∧ 2^232 < p^3 ∧
    err^2 > p ∧ c>0 ∧ s>0 ∧ s ≤ n ∧
    7*w+s = k+6*c ∧
    c+8*n+9*(s/17) = 41363809944796048700211741989 ∧
    c+8*n+s = 43562531231754419738342953139 ∧
    c+9*n+s = 48383636417328983664526062990 ∧
    1000*(c+8*n+9*(s/17))>502*p ∧
    1000*(c+8*n+s)>529*p ∧
    1000*(c+9*n+s)>588*p := by decide +kernel
#print axioms lift

def bp : Nat := 57912614113275649087721
def bw : Nat := 28956747168901899573481
def bj : Nat := 1725930498991895
def be : Nat := 61606501917696
def bs : Nat := bw-(bp-3)/2
def ba : Nat := bp*257/512-be-bs

theorem bent :
    ((List.range 83).all (fun i =>
        let x := 2^i*bj % bp
        decide (bj ≤ x ∧ x ≤ bj+bw))) = true ∧
    2^83 = 167*bp+1 ∧ be^2 > 256^2*bp ∧
    0 < bs ∧ bs + be ≤ bp/256^2 ∧
    256*257/2 = 32896 ∧ ba = 29068977457207239098666 ∧
    50000*ba>25097*bp := by decide +kernel
#print axioms bent

def extremal (h : Nat) : Prop :=
    let p := 2*h*h-1
    let M := h*(h+1)/2
    let a := h*h+h-2
    let k := h*h-2
    let n := p-1
    (M*(2*a-n))^2 = n*M*(n-(M-1)*(n-2*k))

instance inst (h : Nat) : Decidable (extremal h) := by unfold extremal; infer_instance
theorem examples :
    extremal 2 ∧ extremal 4 ∧ extremal 8 ∧ extremal 64 ∧
    extremal 256 ∧ extremal 512 ∧ 512*513/2 = 131328 ∧
    715*143 > 257+714*127 := by decide +kernel
#print axioms examples

end Finite6
