import Std

set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 20000

namespace Descent

-- Each side pays at most one bit for its own representative.
-- More than one failure only increases the cost.
def bonus (c d e m : Nat) : Nat :=
  if c+d+e = 0 then m else 0

theorem score (x y c d e m : Nat) (hm : m ≤ 1) :
    x+y+m ≤ x+y+bonus c d e m+(c+d+e) := by
  unfold bonus
  cases h : c+d+e with
  | zero => exact Nat.le_refl _
  | succ a =>
    have u : m ≤ a.succ := Nat.le_trans hm (Nat.succ_le_succ (Nat.zero_le _))
    exact Nat.add_le_add_left u _
#print axioms score

def credit (z : Nat × Nat × Nat × Nat × Nat × Nat) : Nat :=
  let (w,x,y,c,d,e) := z
  w * (x+y+bonus c d e 1+(c+d+e))

def want (z : Nat × Nat × Nat × Nat × Nat × Nat) : Nat :=
  let (w,x,y,_,_,_) := z
  w * (x+y+1)

theorem weighted (rows : List (Nat × Nat × Nat × Nat × Nat × Nat)) :
    (rows.map want).sum ≤ (rows.map credit).sum := by
  induction rows with
  | nil => exact Nat.le_refl _
  | cons z tail ih =>
    obtain ⟨w,x,y,c,d,e⟩ := z
    rw [List.map_cons, List.map_cons, List.sum_cons, List.sum_cons]
    exact Nat.add_le_add (Nat.mul_le_mul_left w (score x y c d e 1 (Nat.le_refl _))) ih
#print axioms weighted

theorem thirdUnit :
    1+1+bonus 0 0 0 1=3 ∧
    2+0 < 1+1+1 ∧
    3*20000=4*15000 ∧
    2*10000=20000 ∧
    4*25 < 3*64 ∧
    8*8=64 ∧
    80=77+3 ∧
    40=39+1 := by decide +kernel
#print axioms thirdUnit

private theorem dist (a b c : Nat) : (a+b)*c=a*c+b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

-- A branch can split at most twice at 13/20 agreement.
-- loss is p-A and gap is A-k. Inputs correspond to
-- 20(p-A)<=7p and 3p<20(A-k).
theorem branching (p loss gap : Nat)
    (hl : 20*loss ≤ 7*p) (hg : 3*p < 20*gap) :
    loss < gap + gap + gap := by
  have h1 := Nat.add_lt_add hg hg
  have h2 := Nat.add_lt_add h1 hg
  rw [←Nat.mul_add 20, ←Nat.mul_add 20, ←dist 3 3, ←dist (3+3) 3] at h2
  have h3 := Nat.mul_le_mul_right p (show 7 ≤ 3+3+3 by decide +kernel)
  have h4 := Nat.lt_of_le_of_lt (Nat.le_trans hl h3) h2
  cases Nat.lt_or_ge loss (gap+gap+gap) with
  | inl y => exact y
  | inr y => exact False.elim (Nat.not_le_of_lt h4 (Nat.mul_le_mul_left 20 y))
#print axioms branching

theorem lowOrder :
    (2*3802+9180)*160 < 2*22*550*111 ∧
    (2*12803+32508)*100 < 2*23*1831*69 ∧
    (2*117403+315402)*200 < 2*31*12956*137 ∧
    30^2 < 21*43 ∧
    4861>4859 := by decide +kernel
#print axioms lowOrder

end Descent
