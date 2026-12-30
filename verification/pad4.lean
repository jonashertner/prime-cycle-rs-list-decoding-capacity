import Std

set_option autoImplicit false
set_option maxRecDepth 20000
set_option maxHeartbeats 0

namespace Ramification

private theorem assoc (a b c : Nat) : a*b*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b c, Nat.mul_add, ih]

private theorem distrib (a b c : Nat) : (a+b)*c = a*c + b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]

private theorem cancel (a : Nat) {b c : Nat} (h : b+a ≤ c+a) : b ≤ c := by
  cases Nat.lt_or_ge c b with
  | inl w => exact False.elim (Nat.not_le_of_lt (Nat.add_lt_add_right w a) h)
  | inr w => exact w

private theorem switch (a b c : Nat) : a*b*c = a*c*b := by
  rw [assoc, Nat.mul_comm b c, ←assoc]

private theorem times (a b x y : Nat) : (a*x)*(b*y) = (a*b)*(x*y) := by
  rw [←assoc, switch a x b, assoc]

-- g^2 + r^2 ≤ 2rg + 4rd is the relaxed midpoint bound.
-- 6d + 3g ≤ p + 6r comes from the three color sizes.
theorem combine (g r p d : Nat)
    (h : g*g+r*r ≤ 2*r*g+4*r*d)
    (b : 6*d+3*g ≤ p+6*r) :
    3*g*g ≤ 2*r*p+9*r*r := by
  have l := Nat.mul_le_mul_left 3 h
  rw [Nat.mul_add, Nat.mul_add, ←assoc, ←assoc, ←assoc, ←assoc, ←assoc, ←assoc] at l
  have u := Nat.mul_le_mul_right r b
  have v := Nat.mul_le_mul_left 2 u
  rw [distrib, distrib, Nat.mul_add, Nat.mul_add, switch 6 d r, switch 3 g r,
    ←assoc, ←assoc, ←assoc, ←assoc, Nat.mul_comm p r, ←assoc] at v
  rw [Nat.add_comm (3*2*r*g)] at l
  have w := Nat.le_trans l v
  rw [←assoc 2 (6*r), ←assoc 2 6] at w
  apply cancel (3*r*r)
  rw [Nat.add_assoc, ←distrib, ←distrib]
  exact w
#print axioms combine

theorem cutoff (g r p b c t : Nat)
    (h : 3*g*g ≤ 2*r*p+9*r*r)
    (f : t*r ≤ p) (pos : 0<p)
    (n : (t*2+9)*(b*b) < t*t*3*(c*c)) :
    b*g < c*p := by
  cases Nat.lt_or_ge (b*g) (c*p) with
  | inl v => exact v
  | inr v =>
    have vg := Nat.mul_le_mul v v
    rw [times c c p p, times b b g g] at vg
    have x := Nat.mul_le_mul_right p f
    have y := Nat.mul_le_mul f f
    rw [times] at y
    have z := Nat.add_le_add (Nat.mul_le_mul_left (t*2) x) (Nat.mul_le_mul_left 9 y)
    rw [←distrib, assoc t r p, ←assoc (t*2), switch t 2 t, ←assoc 9, Nat.mul_comm 9 (t*t),
        assoc (t*t) 2, assoc (t*t) 9, ←assoc 2, ←assoc 9, ←Nat.mul_add] at z
    have lo := Nat.mul_le_mul_left (t*t*3) vg
    rw [←assoc (t*t*3) (c*c), ←assoc (t*t*3) (b*b), switch (t*t) 3 (b*b), Nat.mul_comm (t*t) (b*b),
        assoc (b*b) (t*t) 3, assoc (b*b) (t*t*3), assoc (t*t) 3 (g*g), ←assoc 3 g] at lo
    have hi := Nat.mul_le_mul_left (b*b) (Nat.le_trans (Nat.mul_le_mul_left (t*t) h) z)
    rw [←assoc (b*b) (t*2+9), Nat.mul_comm (b*b) (t*2+9)] at hi
    exact False.elim (Nat.not_le_of_lt (Nat.mul_lt_mul_of_pos_right n (Nat.mul_pos pos pos))
      (Nat.le_trans lo hi))
#print axioms cutoff

theorem half (g r p : Nat) (h : 3*g*g ≤ 2*r*p+9*r*r) (f : 50*r ≤ p) (pos : 0<p) :
    1000*g < 121*p := cutoff g r p 1000 121 50 h f pos (by decide +kernel)
#print axioms half

theorem full (g r p : Nat) (h : 3*g*g ≤ 2*r*p+9*r*r) (f : 24*r ≤ p) (pos : 0<p) :
    27*g < 5*p := cutoff g r p 27 5 24 h f pos (by decide +kernel)
#print axioms full

end Ramification
