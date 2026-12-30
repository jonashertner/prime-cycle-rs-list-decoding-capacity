import Std

set_option autoImplicit false
set_option maxRecDepth 30000
set_option maxHeartbeats 0

namespace Numeric

-- Rank test for a translated monomial basis, including truncation at m.
def cap (d : Nat) := min d 14
def c (r : Nat) := ((List.range r).map (fun d => cap d + 1)).sum
def b (r : Nat) := ((List.range r).map (fun d => d * (cap d+1))).sum
def localRow (d l : Nat) := min (48-l) ((cap d+1)-(d-l))
def rows (r : Nat) :=
  ((List.range r).map (fun d => ((List.range 48).map (localRow d)).sum)).sum

theorem interpolation :
    c 67 = 900 ∧ b 67 = 32710 ∧ rows 67 = 13615 ∧
    48*900*111 = (13615+32710/2)*160 := by decide +kernel
#print axioms interpolation

theorem assoc (a b c : Nat) : a*b*c = a*(b*c) := by
  induction c with
  | zero => rfl
  | succ c ih => rw [Nat.mul_succ, Nat.mul_succ b c, Nat.mul_add, ih]
#print axioms assoc

theorem distrib (a b c : Nat) : (a+b)*c = a*c + b*c := by
  rw [Nat.mul_comm, Nat.mul_add, Nat.mul_comm c a, Nat.mul_comm c b]
#print axioms distrib

theorem cancelStrict (a : Nat) {b c : Nat} (h : a*b < a*c) : b < c := by
  cases Nat.lt_or_ge b c with
  | inl w => exact w
  | inr w => exact False.elim (Nat.not_lt_of_ge (Nat.mul_le_mul_left a w) h)
#print axioms cancelStrict

theorem strict (A k p : Nat) (h : 111*p ≤ 160*A) (d : 2*k < p) :
    13615*p+32710*k < 43200*A := by
  have u := Nat.mul_le_mul_left 270 h
  rw [← assoc, ← assoc] at u
  have v := Nat.mul_lt_mul_of_pos_left d (show 0 < 16355 by decide +kernel)
  have w := Nat.add_lt_add_left v (13615*p)
  rw [←assoc, ←distrib] at w
  exact Nat.lt_of_lt_of_le w u
#print axioms strict

theorem rounding (n : Nat) (h : 103 ≤ n) :
    48320*n+25600 < 479*n*n := by
  have a := Nat.mul_le_mul_left 479 h
  have b := Nat.mul_le_mul_left 1017 h
  have c : 25600 < 1017*n := Nat.lt_of_lt_of_le (by decide +kernel) b
  have d := Nat.add_lt_add_left c (48320*n)
  rw [←distrib] at d
  exact Nat.lt_of_lt_of_le d (Nat.mul_le_mul_right n a)
#print axioms rounding

theorem tripleCap (p k A g : Nat) (h : 3*A ≤ p+2*k+g) (d : 2*k < p)
    (b : g ≤ 7) (t : 103 ≤ p) : 160*A < 111*p := by
  have a := Nat.mul_le_mul_left 13 t
  have c : 160*7 < 13*p := Nat.lt_of_lt_of_le (by decide +kernel) a
  have j := Nat.le_trans h (Nat.add_le_add (Nat.add_le_add_left (Nat.le_of_lt d) p) b)
  have z := Nat.mul_le_mul_left 160 j
  rw [Nat.mul_add, ← Nat.two_mul, ← assoc, ←assoc] at z
  have v := Nat.lt_of_le_of_lt z (Nat.add_lt_add_left c (160*2*p))
  rw [← distrib] at v
  apply cancelStrict 3
  rw [← assoc, ← assoc]
  exact v
#print axioms tripleCap

-- Bound a potential overflow and the numerical margins in the window test.
theorem modularLimit :
    2*6000 + 6000*(2*6000) < 2^32 ∧ 6000*(2*6000)*6000 < 2^64 ∧
    (2*6000+6000*(2*6000))*2^32 < 2^64 ∧
    4097*9*1000 < 3*2^26 ∧ 128*128*8 < 3*2^26 ∧
    4*4097*9*8 < 3*2^26 := by decide +kernel
#print axioms modularLimit
end Numeric

namespace Count
-- Number of d-subsets out of gap+d objects.
def choose (gap : Nat) : Nat → Nat
  | 0 => 1
  | j+1 => choose gap j * (gap+j+1) / (j+1)
def test (e d b A : Nat) : Bool :=
  3 ≤ b && b ≤ d && d ≤ 2498 && 2498+3*d ≤ 4999+b &&
  (4999^e-1)^(b-1) < choose (4999-b-d) d &&
  (4999+2*2498+b)/3 == A

theorem separation :
    (4999+2*2498+4)/3 = 3333 ∧
    test 2 878 135 3376 = true ∧
    test 3 863 90 3361 = true ∧
    test 4 856 67 3354 = true := by decide +kernel
#print axioms separation
end Count
