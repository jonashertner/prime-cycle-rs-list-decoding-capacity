import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace Strip

-- Structurally recursive list indexing (zero GetElem?/panic axioms on Lean 4.24.0 and 4.37.1).
def nth : List Nat → Nat → Nat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, n + 1 => nth xs n

-- Check the cosine recurrence without signed arithmetic.
def E (k : Nat) : Nat := nth [1,1,5,61,1385,50521,2702765,199360981] k
def fac : Nat → Nat
 | 0 => 1
 | n+1 => (n+1)*fac n
def cosTerm (k j : Nat) : Nat :=
  E (k-j) * (fac (2*k) / (fac (2*j)*fac (2*(k-j))))
def recOK (k : Nat) : Bool :=
  let add := fun (a j : Nat) => a + cosTerm k j
  let js := List.range (k+1)
  (js.filter (fun j => j%2 == 0)).foldl add 0 ==
  (js.filter (fun j => j%2 == 1)).foldl add 0

theorem secant : E 0 = 1 ∧ ((List.range 7).all (fun k => recOK (k+1))) = true :=
  by decide +kernel
#print axioms secant

def n : Nat := 2^30
def moment (k : Nat) : Nat :=
  if k == 0 then 5775 else if k == 3 then 770 else if k == 6 then 1286 else 0

def upper (a T k : Nat) : Nat :=
  moment k * n * T^2 + 5775*(2*k)*(6*T^2 + 4*n + E k * a^k * n * T)

def check (a T d : Nat) (w : List Nat) : Bool :=
  let sum := w.foldl (· + ·) 0
  let den := 5775 * n * T^2 * sum^2
  let js := List.range w.length
  let top := js.foldl (fun u i =>
    u + nth w i * js.foldl (fun v j =>
      v + nth w j * upper a T (i-j+(j-i))) 0) 0
  w.length ≤ 8 && 4*n*(w.length-1) < T^2 &&
  sum > 0 && 10000*top + 2*d*den < 10000*den

def seven : List Nat := [6,10,10,10,10,10,6]
def eight : List Nat := [6,8,9,8,8,9,8,6]

theorem cubic : check 1 (10^8) 4092 seven = true ∧
    4092*27*10^16 > 11*10000*10^16 + 27*10000 := by decide +kernel
#print axioms cubic
theorem sixth : check 4 (3*10^11) 4082 seven = true ∧
    4082*27*(3*10^11)^2 > 11*10000*(3*10^11)^2 + 27*10000 := by decide +kernel
#print axioms sixth
theorem sixthStrong : check 4 (2*10^14) 4179 eight = true ∧
    4179*12*(2*10^14)^2 > 5*10000*(2*10^14)^2 + 12*10000 := by decide +kernel
#print axioms sixthStrong

theorem windowMargins :
    1025*5*1000 < 3*2^23 ∧
    1000*8 > 8*6*8 + 6*1000 ∧
    1024*11-1 > 288*3*11 ∧
    3*50*8 ≤ 5*48*5 ∧
    1*64 + 4*250 + 1*250 < 16*250 ∧
    1+4 < 8 ∧
    4*(2^(2*4+23)*(4+8)^2)*(4+8)+1 = 14843406974977 ∧
    ((List.range 6).all (fun i => decide (3 ≤ i+1+(6-(i+1)+2)/3))) = true :=
    by decide +kernel
#print axioms windowMargins

end Strip

namespace Strip

-- D+e ≤ 4q+1-g when n=2D+g, β+2q ≤ D, e+n ≤ p+β.
-- This contradiction proves gcd propagation with arbitrary erasures.
theorem cancel6 (a b c : Nat) (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.le_of_succ_le_succ h)
#print axioms cancel6
theorem omission (q g d b e : Nat)
    (hb : b + 2*q ≤ d) (he : e + (d + d + g) ≤ 6*q + 1 + b)
    (hg : q + 1 < g) : d + e < 3*q := by
  have a := Nat.add_le_add_right he (2*q)
  rw [Nat.add_assoc (6*q + 1)] at a
  have z := Nat.le_trans a (Nat.add_le_add_left hb (6*q+1))
  rw [Nat.add_left_comm e (d+d) g, Nat.add_right_comm (d+d) (e+g) (2*q),
      Nat.add_assoc d d (2*q), Nat.add_right_comm d (d+2*q) (e+g),
      ←Nat.add_assoc (d+(e+g)) d (2*q), Nat.add_right_comm (d+(e+g)) d (2*q),
      ←Nat.add_assoc d e g] at z
  have y := cancel6 _ _ _ z
  have c := Nat.lt_of_lt_of_le (Nat.add_lt_add_right (Nat.add_lt_add_left hg (d+e)) (2*q)) y
  rw [←Nat.add_assoc (d+e) q 1, Nat.add_right_comm (d+e+q) 1 (2*q), Nat.add_assoc (d+e) q (2*q)] at c
  have h : q + 2*q = 3*q := by rw [Nat.add_comm, ←Nat.succ_mul]
  rw [h] at c
  have u := Nat.lt_of_add_lt_add_right c
  have v : 6*q = 3*q + 3*q := by
    rw [Nat.mul_comm 6 q, Nat.mul_comm 3 q, ←Nat.mul_add]
  rw [v] at u
  exact Nat.lt_of_add_lt_add_right u
#print axioms omission

def transfer (a den c idx p : Nat) : Bool :=
  27 * a * p * (4*c*(p-1)) >
  27 * den * (4*c*(p-1)+idx*p*p) + 11 * den * p * (4*c*(p-1))
theorem transferMargins :
    transfer 63 128 3 1 1000 = true ∧
    transfer 63 128 9 3 1000 = true ∧
    transfer 4092 10000 144 1 (10^6) = true ∧
    transfer 4179 10000 72 3 (10^6) = true :=
    by decide +kernel
#print axioms transferMargins

end Strip
