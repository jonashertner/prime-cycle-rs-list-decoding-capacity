import Std
set_option autoImplicit false
set_option maxRecDepth 30000
set_option maxHeartbeats 0

namespace Witness

-- Structurally recursive list indexing (zero GetElem?/panic axioms on Lean 4.24.0 and 4.37.1).
def nth : List Nat → Nat → Nat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, n + 1 => nth xs n

def trial (q m : Nat) : Bool :=
  (m+1)^2 > q && (List.range (m-1)).all (fun j => q % (j+2) != 0)

-- F7[a], a^3 = a + 5. Digits in increasing powers of a.
def add (a b : Nat) : Nat :=
  (a+b)%7 + 7*((a/7+b/7)%7) + 49*((a/49+b/49)%7)
def mul (x y : Nat) : Nat :=
  let a := x%7
  let b := x/7%7
  let c := x/49
  let d := y%7
  let e := y/7%7
  let f := y/49
  let g := b*f+c*e
  let h := c*f
  ((a*d+5*g)%7) + 7*((a*e+b*d+g+5*h)%7) + 49*((a*f+b*e+c*d+h)%7)

def u : List Nat :=
 [2,7,54,40,233,253,205,187,55,210,77,47,252,97,96,251,335,38,330,265,192,79,
  79,192,265,330,38,335,251,96,97,252,47,77,210,55,187,205,253,233,40,54,7,2]

theorem field :
    trial 7 2 = true ∧ trial 43 6 = true ∧
    (List.range 7).all (fun i => i^3 % 7 != (i+5)%7) = true ∧
    7^6 % 43 = 1 ∧ 7^3 % 43 ≠ 1 ∧ 7^2 % 43 ≠ 1 ∧
    7^6 > 43^3 ∧ nth u 0 = 2 ∧ nth u 1 = 7 ∧ nth u 43 = 2 ∧
    (List.range 42).all (fun i => add (nth u i) (nth u (i+2)) == mul 7 (nth u (i+1))) = true :=
  by decide +kernel
#print axioms field

def eval (x : Nat) : List Nat → Nat
  | [] => 0
  | c::cs => add c (mul x (eval x cs))
def a43 : List Nat := [69,195,63,53,1]
def b43 : List Nat := [314,75,194,232,1]
def c43 : List Nat := [279,148,190,206,1]

def good (i : Nat) : Bool :=
  let x := nth u i
  let a := eval x a43
  let b := mul 194 (eval x b43)
  (a == 0) == [1,2,3,12].contains i &&
  (b == 0) == [11,13,16,20].contains i &&
  (a == b) == [14,15,18,19].contains i

theorem projected :
    (List.range 22).all good = true ∧
    (List.range 5).all (fun i =>
       nth a43 i == add (mul 194 (nth b43 i)) (mul (add 1 (mul 6 194)) (nth c43 i))) = true ∧
    8+13=21 ∧ 3*8+13+3*2=43 ∧ 13+2*8+2=31 ∧ 31^2 > 43*22 ∧
    3*31 > 43 + 2*21 + 3 := by decide +kernel
#print axioms projected

def q := 926963
def root := 125642
def value (x : Nat) : List Nat → Nat
  | [] => 0
  | c::cs => (c+x*value x cs)%q
def hitsAt (f : List Nat) : Nat → List Nat → Nat
  | _, [] => 0
  | i, y :: ys => (if value (root^i%q) f == y then 1 else 0) + hitsAt f (i + 1) ys
def hits (w f : List Nat) : Nat := hitsAt f 0 w
def f : List Nat := [654656, 690467, 434423, 704231, 13000, 452977, 399051, 693755, 33262, 117663, 712483, 305168, 566326, 711278, 1]
def g : List Nat := [495269, 567748, 544527, 867464, 593231, 65047, 349565, 791402, 660483, 181131, 347854, 923809, 118044, 688480, 221650]
def w : List Nat := [0, 0, 0, 0, 0, 0, 0, 302921, 0, 0, 0, 0, 0, 0, 308007, 0, 337659, 534785, 0, 915990, 883664, 76812, 144532, 61967, 107916, 0, 0, 0, 0, 0, 0]

theorem split :
    trial q 963 = true ∧ trial 31 5 = true ∧ root^31 % q = 1 ∧
    1 < root ∧ root < q ∧ q > 31^4 ∧ w.length = 31 ∧
    f.length = 15 ∧ g.length = 15 ∧ nth f 0 ≠ nth g 0 ∧
    0 < nth f 0 ∧ 0 < nth g 0 ∧ (f++g++w).all (fun v => v < q) = true ∧
    hits w [] = 21 ∧ hits w f = 21 ∧ hits w g = 21 ∧
    21^2 > 31*14 := by decide +kernel
#print axioms split

end Witness
