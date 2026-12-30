import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 65536

namespace Field7

-- Polynomial basis with relation X^4 = X+1. A coefficient is four bits.
def sx (a b : Nat) :=
  (a+b)%2 + 2*((a/2+b/2)%2) + 4*((a/4+b/4)%2) + 8*((a/8+b/8)%2)
local infixl:60 " ⊻ " => sx

def twiceF (a : Nat) := if a < 8 then 2*a else (2*a) ⊻ 19

def mu (a b : Nat) :=
  (if b % 2 = 1 then a else 0) ⊻
  (if b / 2 % 2 = 1 then twiceF a else 0) ⊻
  (if b / 4 % 2 = 1 then twiceF (twiceF a) else 0) ⊻
  (if b / 8 % 2 = 1 then twiceF (twiceF (twiceF a)) else 0)

def val (x : Nat) : List Nat → Nat
  | [] => 0
  | c::cs => c ⊻ mu x (val x cs)

def cover (x : Nat) :=
  let a := if x = 16 then 0 else val x [0,13,11,9,14,1,0]
  let b := if x = 16 then 7 else val x [6,5,13,9,0,13,7]
  decide (a=0 ∨ b=0 ∨ a=b) && decide (a≠0 ∨ b≠0)

def triple (x : Nat) := mu x (mu x x)

def four (z : Nat) :=
  let w := z ⊻ mu (mu z z) (mu z z)
  let L := [0,1,6,7]
  L.contains w && L.all (fun a =>
    let y := mu a (mu w w) ⊻ mu (mu a a) w ⊻ triple a ⊻ 1
    (y == triple w) == (a != w))

theorem localTable :
    (List.range 17).all cover = true ∧
    (List.range 16).all four = true := by decide +kernel
#print axioms localTable

def test (p v j w err A D : Nat) : Prop :=
  let k := (p-3)/2
  let c := p/256-err
  let n := 15*p/256-err
  let s := k+8*c-8*w
  let m := 8*v
  ((List.range (2*v)).all (fun i =>
    let y := 16^i*j % p
    decide ((p-w)/2 ≤ y ∧ y ≤ (p+w)/2))) = true ∧
  2^m % p = 1 ∧ 2^(4*v) % p ≠ 1 ∧ 2^8 % p ≠ 1 ∧
  288*p^2 < 2^m ∧ 2^m < p^3 ∧
  p < err^2 ∧ 0<c ∧ 0<s ∧ s<n ∧
  6*w = D+5*c ∧ 172*D+70 < 65*p ∧
  8*w+s = k+8*c ∧ 12*n+s+(n-s)/4 = A ∧
  719*p < 1000*A ∧ (k+1)*p < A^2 ∧ p+3*k < 4*A

instance instTest (p v j w err A D : Nat) : Decidable (test p v j w err A D) :=
  by unfold test; infer_instance

theorem length184 :
    test 291280009243618888211558641 23
    136001801693588573749909256 19276405856441740711740129
    17066927352152 209471497053866589408714012
    109969372458196347496819534 := by decide +kernel
#print axioms length184

theorem length296 :
    test 20988936657440586486151264256610222593863921 37
    11111789995114481708745623874333861869181417 1388973749389450576289421899334500500161249
    4581368426293675247203 15094238167193169934436592072894274559351572
    7923902327246067002951796358126552967167109 := by decide +kernel
#print axioms length296

end Field7
