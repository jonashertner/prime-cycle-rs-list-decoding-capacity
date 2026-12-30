import Std

set_option autoImplicit false
set_option maxRecDepth 20000
set_option maxHeartbeats 0

namespace Chirp

def good (m C B R a b : Nat) := decide ((2*R+B)*b < 2*m*C*a)

theorem ranks :
    good 128 49836075555 5288622894619 1604961860790 2 3 = true ∧
    good 80 26786249507702 1816611085846443 510793690806899 53 80 = true ∧
    good 240 13120213552540141488365781921 2670397882676969932297096315074
      704228137534119268524201050615 13 20 = true := by decide +kernel
#print axioms ranks

def coeff (i j : Nat) : Nat :=
  if i < 6 then (if j == 1 then 7 else 3)
  else if i < 12 then (if j == 1 then 166 else 109)
  else if j == 1 then 2 else 5

def symmetric (i : Nat) : Bool :=
  (List.range 3).all fun j =>
    coeff i j == coeff i (2-j) &&
    (List.range 2).all fun a =>
      (2*i+26-(i*j+a))%13 == (i*(2-j)+(1-a)+12)%13

theorem mirror :
    (List.range 13).all symmetric = true ∧
    (List.range 3).all (fun j => coeff 0 j % 53 == coeff 6 j % 53) = true ∧
    coeff 0 1 ≠ coeff 6 1 ∧ 5*5 < 13*2 ∧ 7*7 < 17*3 := by decide +kernel
#print axioms mirror

def eval (a b c d x : Nat) := (((d*x+c)*x+b)*x+a)%103
def site (i : Nat) := 64^i % 103
def fst (i : Nat) := eval 2 9 3 1 (site i)
def snd (i : Nat) := eval 7 6 4 5 (site i)
def word (i : Nat) := if i < 8 then fst i else snd i

theorem splitWitness :
    site 17 = 1 ∧ site 1 ≠ 1 ∧
    7 ≤ ((List.range 17).filter (fun i => fst i == word i)).length ∧
    7 ≤ ((List.range 17).filter (fun i => snd i == word i)).length := by decide +kernel
#print axioms splitWitness

end Chirp
