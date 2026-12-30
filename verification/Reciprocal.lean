import Std
set_option autoImplicit false
set_option maxRecDepth 60000
set_option maxHeartbeats 0
namespace Reciprocal

def f : List Nat := [1,21,39,55,69,81,91,99,105,109,111,111,109,105,99,91,81,69,55,39,21,1]
def g : List Nat := [2,93,74,8,0,40,65,127,95,53,51,51,53,95,127,65,40,0,8,74,93,2]
def sites := List.range 43
def eval (v : List Nat) (i : Nat) : Nat :=
  let x := 16^i % 173
  v.foldr (fun c r => (c+x*r)%173) 0
def word (i : Nat) : Nat := eval (if i < 22 then f else g) i
def hits (v : List Nat) : Nat := (sites.filter (fun i => eval v i == word i)).length

theorem symmetric :
    f.reverse = f ∧ g.reverse = g ∧ f.length = 22 ∧ g.length = 22 ∧ f ≠ g ∧
    16^43 % 173 = 1 ∧ 16 % 173 ≠ 1 := by decide +kernel
#print axioms symmetric

theorem counts :
    sites.all (fun i => (eval f i == eval g i) == (decide (i ≤ 8) || decide (35 ≤ i))) = true ∧
    hits f = 30 ∧ hits g = 30 ∧ 30*30 < 43*21 := by decide +kernel
#print axioms counts
end Reciprocal
