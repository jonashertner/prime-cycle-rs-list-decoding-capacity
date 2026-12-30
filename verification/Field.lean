import Std

set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0

namespace FieldExamples

-- Binary digits encode coefficients in F₂[a] modulo a⁵+a²+1.
def add32 (x y : Nat) : Nat :=
  (x+y)%2 + 2*((x/2+y/2)%2) + 4*((x/4+y/4)%2) +
  8*((x/8+y/8)%2) + 16*((x/16+y/16)%2)

def timesA (x : Nat) : Nat :=
  if x < 16 then 2*x else add32 ((2*x)%32) 5

-- Tables in base 32. Their recurrence and inverse are checked below.
def powerA (i : Nat) := 26123046934389750782758618732681130701236736065 / 32^(i%31) % 32
def exponentA (v : Nat) := 719976087585702537242947323940304841317326324736 / 32^v % 32

def step (i : Nat) : Bool :=
  let v := powerA i
  (0 < v) && (v < 32) && (exponentA v == i) && (timesA v == powerA (i+1))

def eval32At (i j : Nat) : List Nat → Nat
  | [] => 0
  | c::cs =>
    let term := if c == 0 then 0 else powerA (i*j + exponentA c)
    add32 term (eval32At i (j+1) cs)

def eval32 (i : Nat) := eval32At i 0

def eval107 (x : Nat) : List Nat → Nat
  | [] => 0
  | c::cs => (c+x*eval107 x cs)%107

-- Structurally recursive site-match counter (zero GetElem?/panic axioms on Lean 4.24.0 and 4.37.1).
def hitsAt (ev : Nat → List Nat → Nat) (site : Nat → Nat) (coeffs : List Nat) :
    Nat → List Nat → Nat
  | _, [] => 0
  | i, w :: ws => (if ev (site i) coeffs == w then 1 else 0) + hitsAt ev site coeffs (i + 1) ws

def hits (ev : Nat → List Nat → Nat) (site : Nat → Nat)
    (word coeffs : List Nat) : Nat :=
  hitsAt ev site coeffs 0 word

def fullF : List Nat := [1,1,0,1,0,0,0,0,0,1,1]
def fullG : List Nat := [0,1,1,0,0,0,0,0,1,0,1,1]

def label (i : Nat) : Nat :=
  let f := eval32 i fullF
  let g := eval32 i fullG
  if f == 0 then (if g == 0 then 3 else 0)
  else if g == 0 then 1 else if f == g then 2 else 3

def count (j : Nat) : Nat := ((List.range 31).filter (fun i => label i == j)).length

theorem full31 :
    powerA 0 = 1 ∧ powerA 31 = 1 ∧ (List.range 31).all step = true ∧
    (fullF ++ fullG).all (fun v => v < 32) = true ∧
    fullF.length ≤ 12 ∧ fullG.length ≤ 12 ∧
    count 0 = 10 ∧ count 1 = 10 ∧ count 2 = 11 ∧ count 3 = 0 ∧
    27*11 < 11*31 ∧ 3*10 < 31 := by decide +kernel
#print axioms full31

-- Trace(x) and Trace(a*x) divided by x*(x+a).
def first31 : List Nat := [18,27,31,15,21,24,12,20,10,5,16,8,4,2,1]
def second31 : List Nat := [1,16,8,12,6,3,19,15,21,24,12,6,3,19,27]
def word31 : List Nat :=
  [0,0,0,0,0,31,0,0,0,2,16,31,18,0,0,0,0,16,0,0,18,2,0,0,0,0,0,0,0,0,0]

theorem three31 :
    (word31 ++ first31 ++ second31).all (fun v => v < 32) = true ∧
    first31.length = 15 ∧ second31.length = 15 ∧ word31.length = 31 ∧
    first31.head? = some 18 ∧ second31.head? = some 1 ∧
    hits eval32 id word31 [] = 23 ∧
    hits eval32 id word31 first31 = 22 ∧
    hits eval32 id word31 second31 = 22 ∧
    22^2 > 14*31 ∧ 10*22 > 7*31 ∧ (31+14)/2 = 22 := by decide +kernel
#print axioms three31

def site53 (i : Nat) := 4^i % 107
def first53 : List Nat :=
  [26,4,14,94,12,55,10,33,1,32,103,89,57,14,10,105,62,33,91,32,45,75,54,18,60,48]
def second53 : List Nat :=
  [15,73,15,71,24,71,30,43,58,64,28,37,24,24,106,93,69,2,82,27,22,18,69,103,79,49]
def word53 : List Nat :=
  [0,0,106,0,0,0,0,0,0,0,67,59,80,0,0,0,0,0,0,86,0,0,0,0,0,0,0,0,0,0,0,
   0,64,0,66,0,18,0,18,0,0,0,44,0,54,82,0,0,29,104,79,0,78]

theorem three53 :
    site53 53 = 1 ∧ (List.range 52).all (fun i => site53 (i+1) != 1) = true ∧
    (word53 ++ first53 ++ second53).all (fun v => v < 107) = true ∧
    first53.length = 26 ∧ second53.length = 26 ∧ word53.length = 53 ∧
    first53.head? = some 26 ∧ second53.head? = some 15 ∧
    hits eval107 site53 word53 [] = 37 ∧
    hits eval107 site53 word53 first53 = 38 ∧
    hits eval107 site53 word53 second53 = 37 ∧
    37^2 > 25*53 ∧ 3*37 > 53+2*25 := by decide +kernel
#print axioms three53

-- Trial divisors 2 through 724 and the parameter inequalities.
theorem parameters19 :
    2^19 = 524287+1 ∧ 724^2 ≤ 524287 ∧ 524287 < 725^2 ∧
    (List.range 723).all (fun i => 524287 % (i+2) != 0) = true ∧
    4*131072 = 524287+1 ∧ 3*174763 = 524287+2 ∧
    27*174763 < 11*524287 ∧ (524287-3)/2 = 262142 ∧
    3*131072-2 = 393214 ∧ (524287+262142)/2 = 393214 ∧
    393214^2 > 524287*262142 ∧ 10*393214 > 7*524287 := by decide +kernel
#print axioms parameters19

end FieldExamples
