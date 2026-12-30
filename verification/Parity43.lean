import Std
set_option autoImplicit false
set_option maxRecDepth 30000
set_option maxHeartbeats 0
namespace Parity43

-- Structurally recursive list indexing (zero GetElem?/panic axioms on Lean 4.24.0 and 4.37.1).
def nth : List Nat → Nat → Nat
  | [], _ => 0
  | x :: _, 0 => x
  | _ :: xs, n + 1 => nth xs n

-- Packed base 43, least significant coefficient first.
def rows : List Nat := [ 1,
  10546575212441380201374873709215118,
  14271913622864975344514025597199303,
  7752994637064624105875014811732856,
  17435473140595793667848959124438337,
  895086099835181274825322421886338,
  690758693472713853717027752687104,
  7050838678919591545491405658491564,
  15428561893097852330301013082570356,
  15516790660314571044033291607807987,
  14016099607807043020978464850080021,
  18513908439318759046536252275390342,
  12159922936564369790895592692446015,
  2872366945716331549083583837016105,
  4553487164405874100546061871410854,
  15305591483330092814492269814854704,
  1491253721132441627299239394830588,
  13123708990406578923597993196877428 ]

def u (r j : Nat) := nth rows r / 43^j % 43
def inv (j : Nat) := (2*j+1)^41%43
def conv (r j : Nat) :=
  ((List.range (j+1)).map (fun i => inv i * u (r+1) (j-i))).sum%43

-- Each row times sum_j z^(2j)/(2j+1) equals the preceding row.
theorem units : nth rows 0 = 1 ∧
    (List.range 21).all (fun j => inv j*(2*j+1)%43 == 1) = true ∧
    (List.range 17).all (fun r =>
    (List.range 21).all (fun j => conv r j == u r j)) = true :=
    by decide +kernel
#print axioms units

def passes (r H i : Nat) : Bool :=
  let a := (H-i)/2
  let b := (H+r-i)/2
  let c := (7+2*H+r-i)/2
  let I := (List.range (c-b)).map (fun j => b+1+j)
  c ≤ 20 && a ≤ 1 &&
  if a == 0 then I.any (fun h => u r h != 0)
  else I.any (fun h => I.any (fun j =>
        u r h * u r (j-1)%43 != u r j * u r (h-1)%43))

def scan (i : Nat) : Bool :=
  let H := i / 17
  let r := i % 17 + 1
  if H+r > 17 then true else
    passes r H 0 && (H == 0 || passes r H 1)

theorem allProfiles : 6*4+3*8>43 ∧ 2*18+8>43 ∧
    (List.range 68).all scan = true := by decide +kernel
#print axioms allProfiles
end Parity43
