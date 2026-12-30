import Lean
open Lean Elab Command
set_option maxHeartbeats 0
set_option maxRecDepth 262144

def number7 (n : Nat) : Expr := mkRawNatLit n
def op7 (tag : Name) (a b : Expr) := mkApp2 (mkConst tag) a b
def prod7 := op7 ``Nat.mul
def sum7 := op7 ``Nat.add

def check7 (script : String) : CommandElabM Unit := do
  let mut words : Array Expr := #[]
  let mut rows : Array Expr := #[]
  let mut mVal : Nat := 0
  let mut bVal : Nat := 0
  for line in script.splitOn "\n" do
    let items := line.splitOn " "
    let code := items.head!
    match code with
    | "n" =>
       let v := (items.drop 1).head!.toNat!
       if words.size == 0 then mVal := v
       else if words.size == 1 then bVal := v
       words := words.push (number7 v)
    | "h" =>
       let mut pos : Nat := 0
       let mut neg : Nat := 0
       for tok in (items.drop 1).reverse do
         pos := pos * bVal
         neg := neg * bVal
         if tok.startsWith "-" then
           neg := neg + (tok.drop 1).toNat!
         else
           pos := pos + tok.toNat!
       unless pos < mVal && neg < mVal do throwError "horner range"
       let v := if pos >= neg then pos - neg else mVal - (neg - pos)
       words := words.push (number7 v)
    | "b" =>
       let ns := (items.drop 1).map String.toNat!
       let r := words[1]!
       let mut u := number7 1
       for i in [:ns.head!] do
         u := op7 ``Nat.div (prod7 u (op7 ``Nat.sub r (number7 i))) (number7 (i+1))
       words := words.push u
    | "p" =>
       let ns := (items.drop 1).map String.toNat!
       words := words.push (ns.foldl (fun e i => prod7 e words[i]!) (number7 1))
    | "r" =>
       let ns := (items.drop 1).map String.toNat!
       let mut t := number7 0
       let v := ns.toArray
       unless v.size % 3 == 0 do throwError "bad length"
       for j in [:v.size / 3] do
         let a := prod7 words[v[3*j]!]! (number7 v[3*j+1]!)
         t := sum7 t (prod7 a words[v[3*j+2]!]!)
       rows := rows.push (op7 ``Nat.mod t words[0]!)
    | "q" =>
       let ns := (items.drop 1).map String.toNat!
       let name := Name.mkSimple ("Packed" ++ toString ns.head!)
       let val := rows.foldl sum7 (number7 0)
       let ty := mkApp3 (mkConst ``Eq [.succ .zero]) (mkConst ``Nat) val (number7 0)
       let pf := mkApp2 (mkConst ``Eq.refl [.succ .zero]) (mkConst ``Nat) (number7 0)
       liftCoreM <| addDecl <| .thmDecl { name := name, type := ty, value := pf, levelParams := [] }
       rows := #[]
    | "" => pure ()
    | _ => throwError "bad row"
  unless rows.isEmpty do throwError "unchecked rows"
