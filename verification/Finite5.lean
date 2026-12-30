import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 65536

namespace Finite5

def p : Nat := 82280195167144119832390568177
def j : Nat := 38397507803356792723533715208
def w : Nat := 5485179560430534385323137761
def k : Nat := 41140097583572059916195284087
def a : Nat := 59725010034161351016435359603
def d : Nat := 37068108173303520850458058526
def err : Nat := 286845246025003

theorem shortOrbit :
    ((List.range 58).all (fun i =>
        let x := 16^i*j % p
        decide (j ≤ x ∧ x ≤ j+w))) = true ∧
    2^232 % p = 1 ∧ 2^116 % p ≠ 1 ∧ 2^8 % p ≠ 1 ∧
    16^29 + 1 = 1009681*p ∧ 15*w ≤ p ∧
    2^232 > 10^12*p^2 ∧ 2^232 < p^3 := by decide +kernel
#print axioms shortOrbit

theorem triple :
    p = 2*k+3 ∧ err^2 > p ∧ 256*err < 60*p ∧ 4*w ≤ k ∧
    256*(k-4*w+4*err)+181*p ≤ 256*p ∧
    256*(k-4*w+3*err)+121*p ≤ 256*a ∧
    256*(3*a+8*w+5*err) ≤ 256*(p+2*k)+182*p ∧
    3*a = p+2*k+14614639768195813384524942458 ∧
    40*a > 29*p ∧ a^2 > (k+1)*p ∧
    256*(5*w+p+4*err) ≤ 256*d+226*p ∧
    1000*d < 451*p := by decide +kernel
#print axioms triple

theorem live :
    257 = 2*127+3 ∧ 189^2 > 128*257 ∧ 101 < 127 ∧
    2^16 % 257 = 1 ∧ 2^8 % 257 ≠ 1 := by decide +kernel
#print axioms live

end Finite5
