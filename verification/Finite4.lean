import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 65536

namespace Finite4

def p : Nat := 24517014940753
def j : Nat := 8172743495306
def k : Nat := 12258507470375
def w : Nat := 8171527950141
def a : Nat := 16515465665219
def e : Nat := 4951466
def ring (n : Nat) : Nat := 4^n * j % p

theorem orbit :
    ((List.range 76).all (fun i =>
        decide (j ≤ ring i ∧ ring i ≤ j+w))) = true ∧
    2^152 % p = 1 ∧ 2^76 % p ≠ 1 ∧ 2^8 % p ≠ 1 ∧
    2^152 > 387397 * p^3 := by decide +kernel
#print axioms orbit

theorem padded :
    p = 2*k+3 ∧ e^2 > p ∧ 16*e < 3*p ∧ w < k ∧
    16*(k-w)+10*p+64*e ≤ 16*p ∧
    16*(k-w+3*e)+7*p ≤ 16*a ∧
    16*(3*a+2*w+5*e) ≤ 16*(p+2*k)+11*p ∧
    3*a = p+2*k+512367114154 ∧
    49*512367114154 > p := by decide +kernel
#print axioms padded

def bp : Nat := 57912614113275649087721
def bj : Nat := 1725930498991895
def bw : Nat := 28956747168901899573481
def bk : Nat := (bp-3)/2
def ba (r : Nat) : Nat :=
    bp-bw + (2^(83-r)-1+166)/167 - (bw-bk)

theorem binary :
    ((List.range 83).all (fun i =>
        let x := 2^i*bj % bp
        decide (bj ≤ x ∧ x ≤ bj+bw))) = true ∧
    2^83 = 1 + 167*bp ∧
    ba 2 = 43433580360428586756549 ∧
    (ba 2)^2 > (bk+1)*bp ∧
    167*(bw-bk) ≤ 2^68-1 ∧
    (2^15-1)*(ba 15-bk) > bp-bk := by decide +kernel
#print axioms binary
end Finite4
