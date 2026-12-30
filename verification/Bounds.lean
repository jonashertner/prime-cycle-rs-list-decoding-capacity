import Std
set_option autoImplicit false
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace PrimeRS

-- Cancel a summand with no quotient or propositional extensionality.
theorem cancel (a b c : Nat) (h : a + c ≤ b + c) : a ≤ b := by
  induction c with
  | zero => exact h
  | succ c ih => exact ih (Nat.le_of_succ_le_succ h)
#print axioms cancel

theorem twice (a b c : Nat) :
    (a + b + c) + (a + b + c) = (a + a) + (b + b) + (c + c) := by
  rw [←Nat.add_assoc (a+b+c) (a+b) c,
      Nat.add_right_comm (a+b) c (a+b), Nat.add_assoc (a+b+(a+b)) c c,
      ←Nat.add_assoc (a+b) a b, Nat.add_right_comm a b a, Nat.add_assoc (a+a) b b]
#print axioms twice

theorem collect (p r g h b c : Nat)
    (x : g*2 ≤ r + h*b + c) (y : r*2+h*(b+b)+g*2+1 ≤ p) :
    g*6+1 ≤ p+(c+c) := by
  have z := Nat.add_le_add x x
  rw [twice, ←Nat.mul_add, ←Nat.mul_add, ←Nat.mul_two r] at z
  have w := Nat.add_le_add_right (Nat.add_le_add_right z (g*2)) 1
  rw [←Nat.mul_add, Nat.add_right_comm (r*2+h*(b+b)) (c+c) (g*2),
      Nat.add_right_comm (r*2+h*(b+b)+g*2) (c+c) 1] at w
  exact Nat.le_trans w (Nat.add_le_add_right y (c+c))
#print axioms collect

theorem correction (p r g h : Nat)
    (x : g*2 ≤ r + h*2 + 6) (y : r*2+h*4+g*2+1 ≤ p) :
    g*6 ≤ p+11 :=
  Nat.le_of_succ_le_succ (collect p r g h 2 6 x y)
#print axioms correction

theorem general (p n r g h : Nat)
    (x : g*2 ≤ r + h*5 + 2) (y : r*2+h*4+g*2+1 ≤ p)
    (z : h*6+g*3 ≤ n) : g*9 ≤ p+n+3 := by
  have u := Nat.add_le_add_right y (h*6)
  rw [Nat.add_right_comm _ 1, Nat.add_right_comm _ (g*2), Nat.add_assoc (r*2) (h*4), ←Nat.mul_add] at u
  have v := Nat.add_le_add_right (Nat.le_of_succ_le_succ (collect (p+h*6) r g h 5 2 x u)) (g*3)
  change g*6+g*3 ≤ p+h*6+3+g*3 at v
  rw [←Nat.mul_add, Nat.add_right_comm (p+h*6), Nat.add_assoc p (h*6)] at v
  exact Nat.le_trans v (Nat.add_le_add_right (Nat.add_le_add_left z p) 3)
#print axioms general
end PrimeRS

namespace Filter

def sixComb (t : Nat) := t*(t-1)*(t-2)
def sixCoeff (n j : Nat) :=
  sixComb (2*n+1-j) - 4*sixComb (n+1-j)
def term (n j : Nat) :=
  let d := 3141*j*sixCoeff n 0
  (4000*1000000*sixCoeff n j+d-1)/d

-- A balanced recursion avoids large stacks in the kernel.
def total (n a : Nat) : Nat → Nat
  | 0 => term n (2*a+1)
  | b+1 => total n a b + total n (a+2^b) b

def moment (k : Nat) :=
  if k == 3 then 770 else if k == 6 then 1286 else 0

-- Numerator over 5775 * m^2 * n * T^2 * 100^14 for the defect bound.
def terms (n m c T : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => terms n m c T k +
    2*(m-(k+1))*(moment (k+1)*n*T^2*100^14 +
      5775*2*(k+1)*((6*T^2+4*n)*100^14+n*T*c^(2*k)*100^(14-2*k)))

def valid (n m c T target : Nat) : Bool :=
  let top := 5775*n*100^14*(4*m^2+m*T^2) + terms n m c T (m-1)
  let bot := 5775*n*100^14*m^2*T^2
  m ≤ 9 && 4*n*(m-1) < T^2 && top*10000 + 2*target*bot < bot*10000

theorem first : total 2048 0 11 = 5380216 ∧ 5380216 < 539*10000 ∧
    valid 2048 6 539 (3*10^7) 3920 = true ∧ 3920*18>70000 := by decide +kernel
#print axioms first

theorem second : total 4096 0 12 = 5822709 ∧ 5822709 < 583*10000 ∧
    valid 4096 7 583 (10^10) 4080 = true ∧ 4080*27>110000 := by decide +kernel
#print axioms second

theorem third : total 3072 0 11 + total 3072 2048 10 = 5638974 ∧
    5638974 < 564*10000 ∧ valid 3072 9 564 (2*10^12) 4170 = true ∧
    4170*12>50000 := by decide +kernel
#print axioms third

theorem fourth : total 16384 0 14 = 6712418 ∧ 6712418 < 672*10000 ∧
    valid 16384 9 672 (10^14) 4244 = true ∧
    27*(4244*60*10^28) > 11*10000*60*10^28+27*10000*(10^28+62) := by decide +kernel
#print axioms fourth

end Filter

namespace PrimeRS
theorem halfRateStep (g r s k h : Nat)
    (determinant : g*7 ≤ r+h*50+42)
    (reduction : r+h+s ≤ k)
    (triples : g ≤ s+3) :
    g*8 ≤ k+h*49+45 := by
  have z := Nat.add_le_add determinant triples
  rw [←Nat.add_assoc _ s 3, Nat.add_right_comm _ 42 s, Nat.add_assoc _ 42 3,
      Nat.add_right_comm r (h*50) s] at z
  have eq : h*50 = h + h*49 := by
    have w := Nat.mul_add h 1 49
    rw [Nat.mul_one] at w
    exact w
  rw [eq, ←Nat.add_assoc (r+s), Nat.add_right_comm r s h] at z
  exact Nat.le_trans z (Nat.add_le_add_right (Nat.add_le_add_right reduction (h*49)) 45)
#print axioms halfRateStep

theorem halfRateMargin :
   200*2340 < (141*2880-200*2029)*5000 ∧
   5000*(119*5000-116400)>80000 ∧
   120*45+109*5003-180 = 120*45+120*2500+49*5003 ∧
   (2029*524287+2340)/2880 = 369368 ∧
   370725^2 ≤ 262142*524287-1 ∧ 262142*524287-1 < 370726^2 :=
   by decide +kernel
#print axioms halfRateMargin
end PrimeRS
