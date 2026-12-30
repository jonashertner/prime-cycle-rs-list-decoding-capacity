import Std
set_option autoImplicit false
set_option maxHeartbeats 0

namespace Ratio
def eval (x y z u v : Nat) : Nat :=
  (48*x^3*v + 5*x^2*y*u + x^2*z^2 + 46*x*y^2*z + y^4) % 101

-- The three coefficients of the lower shear at weight eight.
theorem shear :
    (2*48 + 5) % 101 = 0 ∧
    (2*48 + 2*5 + 4 + 2*46) % 101 = 0 ∧
    (5 + 2*46 + 4) % 101 = 0 := by decide +kernel
#print axioms shear

def choose (n : Nat) (k : Nat) : Nat :=
  match k with
  | 0 => 1
  | j+1 => choose n j * (n-j) / (j+1)

theorem test :
    eval (choose 37 1) (choose 37 2) (choose 37 3) (choose 37 4) (choose 37 5) = 0 ∧
    2*51 % 101 = 1 ∧ 6*17 % 101 = 1 ∧ 24*80 % 101 = 1 ∧ 120*16 % 101 = 1 ∧
    eval 1 51 17 80 16 = 7 := by decide +kernel
#print axioms test
end Ratio
