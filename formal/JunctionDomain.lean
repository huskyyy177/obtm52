import Lean

namespace JunctionDomain

/-- Pair labels in A-slots are P(i), in B-slots they are i. If a move
    exchanges the two sides over a subset S, the number of occurrences of
    label P(i) on its new A side is [i outside S] + [P(i) inside S]. -/
def splitAfter {I : Type} (P : I → I) (S : I → Bool) : Prop :=
  ∀ i, ((!S i).toNat + (S (P i)).toNat) = 1

theorem seamCriterion {I : Type} (P : I → I) (S : I → Bool) :
    splitAfter P S ↔ ∀ i, S (P i) = S i := by
  constructor
  · intro h i
    have n := h i
    cases a : S i <;> cases b : S (P i) <;> simp_all
  · intro h i
    rw [h i]
    cases S i <;> decide

-- Six TPR centre classes and their complements, in colex order on 4-subsets.
def masks : List Nat := (List.range 256).filter (fun n =>
  ((List.range 8).filter (fun i => n.testBit i)).length == 4)
def codes : List Nat := [0,9,14,23,27,28,41,42,46,55,60,69]
def allowed := codes.map (masks.get! ·)

def turnMask (x : Nat) (perm : List Nat) := (List.range 8).foldl
  (fun acc i => if x.testBit i then acc + 2^(perm.get! i) else acc) 0

-- Image of each original RL centre slot under R, R', L, L' respectively.
def rightLeft : List (List Nat) := [[1,2,3,0,4,5,6,7], [3,0,1,2,4,5,6,7],
  [0,1,2,3,5,6,7,4], [0,1,2,3,7,4,5,6]]
set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem centreCheck : rightLeft.all (fun p => allowed.all (fun x =>
    allowed.contains (turnMask x p) == (x == 15 || x == 240))) = true := by decide

def fact : Nat → Nat | 0 => 1 | n+1 => (n+1)*fact n
-- Arithmetic part of the stabilizer enumeration. The permutation counts and
-- physical identification of P with the relative wings are justified in the paper.
theorem rawDomainCount : (35*35*2*2) *
    (2 * (fact 4 * fact 8 / 2) - fact 4 ^ 3 / 2) = 4707763200 := by decide

end JunctionDomain
