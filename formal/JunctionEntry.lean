import JunctionGeometry
import JunctionDomain

namespace JunctionEntry
open CubeGeometry Junction

-- TPR slot order. Piece images come from the integer action, not a move table.
def wingA : List V := [
  ⟨-1,3,3⟩, ⟨-3,3,-1⟩, ⟨1,3,-3⟩, ⟨3,3,1⟩,
  ⟨-1,-3,-3⟩, ⟨-3,-3,1⟩, ⟨1,-3,3⟩, ⟨3,-3,-1⟩,
  ⟨-3,-1,3⟩, ⟨-3,1,-3⟩, ⟨3,-1,-3⟩, ⟨3,1,3⟩]

def mate (v : V) : V :=
  let other := fun n : Int => if n.natAbs = 1 then -n else n
  ⟨other v.x, other v.y, other v.z⟩
def wings := wingA ++ wingA.map mate

def centers : List V := [
  ⟨-1,3,-1⟩, ⟨1,3,-1⟩, ⟨1,3,1⟩, ⟨-1,3,1⟩,
  ⟨-1,-3,1⟩, ⟨1,-3,1⟩, ⟨1,-3,-1⟩, ⟨-1,-3,-1⟩,
  ⟨-1,1,3⟩, ⟨1,1,3⟩, ⟨1,-1,3⟩, ⟨-1,-1,3⟩,
  ⟨1,1,-3⟩, ⟨-1,1,-3⟩, ⟨-1,-1,-3⟩, ⟨1,-1,-3⟩,
  ⟨3,1,1⟩, ⟨3,1,-1⟩, ⟨3,-1,-1⟩, ⟨3,-1,1⟩,
  ⟨-3,1,-1⟩, ⟨-3,1,1⟩, ⟨-3,-1,1⟩, ⟨-3,-1,-1⟩]

def indexOf (needle : V) : List V → Nat
  | [] => 0
  | h::t => if h = needle then 0 else indexOf needle t + 1

def images (slots : List V) (m : Nat) := slots.map (fun v =>
  indexOf (pullTurn m ⟨v, ⟨0,0,0⟩⟩).pos slots)

def inversions : List Nat → Nat
  | [] => 0
  | h::t => (t.filter (· < h)).length + inversions t

def stabilizes (m : Nat) :=
  let w := images wings m
  let c := images centers m
  let rl := (List.range 8).map (fun i => c.get! (16+i) - 16)
  (List.range 24).all (fun i => w.get! i / 12 == i/12 && c.get! i / 8 == i/8) &&
  inversions w % 2 == 0 && JunctionDomain.allowed.all (fun x =>
        JunctionDomain.allowed.contains (JunctionDomain.turnMask x rl))

set_option maxRecDepth 30000 in
set_option maxHeartbeats 4000000 in
theorem stagePreservation : stage.all stabilizes = true := by decide

-- The two printed choices from x are m^(-1) and m followed by the half turn.
set_option maxRecDepth 30000 in
set_option maxHeartbeats 4000000 in
theorem allSigns : (List.range 12).all (fun f => stickers.all (fun s => decide
    (sourceOf pullTurn [3*f+2] s = sourceOf pullTurn [3*f,3*f+1] s))) = true := by decide

theorem signPair {P : Type} (colour : Sticker → P) (f : Nat) (hf : f ∈ List.range 12)
    (s : Sticker) (hs : s ∈ stickers) :
    colour (sourceOf pullTurn [3*f+2] s) = colour (sourceOf pullTurn [3*f,3*f+1] s) := by
  have h := List.all_eq_true.mp allSigns f hf
  exact congrArg colour (of_decide_eq_true (List.all_eq_true.mp h s hs))

end JunctionEntry
