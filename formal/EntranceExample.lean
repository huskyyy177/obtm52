import JunctionEntry

/- A genuine nine-turn entrance word from a three-turn centre sphere.
   Positions are pulled back on the existing integer cube geometry. -/
namespace EntranceExample
open CubeGeometry Junction JunctionEntry

def word : List Nat := [11,14,24,14,25,18,17,24,0]
def initialCut : Nat := 2347481
def pairs : List (Nat × Nat) := [(0,1),(2,3),(4,11),(5,16),(6,18),(7,23),
  (8,10),(9,21),(12,19),(13,14),(15,20),(17,22)]
def occupied (mask slot : Nat) := (mask / 2^slot) % 2 == 1

def sourceSlots (slots : List V) : List Nat := slots.map (fun v =>
  indexOf (sourceOf pullTurn word ⟨v,⟨0,0,0⟩⟩).pos slots)

def turnMask (mask : Nat) (sources : List Nat) : Nat :=
  ((List.range sources.length).map (fun i => if occupied mask (sources.get! i) then 2^i else 0)).foldl (· + ·) 0

def legalCut : Bool :=
  let chosen := pairs.map (fun (a,b) => if occupied initialCut a then a else b)
  let rest := pairs.map (fun (a,b) => if occupied initialCut a then b else a)
  pairs.all (fun (a,b) => occupied initialCut a != occupied initialCut b) &&
    inversions (chosen ++ rest) % 2 == 1

set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem reaches_rotated_entry :
    word.length = 9 ∧ legalCut = true ∧
    turnMask 70873 (sourceSlots centers) = 255 ∧
    turnMask 1231140 (sourceSlots centers) = 65280 ∧
    turnMask 1169 (sourceSlots centers) = 255 - 51 ∧
    turnMask initialCut (sourceSlots wings) = 16777215 - 700245 ∧
    inversions (sourceSlots wings) % 2 = 1 := by decide

end EntranceExample
