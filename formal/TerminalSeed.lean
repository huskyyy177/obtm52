import EntranceExample

namespace TerminalSeed
open CubeGeometry Junction JunctionEntry

def word : List Nat := [0,3,1,22,6,17,9]

def sources (slots : List V) : List Nat := slots.map (fun v =>
  indexOf (sourceOf pullTurn word ⟨v,⟨0,0,0⟩⟩).pos slots)

/- One physical cut of uniform seed 0. The exhaustive signed matching claim
    for that seed is supplied separately by the external support checker. -/
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem seed_zero_cut : word.length = 7 ∧ word.all (· < 36) = true ∧
    EntranceExample.turnMask 255 (sources centers) = 255 ∧
    EntranceExample.turnMask 65280 (sources centers) = 65280 ∧
    EntranceExample.turnMask 23 (sources centers) = 105 ∧
    EntranceExample.turnMask 4095 (sources wings) = 700245 ∧
    inversions (sources wings) % 2 = 0 := by decide

end TerminalSeed
