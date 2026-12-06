import EntranceExample

namespace CoarseFrontier
open CubeGeometry Junction JunctionEntry

/-- Two planes for a remaining matching. Both orientations of its last pair
    must fail for it to remain a missed matching. The ordered list of all
    pair endpoints fixes the sign in the convention used by the search. -/
inductive AllChoices {C : Type} (openCut : C → Bool → Prop) :
    List (C → Bool → C × Bool) → C → Bool → Prop where
  | nil {c q} : openCut c q → AllChoices openCut [] c q
  | cons {f fs c q} :
      AllChoices openCut fs (f c false).1 (Bool.xor q (f c false).2) →
      AllChoices openCut fs (f c true).1 (Bool.xor q (f c true).2) →
      AllChoices openCut (f::fs) c q

theorem contract_iff {C : Type} (openCut : C → Bool → Prop)
    (f : C → Bool → C × Bool) (fs : List (C → Bool → C × Bool)) (c : C) (q : Bool) :
    AllChoices openCut (f::fs) c q ↔
      AllChoices openCut fs (f c false).1 (Bool.xor q (f c false).2) ∧
      AllChoices openCut fs (f c true).1 (Bool.xor q (f c true).2) := by
  constructor
  · intro h; cases h with | cons a b => exact ⟨a,b⟩
  · intro h; exact .cons h.1 h.2

/-- Closing a common-matching obstruction after taking the union over all
    possible splits separately in each physical axis frame. -/
theorem aligned_axis {P S : Type} (miss : Fin 3 → S → P → Prop)
    (split : Fin 3 → S) (p : P)
    (disjoint : ¬ (∀ a : Fin 3, ∃ s : S, miss a s p)) :
    ∃ a : Fin 3, ¬ miss a (split a) p := by
  apply Classical.byContradiction
  intro bad
  apply disjoint
  intro a
  exact ⟨split a, Classical.byContradiction (fun h => bad ⟨a,h⟩)⟩

/-- For each word the alignment move permutes the possible virtual splits.
    A single enhanced target lift above an aligned endpoint is sufficient
    to lift the word backwards to a possibly different virtual start split. -/
theorem forget_split {C Q W : Type} (drop : C → Q) (act : C → W → C)
    (coarse : Q → W → Q) (target : C → Prop) (aligned : Q → Prop)
    (commutes : ∀ c w, drop (act c w) = coarse (drop c) w)
    (roots : ∀ c, target c → aligned (drop c))
    (onto : ∀ q w c, drop c = coarse q w → ∃ x, drop x = q ∧ act x w = c)
    (liftRoot : ∀ q, aligned q → ∃ c, drop c = q ∧ target c)
    (q : Q) (w : W) : aligned (coarse q w) ↔ ∃ c, drop c = q ∧ target (act c w) := by
  constructor
  · intro h
    obtain ⟨c, hc, ht⟩ := liftRoot _ h
    obtain ⟨x, hx, endAt⟩ := onto q w c hc
    exact ⟨x, hx, by simpa [endAt] using ht⟩
  · rintro ⟨c, hc, ht⟩
    simpa [commutes, hc] using roots _ ht

def word : List Nat := [25,2,3,10,15,22,0]
def pairs : List (Nat × Nat) := [(0,23),(21,1),(2,20),(3,19),(18,4),(5,7),
  (6,22),(8,15),(9,16),(10,17),(11,12),(13,14)]
def slots (v : List V) := v.map (fun x => indexOf (sourceOf pullTurn word ⟨x,⟨0,0,0⟩⟩).pos v)
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem seven_move_example : word.length = 7 ∧ word.all (· < 36) = true ∧
    pairs.all (fun (x,y) => EntranceExample.occupied 2371437 x && !(EntranceExample.occupied 2371437 y)) = true ∧
    inversions (pairs.map Prod.fst ++ pairs.map Prod.snd) % 2 = 0 ∧
    EntranceExample.turnMask 255 (slots centers) = 255 ∧
    EntranceExample.turnMask 65280 (slots centers) = 65280 ∧
    EntranceExample.turnMask 53 (slots centers) = 105 ∧
    EntranceExample.turnMask 2371437 (slots wings) = 700245 ∧ inversions (slots wings) % 2 = 0 := by decide
/-- Literal action from row 404787, in the highest-weight residual partition.
    Unnormalised masks retain the side of each unordered cut. -/
def rowWord : List Nat := [0,24,9,20,7,16,18,22,7,26,18,3,19,15]
def rowSlots (v : List V) := v.map (fun x =>
  indexOf (sourceOf pullTurn rowWord ⟨x,⟨0,0,0⟩⟩).pos v)
set_option maxRecDepth 30000 in
set_option maxHeartbeats 12000000 in
theorem largest_orbit_cut : rowWord.length = 14 ∧ rowWord.all (· < 36) = true ∧
    EntranceExample.turnMask 201479 (rowSlots centers) = 65280 ∧
    EntranceExample.turnMask 2917480 (rowSlots centers) = 255 ∧
    EntranceExample.turnMask 263 (rowSlots centers) = 61440 ∧
    EntranceExample.turnMask 2170734 (rowSlots wings) = 1048320 ∧
    inversions (rowSlots wings) % 2 = 1 := by decide

/-- One complete 16-turn cut certificate from the final all-axis row inventory.
    Literal pullbacks include the eight-turn prefix and its eight-turn tail. -/
def finalRowWord : List Nat := [11,14,20,21,11,19,17,22,18,8,14,23,6,25,2,15]
def finalRowSlots (v : List V) := v.map (fun x =>
  indexOf (sourceOf pullTurn finalRowWord ⟨x,⟨0,0,0⟩⟩).pos v)
set_option maxRecDepth 30000 in
set_option maxHeartbeats 16000000 in
theorem final_row_cut : finalRowWord.length = 16 ∧ finalRowWord.all (· < 36) = true ∧
    EntranceExample.turnMask 329479 (finalRowSlots centers) = 65280 ∧
    EntranceExample.turnMask 4884592 (finalRowSlots centers) = 255 ∧
    EntranceExample.turnMask 66563 (finalRowSlots centers) = 13056 ∧
    EntranceExample.turnMask 16573450 (finalRowSlots wings) = 15728895 ∧
    inversions (finalRowSlots wings) % 2 = 0 := by decide

end CoarseFrontier
