import JointRoutes

namespace ShellTransport
open CubeGeometry Junction

/-- Two physical words for a shell fibre differ by the supplied outer
    effect after one proper rotation. The written symmetry image of a template
    is checked against the spatial conjugation by the external verifier. -/
structure Record where
  outward : List Nat
  mappedTemplate : List Nat
  outer : List Nat
  frame : List Nat

def left (r : Record) (s : Sticker) := symbol (sourceOf pullTurn
    (r.outward ++ inv r.mappedTemplate) (sourceOf framePull r.frame s))
def right (r : Record) (s : Sticker) := symbol (sourceOf pullTurn r.outer s)
def valid (r : Record) : Bool := r.outward.all (· < 36) && r.mappedTemplate.all (· < 36) &&
  r.outer.all (· < 18) && r.frame.all (· < 2) &&
  stickers.all (fun s => decide (left r s = right r s))

def rows00 : List Record := [
  ⟨[19], [19], [], []⟩,
  ⟨[22], [22], [], []⟩,
  ⟨[19, 7], [19, 7], [], []⟩,
  ⟨[19, 4], [19, 4], [], []⟩,
  ⟨[19, 25], [19, 25], [], []⟩,
  ⟨[25, 9], [25, 9], [], []⟩,
  ⟨[22, 0], [31, 0], [], [1, 1]⟩,
  ⟨[25, 11], [25, 11], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows00_ok : rows00.all valid = true := by decide

def rows01 : List Record := [
  ⟨[22, 2], [22, 2], [], []⟩,
  ⟨[22, 16], [22, 16], [], []⟩,
  ⟨[22, 25], [22, 34], [], [0, 0]⟩,
  ⟨[19, 22], [19, 31], [], [0, 0, 1, 1]⟩,
  ⟨[19, 7, 19], [19, 7, 19], [], []⟩,
  ⟨[19, 7, 4], [19, 7, 4], [], []⟩,
  ⟨[22, 6, 15], [22, 6, 15], [], []⟩,
  ⟨[22, 8, 17], [31, 8, 17], [], [1, 1]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows01_ok : rows01.all valid = true := by decide

def rows02 : List Record := [
  ⟨[19, 4, 13], [19, 4, 13], [], []⟩,
  ⟨[22, 8, 15], [22, 8, 15], [], []⟩,
  ⟨[19, 4, 19], [19, 4, 19], [], []⟩,
  ⟨[19, 4, 7], [28, 13, 16], [4, 7, 16, 13], []⟩,
  ⟨[19, 25, 4], [19, 25, 4], [], []⟩,
  ⟨[25, 4, 19], [25, 4, 19], [], []⟩,
  ⟨[19, 7, 25], [19, 7, 25], [], []⟩,
  ⟨[19, 25, 19], [19, 25, 19], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows02_ok : rows02.all valid = true := by decide

def rows03 : List Record := [
  ⟨[19, 25, 1], [19, 25, 1], [], []⟩,
  ⟨[25, 11, 17], [25, 11, 17], [], []⟩,
  ⟨[22, 2, 17], [22, 2, 17], [], []⟩,
  ⟨[25, 11, 15], [25, 11, 15], [], []⟩,
  ⟨[22, 2, 15], [22, 2, 15], [], []⟩,
  ⟨[25, 9, 17], [25, 9, 17], [], []⟩,
  ⟨[22, 0, 17], [31, 0, 17], [], [1, 1]⟩,
  ⟨[25, 9, 15], [25, 9, 15], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows03_ok : rows03.all valid = true := by decide

def rows04 : List Record := [
  ⟨[22, 0, 15], [31, 0, 15], [], [1, 1]⟩,
  ⟨[25, 4, 9], [25, 4, 9], [], []⟩,
  ⟨[22, 16, 0], [31, 16, 0], [], [1, 1]⟩,
  ⟨[25, 13, 11], [25, 13, 11], [], []⟩,
  ⟨[22, 16, 2], [22, 16, 2], [], []⟩,
  ⟨[25, 1, 11], [25, 1, 11], [], []⟩,
  ⟨[22, 2, 10], [31, 10, 2], [], [1, 1]⟩,
  ⟨[19, 25, 9], [19, 25, 9], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows04_ok : rows04.all valid = true := by decide

def rows05 : List Record := [
  ⟨[25, 11, 19], [25, 11, 19], [], []⟩,
  ⟨[22, 2, 19], [31, 2, 28], [], [0, 0]⟩,
  ⟨[19, 22, 0], [28, 31, 0], [], [1, 1]⟩,
  ⟨[25, 9, 4], [25, 9, 4], [], []⟩,
  ⟨[22, 0, 4], [22, 0, 4], [], []⟩,
  ⟨[25, 1, 9], [25, 1, 9], [], []⟩,
  ⟨[22, 0, 10], [22, 10, 0], [], []⟩,
  ⟨[19, 25, 11], [19, 25, 11], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows05_ok : rows05.all valid = true := by decide

def rows06 : List Record := [
  ⟨[25, 9, 19], [25, 9, 19], [], []⟩,
  ⟨[22, 0, 19], [22, 0, 28], [], [0, 0, 1, 1]⟩,
  ⟨[19, 22, 2], [28, 22, 2], [], [0, 0]⟩,
  ⟨[25, 11, 13], [25, 11, 13], [], []⟩,
  ⟨[22, 2, 13], [31, 2, 13], [], [1, 1]⟩,
  ⟨[25, 9, 16], [34, 9, 16], [], [0, 0, 1, 1]⟩,
  ⟨[22, 0, 16], [31, 0, 16], [], [1, 1]⟩,
  ⟨[25, 0, 25], [25, 0, 25], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows06_ok : rows06.all valid = true := by decide

def rows07 : List Record := [
  ⟨[22, 0, 34], [22, 0, 34], [], []⟩,
  ⟨[25, 11, 16], [34, 11, 16], [], [0, 0, 1, 1]⟩,
  ⟨[22, 2, 16], [22, 2, 16], [], []⟩,
  ⟨[25, 2, 25], [25, 2, 25], [], []⟩,
  ⟨[22, 2, 34], [31, 2, 34], [], [1, 1]⟩,
  ⟨[22, 7, 31], [22, 16, 22], [], [1, 1]⟩,
  ⟨[19, 6, 15], [19, 15, 6], [], []⟩,
  ⟨[19, 8, 17], [19, 17, 8], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows07_ok : rows07.all valid = true := by decide

def rows08 : List Record := [
  ⟨[22, 7, 10], [22, 16, 1], [7, 1, 10, 16], [1, 1]⟩,
  ⟨[22, 7, 28], [22, 16, 19], [], [0, 0, 1, 1]⟩,
  ⟨[19, 22, 7], [19, 31, 7], [], [0, 0, 1, 1]⟩,
  ⟨[22, 25, 22], [34, 31, 34], [], []⟩,
  ⟨[25, 22, 16], [34, 31, 16], [], [1, 1]⟩,
  ⟨[22, 25, 13], [31, 25, 13], [], [1, 1]⟩,
  ⟨[19, 22, 25], [19, 22, 25], [], []⟩,
  ⟨[22, 25, 10], [22, 25, 10], [], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows08_ok : rows08.all valid = true := by decide

def rows09 : List Record := [
  ⟨[22, 25, 19], [22, 25, 19], [], []⟩,
  ⟨[25, 22, 0], [25, 22, 0], [], []⟩,
  ⟨[22, 25, 9], [31, 34, 9], [], [0, 0, 1, 1]⟩,
  ⟨[25, 22, 2], [25, 31, 2], [], [0, 0]⟩,
  ⟨[22, 25, 11], [22, 34, 11], [], [0, 0]⟩,
  ⟨[19, 8, 15], [28, 8, 15], [], [0, 0]⟩,
  ⟨[22, 1, 10], [22, 7, 16], [1, 7, 1, 7, 16, 1, 7, 10], [1, 1]⟩,
  ⟨[19, 7, 31], [28, 16, 22], [], [1, 1]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows09_ok : rows09.all valid = true := by decide

def rows10 : List Record := [
  ⟨[19, 4, 22], [19, 4, 22], [], []⟩,
  ⟨[22, 10, 19], [22, 10, 28], [], [0, 0, 1, 1]⟩,
  ⟨[19, 25, 22], [19, 25, 31], [], [0, 0]⟩,
  ⟨[22, 8, 22], [31, 17, 31], [], []⟩,
  ⟨[19, 8, 31], [28, 17, 22], [], [1, 1]⟩,
  ⟨[22, 6, 22], [31, 15, 31], [], []⟩,
  ⟨[19, 6, 31], [19, 15, 22], [], [0, 0, 1, 1]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem rows10_ok : rows10.all valid = true := by decide

def catalogue := rows00 ++ rows01 ++ rows02 ++ rows03 ++ rows04 ++ rows05 ++ rows06 ++ rows07 ++ rows08 ++ rows09 ++ rows10

theorem checked : catalogue.all valid = true := by
  simp only [catalogue, JointRoutes.all_app, rows00_ok, rows01_ok, rows02_ok, rows03_ok, rows04_ok, rows05_ok, rows06_ok, rows07_ok, rows08_ok, rows09_ok, rows10_ok, Bool.and_self]

theorem forEveryPalette {r : Record} (hr : r ∈ catalogue) {C : Type} (paint : Sticker → C)
    {s : Sticker} (hs : s ∈ stickers) : paint (left r s) = paint (right r s) := by
  have h := List.all_eq_true.mp checked r hr
  have eq : stickers.all (fun x => decide (left r x = right r x)) = true := by
    unfold valid at h
    cases e : stickers.all (fun x => decide (left r x = right r x)) with
    | false => simp [e] at h
    | true => rfl
  exact congrArg paint (of_decide_eq_true (List.all_eq_true.mp eq s hs))

theorem counts : 356 * 2217093120 = 789285150720 ∧ 1971 * 19508428800 = 38451113164800 ∧
    356 * 19508428800 = 6945000652800 ∧ 24 * 19508428800 = 468202291200 := by decide

end ShellTransport
