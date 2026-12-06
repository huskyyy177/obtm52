import JointRoutes

namespace ShellReturns
open CubeGeometry Junction JointRoutes

structure Entry where
  anchor : List Nat
  path : List Nat
  outer : List Nat
  frame : List Nat

def route (e : Entry) : Route := ⟨e.path, e.outer, e.frame⟩

def valid (e : Entry) : Bool :=
  ((e.anchor.length == 3 && e.path.length == 6) || (e.anchor.length == 8 && e.path.length == 3)) &&
  e.anchor.all (stage.contains ·) && e.path.all (· < 36) && e.outer.all (· < 18) && e.frame.all (· < 2) &&
  stickers.all (fun s => decide (startAction e.anchor (route e) s = endAction (route e) s))

def group00 : List Entry := [
  ⟨[19, 25, 19], [25, 10, 19, 6, 10, 25], [7, 10, 6, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 1, 19, 15, 1, 25], [7, 1, 15, 1, 7], []⟩,
  ⟨[19, 25, 19], [25, 10, 19, 8, 10, 25], [7, 10, 8, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 1, 19, 17, 1, 25], [7, 1, 17, 1, 7], []⟩,
  ⟨[19, 25, 19], [25, 10, 19, 7, 10, 25], [7, 10, 7, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 1, 19, 16, 1, 25], [7, 1, 16, 1, 7], []⟩,
  ⟨[19, 25, 19], [19, 25, 13, 11, 13, 19], [1, 13, 11, 13, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group00_checked : group00.all valid = true := by decide

def group01 : List Entry := [
  ⟨[19, 25, 19], [19, 25, 13, 9, 13, 19], [1, 13, 9, 13, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 13, 10, 13, 19], [1, 13, 10, 13, 1], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 6, 4, 25], [7, 4, 6, 4, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 8, 4, 25], [7, 4, 8, 4, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 7, 4, 25], [7, 4, 7, 4, 7], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 1, 4, 19], [1, 4, 1, 4, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 2, 4, 19], [1, 4, 2, 4, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group01_checked : group01.all valid = true := by decide

def group02 : List Entry := [
  ⟨[19, 25, 19], [25, 19, 13, 15, 13, 25], [7, 13, 15, 13, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 13, 17, 13, 25], [7, 13, 17, 13, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 13, 16, 13, 25], [7, 13, 16, 13, 7], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 0, 4, 19], [1, 4, 0, 4, 1], []⟩,
  ⟨[19, 25, 19], [19, 16, 25, 9, 16, 19], [1, 16, 9, 16, 1], []⟩,
  ⟨[19, 25, 19], [19, 16, 25, 11, 16, 19], [1, 16, 11, 16, 1], []⟩,
  ⟨[19, 25, 19], [19, 16, 25, 10, 16, 19], [1, 16, 10, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group02_checked : group02.all valid = true := by decide

def group03 : List Entry := [
  ⟨[19, 25, 19], [19, 7, 25, 0, 7, 19], [1, 7, 0, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 7, 25, 1, 7, 19], [1, 7, 1, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 7, 25, 2, 7, 19], [1, 7, 2, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 13, 0, 13, 19], [1, 13, 0, 13, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 9, 4, 19], [1, 4, 9, 4, 1], []⟩,
  ⟨[19, 25, 19], [19, 7, 25, 11, 7, 19], [1, 7, 11, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 16, 25, 2, 16, 19], [1, 16, 2, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group03_checked : group03.all valid = true := by decide

def group04 : List Entry := [
  ⟨[19, 25, 19], [25, 1, 19, 7, 1, 25], [7, 1, 7, 1, 7], []⟩,
  ⟨[19, 25, 19], [25, 10, 19, 16, 10, 25], [7, 10, 16, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 10, 19, 15, 10, 25], [7, 10, 15, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 1, 19, 6, 1, 25], [7, 1, 6, 1, 7], []⟩,
  ⟨[19, 25, 19], [19, 7, 25, 9, 7, 19], [1, 7, 9, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 13, 2, 13, 19], [1, 13, 2, 13, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 11, 4, 19], [1, 4, 11, 4, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group04_checked : group04.all valid = true := by decide

def group05 : List Entry := [
  ⟨[19, 25, 19], [19, 16, 25, 0, 16, 19], [1, 16, 0, 16, 1], []⟩,
  ⟨[19, 25, 19], [25, 19, 13, 7, 13, 25], [7, 13, 7, 13, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 16, 4, 25], [7, 4, 16, 4, 7], []⟩,
  ⟨[19, 25, 19], [19, 25, 4, 10, 4, 19], [1, 4, 10, 4, 1], []⟩,
  ⟨[19, 25, 19], [19, 25, 13, 1, 13, 19], [1, 13, 1, 13, 1], []⟩,
  ⟨[19, 25, 19], [19, 7, 25, 10, 7, 19], [1, 7, 10, 7, 1], []⟩,
  ⟨[19, 25, 19], [19, 16, 25, 1, 16, 19], [1, 16, 1, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group05_checked : group05.all valid = true := by decide

def group06 : List Entry := [
  ⟨[19, 25, 19], [25, 19, 13, 8, 13, 25], [7, 13, 8, 13, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 17, 4, 25], [7, 4, 17, 4, 7], []⟩,
  ⟨[19, 25, 19], [25, 10, 19, 17, 10, 25], [7, 10, 17, 10, 7], []⟩,
  ⟨[19, 25, 19], [25, 1, 19, 8, 1, 25], [7, 1, 8, 1, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 13, 6, 13, 25], [7, 13, 6, 13, 7], []⟩,
  ⟨[19, 25, 19], [25, 19, 4, 15, 4, 25], [7, 4, 15, 4, 7], []⟩,
  ⟨[11, 25, 19], [11, 25, 13, 11, 13, 19], [1, 13, 11, 13, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group06_checked : group06.all valid = true := by decide

def group07 : List Entry := [
  ⟨[11, 25, 19], [11, 25, 13, 9, 13, 19], [1, 13, 9, 13, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 13, 10, 13, 19], [1, 13, 10, 13, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 4, 1, 4, 19], [1, 4, 1, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 4, 2, 4, 19], [1, 4, 2, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 4, 0, 4, 19], [1, 4, 0, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 16, 25, 9, 16, 19], [1, 16, 9, 16, 1], []⟩,
  ⟨[11, 25, 19], [11, 16, 25, 11, 16, 19], [1, 16, 11, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group07_checked : group07.all valid = true := by decide

def group08 : List Entry := [
  ⟨[11, 25, 19], [11, 16, 25, 10, 16, 19], [1, 16, 10, 16, 1], []⟩,
  ⟨[11, 25, 19], [11, 7, 25, 0, 7, 19], [1, 7, 0, 7, 1], []⟩,
  ⟨[11, 25, 19], [9, 7, 16, 1, 25, 19], [1, 7, 16, 10, 7, 16], [1, 1]⟩,
  ⟨[11, 25, 19], [11, 7, 25, 1, 7, 19], [1, 7, 1, 7, 1], []⟩,
  ⟨[11, 25, 19], [11, 7, 25, 2, 7, 19], [1, 7, 2, 7, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 13, 0, 13, 19], [1, 13, 0, 13, 1], []⟩,
  ⟨[11, 25, 19], [0, 16, 13, 1, 22, 19], [4, 16, 10, 16, 0, 9, 4], [0, 0]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group08_checked : group08.all valid = true := by decide

def group09 : List Entry := [
  ⟨[11, 25, 19], [0, 16, 4, 10, 22, 19], [4, 7, 1, 7, 0, 9, 4], [1, 1]⟩,
  ⟨[11, 25, 19], [11, 25, 4, 9, 4, 19], [1, 4, 9, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 7, 25, 11, 7, 19], [1, 7, 11, 7, 1], []⟩,
  ⟨[11, 25, 19], [11, 16, 25, 2, 16, 19], [1, 16, 2, 16, 1], []⟩,
  ⟨[11, 25, 19], [9, 16, 10, 25, 16, 19], [1, 16, 1, 16], []⟩,
  ⟨[11, 25, 19], [1, 9, 4, 13, 25, 19], [4, 1, 4, 13, 1, 4], [0, 0, 1, 1]⟩,
  ⟨[11, 25, 19], [9, 7, 1, 25, 16, 19], [1, 7, 10, 7], [1, 1]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group09_checked : group09.all valid = true := by decide

def group10 : List Entry := [
  ⟨[11, 25, 19], [11, 7, 25, 9, 7, 19], [1, 7, 9, 7, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 13, 2, 13, 19], [1, 13, 2, 13, 1], []⟩,
  ⟨[11, 25, 19], [0, 7, 4, 1, 22, 19], [13, 16, 1, 16, 0, 9, 13], []⟩,
  ⟨[11, 25, 19], [0, 7, 10, 22, 13, 19], [10, 16, 0, 9, 16], [0, 0, 1, 1]⟩,
  ⟨[11, 25, 19], [0, 7, 13, 10, 22, 19], [13, 7, 10, 7, 0, 9, 13], [0, 0, 1, 1]⟩,
  ⟨[11, 25, 19], [11, 25, 4, 11, 4, 19], [1, 4, 11, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 16, 25, 0, 16, 19], [1, 16, 0, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group10_checked : group10.all valid = true := by decide

def group11 : List Entry := [
  ⟨[11, 25, 19], [0, 16, 1, 22, 13, 19], [4, 2, 11, 4, 1], [0, 0]⟩,
  ⟨[11, 25, 19], [11, 25, 4, 10, 4, 19], [1, 4, 10, 4, 1], []⟩,
  ⟨[11, 25, 19], [11, 25, 13, 1, 13, 19], [1, 13, 1, 13, 1], []⟩,
  ⟨[11, 25, 19], [9, 7, 10, 25, 7, 19], [10, 16, 10, 16], []⟩,
  ⟨[11, 25, 19], [11, 7, 25, 10, 7, 19], [1, 7, 10, 7, 1], []⟩,
  ⟨[11, 25, 19], [9, 16, 1, 25, 7, 19], [10, 7, 1, 7], [1, 1]⟩,
  ⟨[11, 25, 19], [11, 16, 25, 1, 16, 19], [1, 16, 1, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group11_checked : group11.all valid = true := by decide

def group12 : List Entry := [
  ⟨[11, 25, 19], [1, 9, 7, 25, 16, 19], [1, 7, 1, 10, 7, 1], [1, 1]⟩,
  ⟨[11, 25, 19], [1, 9, 25, 13, 4, 19], [1, 4, 1, 10, 4, 10], [0, 0, 1, 1]⟩,
  ⟨[11, 25, 19], [0, 16, 10, 22, 4, 19], [1, 16, 0, 9, 16], [1, 1]⟩,
  ⟨[11, 25, 19], [0, 7, 1, 22, 4, 19], [1, 7, 0, 9, 7], []⟩,
  ⟨[25, 22, 19], [25, 13, 22, 11, 13, 19], [1, 13, 11, 13, 1], []⟩,
  ⟨[25, 22, 19], [25, 13, 22, 9, 13, 19], [1, 13, 9, 13, 1], []⟩,
  ⟨[25, 22, 19], [25, 13, 22, 10, 13, 19], [1, 13, 10, 13, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group12_checked : group12.all valid = true := by decide

def group13 : List Entry := [
  ⟨[25, 22, 19], [25, 4, 22, 1, 4, 19], [1, 4, 1, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 4, 22, 2, 4, 19], [1, 4, 2, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 4, 22, 0, 4, 19], [1, 4, 0, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 9, 16, 19], [1, 16, 9, 16, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 11, 16, 19], [1, 16, 11, 16, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 10, 16, 19], [1, 16, 10, 16, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 7, 0, 7, 19], [1, 7, 0, 7, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group13_checked : group13.all valid = true := by decide

def group14 : List Entry := [
  ⟨[25, 22, 19], [25, 22, 7, 1, 7, 19], [1, 7, 1, 7, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 7, 2, 7, 19], [1, 7, 2, 7, 1], []⟩,
  ⟨[25, 22, 19], [25, 13, 22, 0, 13, 19], [1, 13, 0, 13, 1], []⟩,
  ⟨[25, 22, 19], [25, 4, 22, 9, 4, 19], [1, 4, 9, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 7, 11, 7, 19], [1, 7, 11, 7, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 2, 16, 19], [1, 16, 2, 16, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 7, 9, 7, 19], [1, 7, 9, 7, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group14_checked : group14.all valid = true := by decide

def group15 : List Entry := [
  ⟨[25, 22, 19], [25, 13, 22, 2, 13, 19], [1, 13, 2, 13, 1], []⟩,
  ⟨[25, 22, 19], [25, 4, 22, 11, 4, 19], [1, 4, 11, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 0, 16, 19], [1, 16, 0, 16, 1], []⟩,
  ⟨[25, 22, 19], [25, 4, 22, 10, 4, 19], [1, 4, 10, 4, 1], []⟩,
  ⟨[25, 22, 19], [25, 13, 22, 1, 13, 19], [1, 13, 1, 13, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 7, 10, 7, 19], [1, 7, 10, 7, 1], []⟩,
  ⟨[25, 22, 19], [25, 22, 16, 1, 16, 19], [1, 16, 1, 16, 1], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group15_checked : group15.all valid = true := by decide

def group16 : List Entry := [
  ⟨[2, 22, 25], [2, 22, 10, 6, 10, 25], [7, 10, 6, 10, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 1, 15, 1, 25], [7, 1, 15, 1, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 10, 8, 10, 25], [7, 10, 8, 10, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 1, 17, 1, 25], [7, 1, 17, 1, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 10, 7, 10, 25], [7, 10, 7, 10, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 1, 16, 1, 25], [7, 1, 16, 1, 7], []⟩,
  ⟨[2, 22, 25], [2, 4, 22, 6, 4, 25], [7, 4, 6, 4, 7], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group16_checked : group16.all valid = true := by decide

def group17 : List Entry := [
  ⟨[2, 22, 25], [2, 4, 22, 8, 4, 25], [7, 4, 8, 4, 7], []⟩,
  ⟨[2, 22, 25], [2, 4, 22, 7, 4, 25], [7, 4, 7, 4, 7], []⟩,
  ⟨[2, 22, 25], [2, 13, 22, 15, 13, 25], [7, 13, 15, 13, 7], []⟩,
  ⟨[2, 22, 25], [2, 13, 22, 17, 13, 25], [7, 13, 17, 13, 7], []⟩,
  ⟨[2, 22, 25], [2, 13, 22, 16, 13, 25], [7, 13, 16, 13, 7], []⟩,
  ⟨[2, 22, 25], [0, 7, 16, 10, 22, 25], [1, 7, 16, 10, 7, 16], [1, 1]⟩,
  ⟨[2, 22, 25], [2, 22, 1, 7, 1, 25], [7, 1, 7, 1, 7], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group17_checked : group17.all valid = true := by decide

def group18 : List Entry := [
  ⟨[2, 22, 25], [2, 22, 10, 16, 10, 25], [7, 10, 16, 10, 7], []⟩,
  ⟨[2, 22, 25], [0, 10, 4, 22, 13, 25], [4, 1, 4, 13, 1, 4], [0, 0, 1, 1]⟩,
  ⟨[2, 22, 25], [2, 22, 10, 15, 10, 25], [7, 10, 15, 10, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 1, 6, 1, 25], [7, 1, 6, 1, 7], []⟩,
  ⟨[2, 22, 25], [2, 13, 22, 7, 13, 25], [7, 13, 7, 13, 7], []⟩,
  ⟨[2, 22, 25], [2, 4, 22, 16, 4, 25], [7, 4, 16, 4, 7], []⟩,
  ⟨[2, 22, 25], [0, 10, 7, 16, 22, 25], [1, 7, 1, 10, 7, 1], [1, 1]⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group18_checked : group18.all valid = true := by decide

def group19 : List Entry := [
  ⟨[2, 22, 25], [2, 13, 22, 8, 13, 25], [7, 13, 8, 13, 7], []⟩,
  ⟨[2, 22, 25], [2, 4, 22, 17, 4, 25], [7, 4, 17, 4, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 10, 17, 10, 25], [7, 10, 17, 10, 7], []⟩,
  ⟨[2, 22, 25], [2, 22, 1, 8, 1, 25], [7, 1, 8, 1, 7], []⟩,
  ⟨[2, 22, 25], [2, 13, 22, 6, 13, 25], [7, 13, 6, 13, 7], []⟩,
  ⟨[2, 22, 25], [2, 4, 22, 15, 4, 25], [7, 4, 15, 4, 7], []⟩,
  ⟨[19, 4, 19, 25, 4, 25, 4, 25], [12, 3, 25], [5, 12], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group19_checked : group19.all valid = true := by decide

def group20 : List Entry := [
  ⟨[19, 4, 19, 25, 4, 25, 13, 25], [14, 5, 25], [3, 14], []⟩,
  ⟨[19, 25, 4, 19, 4, 25, 4, 19], [12, 5, 25], [3, 12], []⟩,
  ⟨[19, 25, 4, 19, 4, 25, 13, 19], [14, 3, 25], [5, 14], []⟩,
  ⟨[19, 4, 19, 4, 19, 25, 4, 25], [14, 3, 19], [5, 14], []⟩,
  ⟨[19, 4, 19, 4, 19, 25, 13, 25], [12, 5, 19], [3, 12], []⟩,
  ⟨[19, 22, 7, 25, 1, 4, 19, 22], [14, 5, 19], [1, 5, 14, 16, 4, 16, 1], []⟩,
  ⟨[19, 22, 7, 25, 1, 13, 19, 22], [12, 3, 19], [10, 3, 12, 7, 13, 7, 10], []⟩]
set_option maxRecDepth 30000 in
set_option maxHeartbeats 30000000 in
theorem group20_checked : group20.all valid = true := by decide

def catalogue := group00 ++ group01 ++ group02 ++ group03 ++ group04 ++ group05 ++ group06 ++ group07 ++ group08 ++ group09 ++ group10 ++ group11 ++ group12 ++ group13 ++ group14 ++ group15 ++ group16 ++ group17 ++ group18 ++ group19 ++ group20

theorem checked : catalogue.all valid = true := by
  simp only [catalogue, JointRoutes.all_app, group00_checked, group01_checked, group02_checked, group03_checked, group04_checked, group05_checked, group06_checked, group07_checked, group08_checked, group09_checked, group10_checked, group11_checked, group12_checked, group13_checked, group14_checked, group15_checked, group16_checked, group17_checked, group18_checked, group19_checked, group20_checked, Bool.and_self]

theorem forEveryPalette {e : Entry} (member : e ∈ catalogue) {C : Type} (paint : Sticker → C)
    {s : Sticker} (hs : s ∈ stickers) :
    paint (startAction e.anchor (route e) s) = paint (endAction (route e) s) := by
  have h := List.all_eq_true.mp checked e member
  let eq := fun x => decide (startAction e.anchor (route e) x = endAction (route e) x)
  have allEqual : stickers.all eq = true := by
    unfold valid at h
    cases hEq : stickers.all eq with
    | false => simp [eq] at hEq; simp [hEq] at h
    | true => rfl
  exact congrArg paint (of_decide_eq_true (List.all_eq_true.mp allEqual s hs))

theorem count : catalogue.length = 147 := by decide

end ShellReturns
