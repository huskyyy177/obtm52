import Lean

/- Geometric half-turns. Coordinates and outward normals are rotated together.
   There are no imported sticker permutations, search traces or native_decide. -/
namespace CubeGeometry

structure V where
  x : Int
  y : Int
  z : Int
deriving DecidableEq, Repr

inductive Axis | x | y | z deriving DecidableEq
def component (a : Axis) (v : V) : Int := match a with
  | .x => v.x | .y => v.y | .z => v.z
def half (a : Axis) (v : V) : V := match a with
  | .x => ⟨v.x,-v.y,-v.z⟩ | .y => ⟨-v.x,v.y,-v.z⟩ | .z => ⟨-v.x,-v.y,v.z⟩

structure Sticker where
  pos : V
  normal : V
deriving DecidableEq, Repr

def coords : List Int := [-3,-1,1,3]
def normals : List V := [⟨0,1,0⟩,⟨1,0,0⟩,⟨0,0,1⟩,⟨0,-1,0⟩,⟨-1,0,0⟩,⟨0,0,-1⟩]
def dot (v n : V) : Int := v.x*n.x + v.y*n.y + v.z*n.z
def stickers : List Sticker :=
  normals.bind fun n => coords.bind fun x => coords.bind fun y => coords.bind fun z =>
  let p : V := ⟨x,y,z⟩
  if dot p n = 3 then [⟨p,n⟩] else []

def spin (a : Axis) (s : Sticker) : Sticker := ⟨half a s.pos, half a s.normal⟩
structure Move where
  axis : Axis
  sign : Int
  threshold : Int
def pull (m : Move) (s : Sticker) : Sticker :=
  if m.sign * component m.axis s.pos ≥ m.threshold then spin m.axis s else s

-- The moves here are involutions. For a printed word [a,b], the old sticker
-- occupying a given final slot is obtained by applying pull(a) to pull(b)(s).
def source : List Move → Sticker → Sticker
  | [], s => s
  | m::ms, s => pull m (source ms s)

def compress (x : Int) : Int := if x.natAbs = 3 then x else 0
def symbol (s : Sticker) : Sticker :=
  ⟨⟨compress s.pos.x,compress s.pos.y,compress s.pos.z⟩,s.normal⟩
def Uwide : Move := ⟨.y,1,1⟩
def R : Move := ⟨.x,1,3⟩
def L : Move := ⟨.x,-1,3⟩
def F : Move := ⟨.z,1,3⟩
def B : Move := ⟨.z,-1,3⟩
def returnWord := [R,L,F,B,Uwide]
def outerWord := [R,F,R,F,B,R,F,L]
-- A proper whole-cube 180-degree rotation around the vertical axis, at zero cost.
def lhs (s : Sticker) := symbol (source (Uwide :: returnWord) (spin .y s))
def rhs (s : Sticker) := symbol (source outerWord s)

set_option maxRecDepth 20000 in
theorem sticker_count : stickers.length = 96 := by decide

set_option maxRecDepth 20000 in
set_option maxHeartbeats 8000000 in
theorem checked_slots : (stickers.all (fun s => decide (lhs s = rhs s))) = true := by decide

/-- Arbitrary palette; the proof compares 54 virtual facelet symbols rather
    than the six fixed colours of a particular solve. -/
theorem shortcut_for_every_lift {C : Type} (colour : Sticker → C)
    (s : Sticker) (legalSlot : s ∈ stickers) : colour (lhs s) = colour (rhs s) :=
  congrArg colour (of_decide_eq_true (List.all_eq_true.mp checked_slots s legalSlot))

theorem word_costs : returnWord.length = 5 ∧ outerWord.length = 8 := by decide

end CubeGeometry
