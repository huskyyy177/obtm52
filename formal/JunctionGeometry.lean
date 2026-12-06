import CubeGeometry

/- Layer action for quarter turns, independently constructed from integer
   geometry. IDs 0..35 are URFDLB then the six wide faces, each with powers
   1,2,3. A frame turn in the table rotates the entire cube for free. -/
namespace Junction
open CubeGeometry

def quarter (a : Axis) (sign : Int) (v : V) : V := match a with
  | .x => ⟨v.x, sign*v.z, -sign*v.y⟩
  | .y => ⟨-sign*v.z, v.y, sign*v.x⟩
  | .z => ⟨sign*v.y, -sign*v.x, v.z⟩

def powTurn (a : Axis) (sign : Int) (n : Nat) (v : V) : V :=
  match n with
  | 0 => v
  | k+1 => quarter a sign (powTurn a sign k v)

def rotate (a : Axis) (sign : Int) (p : Nat) (s : Sticker) : Sticker :=
  ⟨powTurn a sign p s.pos, powTurn a sign p s.normal⟩

def pullTurn (m : Nat) (s : Sticker) : Sticker :=
  let f := (m/3)%6
  let a : Axis := match f%3 with | 0 => .y | 1 => .x | _ => .z
  let sign : Int := if f < 3 then 1 else -1
  let threshold : Int := if m < 18 then 3 else 1
  if sign * component a s.pos ≥ threshold then rotate a sign (3-m%3) s else s

def framePull (f : Nat) (s : Sticker) : Sticker :=
  rotate (if f = 0 then .y else .x) 1 3 s

def sourceOf (move : Nat → Sticker → Sticker) : List Nat → Sticker → Sticker
  | [], s => s
  | m::w, s => move m (sourceOf move w s)

def inv (w : List Nat) := w.reverse.map (fun m => m / 3 * 3 + (2-m%3))

structure Witness where
  anchor : List Nat
  rewind : List Nat
  solution : List Nat
  outer : List Nat
  frame : List Nat
  prefixBudget : Nat
  cap : Nat

def stage : List Nat := [0,1,2,4,6,7,8,9,10,11,13,15,16,17,19,22,25,28,31,34]

def lhs (r : Witness) (s : Sticker) := symbol (sourceOf pullTurn
    (inv r.anchor ++ r.rewind ++ r.solution) (sourceOf framePull r.frame s))
def rhs (r : Witness) (s : Sticker) := symbol (sourceOf pullTurn r.outer s)

def valid (r : Witness) : Bool :=
  r.anchor.length == 16 && r.anchor.all (stage.contains ·) &&
  r.rewind.all (· < 36) && r.solution.all (· < 36) && r.outer.all (· < 18) &&
  r.frame.all (· < 2) && r.prefixBudget + r.rewind.length == 17 &&
  r.prefixBudget + r.solution.length + 20 == r.cap &&
  stickers.all (fun s => decide (lhs r s = rhs r s))

theorem lift {r : Witness} (proof : valid r = true) {P : Type}
    (palette : Sticker → P) {s : Sticker} (hs : s ∈ stickers) :
    palette (lhs r s) = palette (rhs r s) := by
  have h : stickers.all (fun s => decide (lhs r s = rhs r s)) = true := by
    unfold valid at proof
    cases hx : stickers.all (fun s => decide (lhs r s = rhs r s)) with
    | false => simp [hx] at proof
    | true => rfl
  exact congrArg palette (of_decide_eq_true (List.all_eq_true.mp h s hs))

end Junction
