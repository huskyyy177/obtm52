import JunctionGeometry

namespace JointRoutes
open CubeGeometry Junction

/-- Alternative reductions all start at z times the inverse of the anchor.
    The outer word shows the effect on the residual, and is not a paid part
    of the reduction. `frame` is a list of proper whole-cube rotations. -/
structure Route where
  word : List Nat
  outer : List Nat
  frame : List Nat

def startAction (anchor : List Nat) (r : Route) (s : Sticker) : Sticker :=
  symbol (sourceOf pullTurn (inv anchor ++ r.word) (sourceOf framePull r.frame s))

def endAction (r : Route) (s : Sticker) : Sticker := symbol (sourceOf pullTurn r.outer s)

def valid (anchor : List Nat) (r : Route) : Bool :=
  anchor.length == 16 && anchor.all (stage.contains ·) &&
  r.word.length == anchor.length && r.word.all (stage.contains ·) &&
  r.outer.all (· < 18) && r.frame.all (· < 2) &&
  stickers.all (fun s => decide (startAction anchor r s = endAction r s))

theorem forEveryResidual {anchor : List Nat} {r : Route} (h : valid anchor r = true)
    {C : Type} (paint : Sticker → C) {s : Sticker} (hs : s ∈ stickers) :
    paint (startAction anchor r s) = paint (endAction r s) := by
  have eq : stickers.all (fun x => decide (startAction anchor r x = endAction r x)) = true := by
    unfold valid at h
    cases e : stickers.all (fun x => decide (startAction anchor r x = endAction r x)) with
    | false => simp [e] at h
    | true => rfl
  exact congrArg paint (of_decide_eq_true (List.all_eq_true.mp eq s hs))

theorem all_app {A : Type} (p : A → Bool) (a b : List A) :
    (a ++ b).all p = (a.all p && b.all p) := by
  induction a with
  | nil => rfl
  | cons x xs ih =>
    change (p x && (xs ++ b).all p) = ((p x && xs.all p) && b.all p)
    rw [ih]
    cases p x <;> rfl

end JointRoutes
