import JunctionGeometry

/- A bitmap index denotes the same h^-1*a for every returning word. All
   identities below use ordinary composition on sticker positions. -/
namespace BoundaryFibres
open CubeGeometry Junction

structure Bijection (X : Type) where
  f : X → X
  back : X → X
  left : ∀ x, back (f x) = x
  right : ∀ x, f (back x) = x

def Solved {X C : Type} (colour : X → C) (p : X → X) := ∀ x, colour (p x) = colour x

/-- If a^-1 v is an invisible residual h, then reversing that word on a
    in the same fixed frame solves precisely when a h^-1 a^-1 is invisible. -/
theorem inverse_transfer {X C : Type} (colour : X → C) (a v h : Bijection X)
    (endpoint : ∀ x, a.back (v.f x) = h.f x) :
    Solved colour (fun x => a.f (v.back x)) ↔
    Solved colour (fun x => a.f (h.back (a.back x))) := by
  have e (x : X) : h.back (a.back x) = v.back x := by
    have eq := endpoint (v.back x)
    rw [v.right] at eq
    rw [eq, h.left]
  simp only [Solved, e]

/-- A fibre source may change the representative by a*t. If a*t*b=h,
    the actual starting residual h^-1*a followed by t*b is the identity. -/
theorem aligned_seed {X : Type} (a h : Bijection X) (t b : X → X)
    (reaches : ∀ x, a.f (t (b x)) = h.f x) (x : X) :
    h.back (a.f (t (b x))) = x := by rw [reaches, h.left]

/-- If a word solves the lift indexed by h, appending a subgroup move s
    to that word solves the lift indexed by h*s. -/
theorem propagate {X : Type} (a h s : Bijection X) (word : X → X)
    (old : ∀ x, h.back (a.f (word x)) = x) (x : X) :
    s.back (h.back (a.f (word (s.f x)))) = x := by rw [old, s.left]

/-- A reduced representative preserves the centre colour partition, so the
    pulled-back partition of z*W depends only on W. -/
theorem fixed_blocks {X C : Type} (c : X → C) (z w : X → X) (hz : ∀ x, c (z x) = c x)
    (x y : X) : c (z (w x)) = c (z (w y)) ↔ c (w x) = c (w y) := by simp only [hz]

def inner : List Nat := [1,19]
def cycleWord : List Nat := [21,33,12,2,18,2,8,21,5,6,0,20,8,3,23,6,0,14,35,23]

instance : Inhabited Sticker := ⟨⟨⟨0,0,0⟩,⟨0,0,0⟩⟩⟩

def cycleExpected (s : Sticker) : Sticker :=
  if s = stickers.get! 5 then stickers.get! 6 else if s = stickers.get! 6 then stickers.get! 9
  else if s = stickers.get! 9 then stickers.get! 5 else s

set_option maxRecDepth 20000 in
set_option maxHeartbeats 12000000 in
theorem invisible_cycle : cycleWord.all (· < 36) = true ∧
    stickers.all (fun s => decide (sourceOf pullTurn cycleWord s = cycleExpected s ∧
      (sourceOf pullTurn cycleWord s).normal = s.normal)) = true := by decide

def centerSlot (s : Sticker) : Bool :=
  ([s.pos.x,s.pos.y,s.pos.z].filter (fun t => decide (t.natAbs = 3))).length == 1

def centerIntersection := normals.map fun a => normals.map fun b =>
  (stickers.filter fun s => centerSlot s && decide (s.normal = a) &&
      decide ((pullTurn 19 s).normal = b)).length

set_option maxRecDepth 20000 in
set_option maxHeartbeats 8000000 in
theorem physical_center_intersections : centerIntersection =
    [[4,0,0,0,0,0],[0,2,0,0,2,0],[0,0,2,0,0,2],
     [0,0,0,4,0,0],[0,2,0,0,2,0],[0,0,2,0,0,2]] := by decide

set_option maxRecDepth 20000 in
set_option maxHeartbeats 8000000 in
theorem outer_preserves_center_blocks : (List.range 18).all (fun m =>
    (stickers.filter centerSlot).all (fun s => decide ((pullTurn m s).normal = s.normal))) = true := by decide

structure Closing where
  setup : List Nat
  wide : Nat
  outer : List Nat
  frame : List Nat

def closings : List Closing := [
  ⟨[],19,[1],[]⟩, ⟨[],28,[1],[0,0]⟩,
  ⟨[3,14,1,10,5,12],19,[0,4,13,0,11,7,16,9],[]⟩,
  ⟨[3,14,1,10,5,12],28,[0,4,13,0,11,7,16,9],[0,0]⟩,
  ⟨[4,13,7,16],19,[0,4,13,2,9,7,16,9],[0,0]⟩,
  ⟨[4,13,7,16],28,[0,4,13,2,9,7,16,9],[]⟩,
  ⟨[4,7,16,13],19,[10],[0,0]⟩, ⟨[4,7,16,13],28,[10],[]⟩]

def closedAction (r : Closing) (s : Sticker) := symbol (sourceOf pullTurn
  (inv r.setup ++ inner ++ r.setup ++ [r.wide]) (sourceOf framePull r.frame s))
def outerAction (r : Closing) (s : Sticker) := symbol (sourceOf pullTurn r.outer s)

set_option maxRecDepth 20000 in
set_option maxHeartbeats 30000000 in
theorem checked_closings : closings.all (fun r => stickers.all
    (fun s => decide (closedAction r s = outerAction r s))) = true := by decide

theorem every_palette {C : Type} (colour : Sticker → C) {r : Closing} (hr : r ∈ closings)
    {s : Sticker} (hs : s ∈ stickers) : colour (closedAction r s) = colour (outerAction r s) :=
  congrArg colour (of_decide_eq_true (List.all_eq_true.mp (List.all_eq_true.mp checked_closings r hr) s hs))

set_option maxRecDepth 20000 in
theorem counts : 73728 * 1296 = 24^6/2 ∧ 4*1520640 = 6082560 ∧
    19508428800 * 71 = 1385098444800 ∧ 19508428800 * 87 = 1697233305600 ∧
    19508428800 * 2217093120 = 43252003274489856000 ∧
    (2217093120+3*25920+3*321408+2*72+2*8640+2*2880+2*216+77760)/16 = 138639780 := by decide
end BoundaryFibres
