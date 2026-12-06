import FarRowCover
import CoarseFrontier
import TerminalSeed
import MatchingCover
import EntranceExample
import SignedH
import ShellReturns
import ShellTransport
import JointRouteCertificates
import BoundaryFibres
import CubeGeometry
import JunctionCertificates
import JunctionEntry
import CubeExceptions

namespace CubeBounds

/-- Physical moves have already been passed to the quotient by free rotations. -/
def run {X M : Type} (step : X → M → X) (x : X) : List M → X
  | [] => x
  | m :: w => run step (step x m) w

theorem run_append {X M : Type} (s : X → M → X) (a b : List M) (x : X) :
    run s x (a ++ b) = run s (run s x a) b := by
  induction a generalizing x with
  | nil => rfl
  | cons m _ ih => exact ih (s x m)

def Reaches {X M : Type} (s : X → M → X) (x : X) (p : X → Prop) (n : Nat) : Prop :=
  ∃ w : List M, w.length ≤ n ∧ p (run s x w)

theorem reaches_mono {X M : Type} {s : X → M → X} {x : X} {p : X → Prop}
    {n m : Nat} (h : Reaches s x p n) (le : n ≤ m) : Reaches s x p m := by
  obtain ⟨w, hw, hp⟩ := h
  exact ⟨w, Nat.le_trans hw le, hp⟩

theorem reaches_join {X M : Type} {s : X → M → X} {x : X} {p q : X → Prop}
    {a b : Nat} (h : Reaches s x p a) (g : ∀ y, p y → Reaches s y q b) : Reaches s x q (a+b) := by
  obtain ⟨u, hu, hp⟩ := h
  obtain ⟨v, hv, hq⟩ := g _ hp
  exact ⟨u ++ v, by rw [List.length_append]; omega, by rwa [run_append]⟩

/-- A short entrance for one of the three opposite colour pairs suffices.
    The seven-step statement is the external all-pairings first-interface
    theorem. All later quantifiers still range over physical positions. -/
theorem prefix_axis_cap {X M A : Type} (s : X → M → X) (start : X)
    (first : A → X → Prop) (entry reduced solved : X → Prop) (d : Nat)
    (chosen : ∃ a, Reaches s start (first a) d)
    (seven : ∀ a y, first a y → Reaches s y entry 7)
    (sixteen : ∀ y, entry y → Reaches s y reduced 16)
    (twenty : ∀ y, reduced y → Reaches s y solved 20) :
    Reaches s start solved (d+43) := by
  obtain ⟨a, path⟩ := chosen
  have finish := reaches_join (reaches_join (reaches_join path (seven a)) sixteen) twenty
  exact reaches_mono finish (by omega)

/-- For integral counts the gap between two consecutive roots has no
    admissible positive incidence. This gives the second-moment union bound
    used in the paper, without independence of the events. -/
theorem incidence_pointwise (x t : Nat) (h : 0 < x) :
    2*t*x ≤ x*(x-1) + t*(t+1) := by
  obtain ⟨y, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : x ≠ 0)
  simp only [Nat.succ_sub_one]
  by_cases smaller : y < t
  · have eq : t = y + (t-y) := by omega
    have step : t-y = (t-y-1)+1 := by omega
    generalize _help : t-y-1 = k at step
    have replaced : t = y+k+1 := by omega
    rw [replaced]
    simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one,
      Nat.mul_assoc, Nat.succ_eq_add_one, Nat.mul_comm k y, Nat.mul_comm k 2, Nat.mul_comm y 2]
    have nonnegative : (0 : Int) ≤ (k : Int) * (k : Int) := Int.mul_nonneg (by omega) (by omega)
    omega
  · have replaced : y = t+(y-t) := by omega
    generalize help : y-t = k at replaced
    rw [replaced]
    simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one,
      Nat.mul_assoc, Nat.succ_eq_add_one, Nat.mul_comm k t, Nat.mul_comm k 2, Nat.mul_comm t 2]
    have nonnegative : (0 : Int) ≤ (k : Int) * (k : Int) := Int.mul_nonneg (by omega) (by omega)
    omega

/-- Form of the external stage bounds. No assumption whatsoever on the
    radius of the boundary, and no global 51/52 theorem as a field. -/
structure Stages (X M : Type) where
  step : X → M → X
  legal : X → Prop
  entry : X → Prop
  reduced : X → Prop
  boundary : X → Prop
  solved : X → Prop
  isStage : M → Prop
  prefix17 : ∀ x, legal x → Reaches step x entry 17
  stage16 : ∀ y, entry y → ∃ w : List M,
    w.length ≤ 16 ∧ (∀ m ∈ w, isStage m) ∧ reduced (run step y w)
  outer20 : ∀ z, reduced z → Reaches step z solved 20
  predecessor : ∀ z m, isStage m → reduced (step z m) → reduced z ∨ boundary z

theorem split_last {M : Type} (w : List M) : w = [] ∨ ∃ u m, w = u ++ [m] := by
  induction w with
  | nil => exact Or.inl rfl
  | cons a t ih =>
    rcases ih with rfl | ⟨u,m,rfl⟩
    · exact Or.inr ⟨[], a, rfl⟩
    · exact Or.inr ⟨a :: u, m, rfl⟩

abbrev Covers {X M : Type} (f : Stages X M) (B : Nat) :=
  ∀ y, f.boundary y → Reaches f.step y f.solved B

theorem global_of_boundary {X M : Type} (f : Stages X M) (B : Nat)
    (cover : Covers f B) : ∀ x, f.legal x → Reaches f.step x f.solved (17 + max 20 (15+B)) := by
  intro x hx
  apply reaches_join (f.prefix17 x hx)
  intro y hy
  obtain ⟨w, hl, hall, hr⟩ := f.stage16 y hy
  -- The supplied word need not be shortest: take its FIRST visit to R.
  have first : ∀ (v : List M) (z : X), v.length ≤ 16 →
      (∀ m ∈ v, f.isStage m) → f.reduced (run f.step z v) →
      f.reduced z ∨ Reaches f.step z f.boundary 15 := by
    intro v
    generalize he : v.length = n
    induction n using Nat.strongInductionOn generalizing v with
    | ind n ih =>
      intro z len ok endR
      rcases split_last v with rfl | ⟨u,m,rfl⟩
      · exact Or.inl endR
      have lg : u.length+1 = n := by simpa using he
      have hm : f.isStage m := ok m (List.mem_append_of_mem_right u (List.Mem.head []))
      have hp : f.reduced (f.step (run f.step z u) m) := by
        simpa [run_append, run] using endR
      rcases f.predecessor _ m hm hp with old | edge
      · exact ih u.length (by omega) u rfl z (by omega) (fun a ha => ok a (List.mem_append_of_mem_left _ ha)) old
      · exact Or.inr ⟨u, by omega, edge⟩
  rcases first w y hl hall hr with old | edge
  · exact reaches_mono (f.outer20 y old) (by omega)
  · exact reaches_mono (reaches_join edge cover) (by omega)

theorem bound50_if {X M : Type} (f : Stages X M) (h : Covers f 18) :
    ∀ x, f.legal x → Reaches f.step x f.solved 50 := global_of_boundary f 18 h

theorem bound52_if {X M : Type} (f : Stages X M) (h : Covers f 20) :
    ∀ x, f.legal x → Reaches f.step x f.solved 52 := global_of_boundary f 20 h

theorem bound51_if {X M : Type} (f : Stages X M) (h : Covers f 19) :
    ∀ x, f.legal x → Reaches f.step x f.solved 51 := global_of_boundary f 19 h

/-- Cover one representative of each boundary symmetry class. `transport`
    must relate all physical lifts, not just quotient coordinates. -/
structure FibreReduction (X M K : Type) (f : Stages X M) where
  fibre : K → X → Prop
  representative : K → K
  enumerated : K → Prop
  partition : ∀ x, f.boundary x → ∃ k, fibre k x
  listed : ∀ k, enumerated (representative k)
  transport : ∀ k x B, fibre k x →
    (∀ y, fibre (representative k) y → Reaches f.step y f.solved B) →
    Reaches f.step x f.solved B

theorem global_of_fibre_representatives {X M K : Type} (f : Stages X M)
    (r : FibreReduction X M K f) (B : Nat)
    (verified : ∀ k, r.enumerated k → ∀ y, r.fibre k y → Reaches f.step y f.solved B) :
    ∀ x, f.legal x → Reaches f.step x f.solved (17 + max 20 (15+B)) := by
  apply global_of_boundary f B
  intro x hx
  obtain ⟨k, hk⟩ := r.partition x hx
  exact r.transport k x B hk (verified _ (r.listed k))

/-- A shorter reduction may depend on the full starting position. -/
theorem global_of_junction {X M : Type} (f : Stages X M) (b : Nat)
    (gate : ∀ x, f.legal x → ∃ u : List M, u.length ≤ 17 ∧
      ((f.entry (run f.step x u) ∧ u.length + 16 ≤ b) ∨
       (∃ v : List M, u.length + v.length ≤ b ∧ f.reduced (run f.step (run f.step x u) v)))) :
    ∀ x, f.legal x → Reaches f.step x f.solved (b+20) := by
  intro x hx
  obtain ⟨u, _, h⟩ := gate x hx
  have mid : Reaches f.step x f.reduced b := by
    rcases h with ⟨he, budget⟩ | ⟨v, budget, hr⟩
    · obtain ⟨v, hv, _, hr⟩ := f.stage16 _ he
      exact ⟨u++v, by rw [List.length_append]; omega, by rwa [run_append]⟩
    · exact ⟨u++v, by rw [List.length_append]; omega, by rwa [run_append]⟩
  exact reaches_join mid f.outer20

/-- At b=32 only a 17-turn prefix needs the cover hypothesis. At b=31,
    prefixes of lengths 16 and 17 can need a new continuation. -/
theorem global_of_tight_entries {X M : Type} (f : Stages X M) (b : Nat)
    (tight : ∀ x, f.legal x → ∀ u : List M, u.length ≤ 17 → f.entry (run f.step x u) →
      b < u.length + 16 → ∃ t v : List M, t.length ≤ 17 ∧ t.length + v.length ≤ b ∧
        f.reduced (run f.step (run f.step x t) v)) :
    ∀ x, f.legal x → Reaches f.step x f.solved (b+20) := by
  apply global_of_junction f b
  intro x hx
  obtain ⟨u,hu,he⟩ := f.prefix17 x hx
  by_cases h : u.length + 16 ≤ b
  · exact ⟨u,hu,Or.inl ⟨he,h⟩⟩
  · obtain ⟨t,v,ht,hv,hr⟩ := tight x hx u hu he (by omega)
    exact ⟨t,ht,Or.inr ⟨v,hv,hr⟩⟩

/-- Two equal-cost terminal choices. Matching BOTH bad endpoints is the only
    obstruction. The choice of sign may depend on the actual incoming lift. -/
theorem sign_pair_finish {X M : Type} (s : X → M → X) (e target : X → Prop)
    (B : Nat) (x : X) (cw ccw : M)
    (separate : e (s x cw) → ¬e (s x ccw))
    (good₁ : ¬e (s x cw) → Reaches s (s x cw) target B)
    (good₂ : ¬e (s x ccw) → Reaches s (s x ccw) target B) : Reaches s x target (1+B) := by
  have extend (m : M) (h : Reaches s (s x m) target B) : Reaches s x target (1+B) := by
    obtain ⟨w,hw,hg⟩ := h
    exact ⟨m::w, by simp; omega, hg⟩
  rcases Classical.em (e (s x cw)) with bad | bad
  · exact extend ccw (good₂ (separate bad))
  · exact extend cw (good₁ bad)

/-- Positive subgroup-entry distance; all but its last move have been fixed.
    Only a pairwise exception check is needed after that prefix. -/
theorem signed_bridge {X M : Type} (s : X → M → X) (e target : X → Prop)
    (B : Nat) (x : X) (u : List M) (cw ccw : M)
    (separate : e (s (run s x u) cw) → ¬e (s (run s x u) ccw))
    (good₁ : ¬e (s (run s x u) cw) → Reaches s (s (run s x u) cw) target B)
    (good₂ : ¬e (s (run s x u) ccw) → Reaches s (s (run s x u) ccw) target B) :
    Reaches s x target (u.length+1+B) := by
  obtain ⟨w,hw,hg⟩ := sign_pair_finish s e target B (run s x u) cw ccw separate good₁ good₂
  exact ⟨u++w, by rw [List.length_append]; omega, by rwa [run_append]⟩

/-- A list of reductions with different costs or residual effects. The union
    may be chosen separately for each lift z. `realize` is the link from each
    endpoint predicate to a physical continuation, including its frame. -/
theorem joint_entry_cover {X M Z I : Type} (s : X → M → X) (target : X → Prop)
    (start : Z → X) (block : Z → Prop) (choices : List I) (word : I → List M)
    (covered : I → Z → Prop) (tail : I → Nat) (B : Nat)
    (emptyIntersection : ∀ z, block z → ¬(∀ i ∈ choices, ¬ covered i z))
    (realize : ∀ i ∈ choices, ∀ z, covered i z → Reaches s (run s (start z) (word i)) target (tail i))
    (price : ∀ i ∈ choices, (word i).length + tail i ≤ B) :
    ∀ z, block z → Reaches s (start z) target B := by
  intro z hz
  have chosen : ∃ i ∈ choices, covered i z := by
    apply Classical.byContradiction
    intro missing
    exact emptyIntersection z hz (fun i hi ok => missing ⟨i,hi,ok⟩)
  obtain ⟨i,hi,good⟩ := chosen
  obtain ⟨v,hv,done⟩ := realize i hi z good
  have budget := price i hi
  exact ⟨word i ++ v, by rw [List.length_append]; omega, by rwa [run_append]⟩

/-- Use the published 17/16/20 bounds directly on easy inputs. Only a
    genuinely tight prefix/anchor pair needs a joint residual certificate. -/
theorem global_of_joint_tight {X M : Type} (f : Stages X M) (B : Nat)
    (tight : ∀ x, f.legal x → ∀ u : List M, u.length ≤ 17 → f.entry (run f.step x u) →
      ∀ a : List M, a.length ≤ 16 → (∀ m ∈ a, f.isStage m) →
      f.reduced (run f.step (run f.step x u) a) → B < u.length + a.length + 20 →
      ∃ v : List M, u.length + v.length ≤ B ∧ f.solved (run f.step (run f.step x u) v)) :
    ∀ x, f.legal x → Reaches f.step x f.solved B := by
  intro x hx
  obtain ⟨u,hu,he⟩ := f.prefix17 x hx
  obtain ⟨a,ha,hm,hr⟩ := f.stage16 _ he
  by_cases h : u.length + a.length + 20 ≤ B
  · obtain ⟨v,hv,done⟩ := f.outer20 _ hr
    exact ⟨u ++ (a ++ v), by simp only [List.length_append]; omega, by simpa only [run_append] using done⟩
  · obtain ⟨v,hv,done⟩ := tight x hx u hu he a ha hm hr (by omega)
    exact ⟨u ++ v, by rwa [List.length_append], by rwa [run_append]⟩

/-- On a first (shortest) projected passage to the reduction target, remove
    the final k steps. Its remaining distance is exactly k, even when the
    ambient state carries further, invisible residual data. -/
def shellAt {X M : Type} (s : X → M → X) (allowed : M → Prop)
    (target : X → Prop) (k : Nat) (x : X) : Prop :=
  (∃ w : List M, w.length = k ∧ (∀ m ∈ w, allowed m) ∧ target (run s x w)) ∧
  (∀ w : List M, (∀ m ∈ w, allowed m) → target (run s x w) → k ≤ w.length)

private theorem least_bounded (P : Nat → Prop) (n : Nat) (hn : ∃ j, j ≤ n ∧ P j) :
    ∃ j, j ≤ n ∧ P j ∧ ∀ i, P i → j ≤ i := by
  induction n with
  | zero =>
    obtain ⟨j,hj,h⟩ := hn
    exact ⟨j,hj,h,fun _ _ => by omega⟩
  | succ n ih =>
    by_cases smaller : ∃ j, j ≤ n ∧ P j
    · obtain ⟨j,hj,h,least⟩ := ih smaller
      exact ⟨j,by omega,h,least⟩
    · obtain ⟨j,hj,h⟩ := hn
      exact ⟨j,hj,h,fun i hi => by
        apply Classical.byContradiction
        intro bad
        exact smaller ⟨i,by omega,hi⟩⟩

private theorem take_length_le {M : Type} (a : List M) (n : Nat) (h : n ≤ a.length) :
    (a.take n).length = n := by
  induction n generalizing a with
  | zero => rfl
  | succ n ih =>
    cases a with
    | nil => simp at h
    | cons x xs =>
      simp only [List.length_cons] at h
      change (xs.take n).length + 1 = n + 1
      rw [ih xs (by omega)]

private theorem all_append_words {M : Type} (p t : List M) (allowed : M → Prop)
    (hp : ∀ m ∈ p, allowed m) (ht : ∀ m ∈ t, allowed m) : ∀ m ∈ p++t, allowed m := by
  induction p with
  | nil => exact ht
  | cons x xs ih =>
    intro m hm
    cases hm with
    | head => exact hp _ (List.Mem.head _)
    | tail _ rest => exact ih (fun n hn => hp n (List.Mem.tail _ hn)) m rest

theorem split_at_shell {X M : Type} (s : X → M → X) (allowed : M → Prop) (target : X → Prop)
    (y : X) (k N : Nat) (path : ∃ w : List M, w.length ≤ N ∧ (∀ m ∈ w, allowed m) ∧ target (run s y w)) :
    Reaches s y target (k-1) ∨ Reaches s y (shellAt s allowed target k) (N-k) := by
  let P := fun d => ∃ w : List M, w.length = d ∧ (∀ m ∈ w, allowed m) ∧ target (run s y w)
  obtain ⟨w,len,allowedW,doneW⟩ := path
  obtain ⟨d,hd,⟨a,ha,ok,done⟩,least⟩ := least_bounded P N ⟨w.length,len,w,rfl,allowedW,doneW⟩
  by_cases h : d < k
  · exact Or.inl ⟨a,by omega,done⟩
  · let p := a.take (d-k)
    let v := a.drop (d-k)
    have split : p ++ v = a := List.take_append_drop _ _
    have both : p.length + v.length = d := by rw [← List.length_append, split, ha]
    have lp : p.length = d-k := take_length_le a _ (by omega)
    have lv : v.length = k := by omega
    have prefixAllowed : ∀ m ∈ p, allowed m := fun m hm => ok m (split ▸ List.mem_append_of_mem_left v hm)
    have suffixAllowed : ∀ m ∈ v, allowed m := fun m hm => ok m (split ▸ List.mem_append_of_mem_right p hm)
    have arrived : target (run s (run s y p) v) := by rw [← run_append,split]; exact done
    apply Or.inr
    refine ⟨p,by omega,⟨v,lv,suffixAllowed,arrived⟩,?_⟩
    intro t ht finish
    have shorter : P (p++t).length := by
      refine ⟨p++t,rfl,?_,by rwa [run_append]⟩
      exact all_append_words p t allowed prefixAllowed ht
    have minimal := least _ shorter
    rw [List.length_append] at minimal
    omega

/-- If each eligible word changes the residual by a known action, a bad
    source must belong to every pulled-back exception list. Explicit tails
    only have to cover that intersection. This applies to the 264-point H
    inventory as well as to signed pairs. -/
theorem cover_exception_intersection {Z I : Type} (choices : List I) (base : Z → Prop)
    (effect : I → Z → Z) (bad : Z → Prop) (wins : I → Z → Prop)
    (outside : ∀ i ∈ choices, ∀ z, base z → ¬bad (effect i z) → wins i z)
    (extras : ∀ z, base z → (∀ i ∈ choices, bad (effect i z)) → ∃ i ∈ choices, wins i z) :
    ∀ z, base z → ∃ i ∈ choices, wins i z := by
  intro z hz
  apply Classical.byContradiction
  intro missing
  apply missing
  apply extras z hz
  intro i hi
  apply Classical.byContradiction
  intro good
  exact missing ⟨i,hi,outside i hi z hz good⟩

/-- A physical prefix ending on a complete centre-distance shell, followed
    by a matching-dependent entrance route, lifts to the entire cube. -/
theorem centre_shell_lift {X M : Type} (s : X → M → X) (x : X)
    (covered entry reduced solved : X → Prop) (d k b : Nat)
    (hk : k ≤ d) (path : Reaches s x covered (d-k))
    (hit : ∀ y, covered y → Reaches s y entry (k+b))
    (reduce : ∀ y, entry y → Reaches s y reduced 16)
    (finish : ∀ y, reduced y → Reaches s y solved 20) :
    Reaches s x solved (d+b+36) := by
  have joined := reaches_join (reaches_join (reaches_join path hit) reduce) finish
  exact reaches_mono joined (by omega)

/-- A wing permutation injects the pulled-back exceptions into the terminal
    exception set. The subtype domains contain exactly the exceptions. -/
theorem inject_exception_pullback {A B : Type} (f : A → B) (bad : B → Prop)
    (inj : ∀ x y, f x = f y → x = y) :
    ∃ lift : {x : A // bad (f x)} → {y : B // bad y},
      ∀ u v, lift u = lift v → u = v := by
  refine ⟨fun u => ⟨f u.val, u.property⟩, ?_⟩
  intro u v eq
  rcases u with ⟨u, hu⟩
  rcases v with ⟨v, hv⟩
  have uv : u = v := inj u v (congrArg (fun t : {y : B // bad y} => t.val) eq)
  cases uv
  rfl

/-- A physical path along a shortest projected route has a last k-move
    suffix. A uniform cap on that sphere suffices, including at short entries. -/
theorem suffix_global {X M : Type} (f : Stages X M) (k C : Nat)
    (cover : ∀ y, shellAt f.step f.isStage f.reduced k y → Reaches f.step y f.solved C) :
    ∀ x, f.legal x → Reaches f.step x f.solved (17 + max (k-1+20) (16-k+C)) := by
  intro x hx
  apply reaches_join (f.prefix17 x hx)
  intro y hy
  rcases split_at_shell f.step f.isStage f.reduced y k 16 (f.stage16 y hy) with easy | hard
  · exact reaches_mono (reaches_join easy f.outer20) (Nat.le_max_left _ _)
  · exact reaches_mono (reaches_join hard cover) (Nat.le_max_right _ _)

theorem bound52_of_three_shell {X M : Type} (f : Stages X M)
    (h : ∀ y, shellAt f.step f.isStage f.reduced 3 y → Reaches f.step y f.solved 22) :
    ∀ x, f.legal x → Reaches f.step x f.solved 52 := suffix_global f 3 22 h

theorem bound51_of_three_shell {X M : Type} (f : Stages X M)
    (h : ∀ y, shellAt f.step f.isStage f.reduced 3 y → Reaches f.step y f.solved 21) :
    ∀ x, f.legal x → Reaches f.step x f.solved 51 := suffix_global f 3 21 h

theorem bound50_of_three_shell {X M : Type} (f : Stages X M)
    (h : ∀ y, shellAt f.step f.isStage f.reduced 3 y → Reaches f.step y f.solved 20) :
    ∀ x, f.legal x → Reaches f.step x f.solved 50 := suffix_global f 3 20 h

/-- A uniform shortcut covers every lift at its coordinate. Only the other
    positions of the chosen sphere need a residual-dependent cap. -/
theorem suffix_global_mixed {X M : Type} (f : Stages X M) (k shortcut cap : Nat)
    (covered : X → Prop)
    (uniform : ∀ y, shellAt f.step f.isStage f.reduced k y → covered y →
      Reaches f.step y f.reduced shortcut)
    (remaining : ∀ y, shellAt f.step f.isStage f.reduced k y → ¬covered y →
      Reaches f.step y f.solved cap) :
    ∀ x, f.legal x → Reaches f.step x f.solved
      (17 + max (k-1+20) (16-k+max (shortcut+20) cap)) := by
  apply suffix_global
  intro y hy
  by_cases h : covered y
  · exact reaches_mono (reaches_join (uniform y hy h) f.outer20) (Nat.le_max_left _ _)
  · exact reaches_mono (remaining y hy h) (Nat.le_max_right _ _)

/-- The scalar distance certificate can instead supply an actual word from
    every member of a fibre for the positive labels stored at a seed. -/
theorem extend_uniform {X M Q : Type} (step : X → M → X) (project : X → Q)
    (reduced : X → Prop) (label : Q → Nat)
    (rule : ∀ x, Reaches step x reduced (label (project x)) ∨
      ∃ m, label (project (step x m)) < label (project x)) :
    ∀ x, Reaches step x reduced (label (project x)) := by
  intro x
  generalize he : label (project x) = n
  induction n using Nat.strongInductionOn generalizing x with
  | ind n ih =>
    rcases rule x with done | ⟨m, less⟩
    · exact he ▸ done
    · obtain ⟨w, len, target⟩ := ih (label (project (step x m))) (by omega) (step x m) rfl
      exact ⟨m::w, by simp; omega, target⟩

/-- Bellman certificate without trusting breadth-first search, its ordering,
    or a reported histogram. Numeric labels must have physical predecessors. -/
theorem descent {X M : Type} (step : X → M → X) (goal : X → Prop) (L : X → Nat)
    (h : ∀ x, goal x ∨ ∃ m, L (step x m) < L x) : ∀ x, Reaches step x goal (L x) := by
  intro x
  generalize he : L x = n
  induction n using Nat.strongInductionOn generalizing x with
  | ind n ih =>
    rcases h x with done | ⟨m,less⟩
    · exact ⟨[], Nat.zero_le _, done⟩
    · obtain ⟨w, hw, fin⟩ := ih (L (step x m)) (by omega) (step x m) rfl
      exact ⟨m::w, by simp; omega, fin⟩

/-- Both forms of the four-sphere certificate give a 26-move reduction.
    The branch, word, frame and affected parity may depend on the physical lift. -/
theorem fourth_shell_reduction {X M : Type} (s : X → M → X) (x : X)
    (entry reduced : X → Prop)
    (certificate : Reaches s x entry 10 ∨ Reaches s x reduced (11+15))
    (stage : ∀ y, entry y → Reaches s y reduced 16) : Reaches s x reduced 26 := by
  rcases certificate with short | rescue
  · exact reaches_join short stage
  · exact rescue

/-- Cut a centre geodesic with four turns remaining, then use the certified
    mixed physical reduction for every lift of that shell. -/
theorem shell_four_finish {X M : Type} (s : X → M → X) (x : X) (k : Nat)
    (four reduced solved : X → Prop) (path : Reaches s x four k)
    (mixed : ∀ y, four y → Reaches s y reduced 26)
    (outer : ∀ z, reduced z → Reaches s z solved 20) : Reaches s x solved (k+46) := by
  exact reaches_mono (reaches_join (reaches_join path mixed) outer) (by omega)

/-- The only open branch on this sufficient route to 52 is a physical state
    whose three fixed-axis distances are eleven and have no certified axis. -/
theorem global52_remaining_shell {X M : Type} (s : X → M → X) (legal solved : X → Prop)
    (d : X → Fin 3 → Nat) (cert : X → Fin 3 → Prop)
    (maximum : ∀ x a, legal x → d x a ≤ 12)
    (low : ∀ x a, legal x → d x a ≤ 10 → Reaches s x solved 52)
    (far : ∀ x a, legal x → d x a = 12 → Reaches s x solved 52)
    (covered : ∀ x a, legal x → cert x a → Reaches s x solved 52)
    (remaining : ∀ x, legal x → (∀ a, d x a = 11) → (∀ a, ¬cert x a) → Reaches s x solved 52) :
    ∀ x, legal x → Reaches s x solved 52 := by
  intro x hx
  apply Classical.byContradiction
  intro h
  have allEleven (a : Fin 3) : d x a = 11 := by
    have m := maximum x a hx
    have lo : ¬ d x a ≤ 10 := fun v => h (low x a hx v)
    have hi : d x a ≠ 12 := fun v => h (far x a hx v)
    omega
  exact h (remaining x hx allEleven (fun a v => h (covered x a hx v)))

/-- A seed path followed by its uniform entry word. The same statement is
    used with entry budgets 16, 15, 14 and 13 in the weighted centre scan. -/
theorem seeded_entry_finish {X M : Type} (s : X → M → X) (x : X)
    (seed entry reduced solved : X → Prop) (a b : Nat)
    (path : Reaches s x seed a) (seedEntry : ∀ y, seed y → Reaches s y entry b)
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) : Reaches s x solved (a+b+36) := by
  exact reaches_mono (reaches_join (reaches_join (reaches_join path seedEntry) stage) outer) (by omega)

/-- The 35 rows for one axis of the stated partition cover all three
    internal split choices. Each row's match-independent claim is an
    external physical certificate; both other split coordinates remain free. -/
theorem partition50 {X M : Type} (s : X → M → X) (x : Fin 35 → Fin 35 → Fin 35 → X)
    (entry reduced solved : X → Prop)
    (rows : ∀ a b c, Reaches s (x a b c) entry 14)
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) :
    ∀ a b c, Reaches s (x a b c) solved 50 := by
  intro a b c
  exact reaches_join (reaches_join (rows a b c) stage) outer

/-- Aligning only the three eight-sets at even sign gives a seven-turn
    entrance for every real split and matching, via CoarseFrontier.aligned_axis
    and the external finite certificate. -/
theorem coarse_finish {X M : Type} (s : X → M → X) {x : X} {r : Nat}
    {aligned entry reduced solved : X → Prop} (path : Reaches s x aligned r)
    (front : ∀ y, aligned y → Reaches s y entry 7)
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (tail : ∀ y, reduced y → Reaches s y solved 20) : Reaches s x solved (r+43) := by
  exact reaches_mono (reaches_join (reaches_join (reaches_join path front) stage) tail) (by omega)

/-- A missing eight-turn wing cut may still have a nine-turn entry whose
    *actual* stage coordinate reduces in fifteen. Both branches yield the
    same physical reduction budget used in the mixed propagation. -/
theorem third_shell_mixed {X M : Type} (s : X → M → X) (x : X)
    (entry reduced solved : X → Prop)
    (short : Reaches s x entry 8 ∨ Reaches s x reduced (9+15))
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) :
    Reaches s x reduced 24 ∧ Reaches s x solved 44 := by
  have core : Reaches s x reduced 24 := by
    rcases short with e | w
    · exact reaches_join e stage
    · exact w
  exact ⟨core, reaches_join core outer⟩

/-- With this particular coarse/axis covering, only the two values of the
    coarse radius 10 and 11 can admit a remaining state for 52. -/
theorem final_two_radii {X M : Type} (s : X → M → X) (solved : X → Prop)
    (r : X → Nat) (cert : X → Prop)
    (diam : ∀ x, r x ≤ 11)
    (small : ∀ x, r x ≤ 9 → Reaches s x solved 52)
    (proved : ∀ x, cert x → Reaches s x solved 52)
    (ten : ∀ x, r x = 10 → ¬ cert x → Reaches s x solved 52)
    (eleven : ∀ x, r x = 11 → ¬ cert x → Reaches s x solved 52) :
    ∀ x, Reaches s x solved 52 := by
  intro x
  by_cases hcert : cert x
  · exact proved x hcert
  by_cases h9 : r x ≤ 9
  · exact small x h9
  by_cases h10 : r x = 10
  · exact ten x h10 hcert
  exact eleven x (by have := diam x; omega) hcert

/-- Pull a missed matching back through every certified physical predecessor.
    The common starting matching can choose a different turn for every lift. -/
theorem predecessor_intersection {X M K I : Type} (step : X → M → X)
    (target : X → Prop) (matching : X → K) (turn : I → M) (push : I → K → K)
    (exception : I → K → Prop) (k : Nat) (x : X)
    (physical : ∀ i, matching (step x (turn i)) = push i (matching x))
    (parents : ∀ i, ¬ exception i (matching (step x (turn i))) →
      Reaches step (step x (turn i)) target k)
    (covered : ¬ ∀ i, exception i (push i (matching x))) : Reaches step x target (k+1) := by
  have choice : ∃ i, ¬exception i (push i (matching x)) := by
    apply Classical.byContradiction
    intro h
    exact covered fun i => Classical.byContradiction fun bad => h ⟨i, bad⟩
  obtain ⟨i, hi⟩ := choice
  obtain ⟨w, hw, hy⟩ := parents i (by simpa [physical i] using hi)
  exact ⟨turn i :: w, by simp; omega, hy⟩

/-- In one axis row the other splits and every legal outer completion are free.
    The same transfer works at entry budgets 13 through 16. -/
theorem fixed_row_finish {X M L : Type} (s : X → M → X) (state : L → X)
    (entry reduced solved : X → Prop) (budget : Nat)
    (allLifts : ∀ l, Reaches s (state l) entry budget)
    (reduce : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) :
    ∀ l, Reaches s (state l) solved (budget+36) := by
  intro l
  exact reaches_mono (reaches_join (reaches_join (allLifts l) reduce) outer) (by omega)

/-- Layer-cake identity for a nonnegative integer bound on one physical layout.
    Summing this formula over the independent centre splits gives the product
    of the three threshold counts used by the external census. -/
def thresholdCount (v : Nat) : Nat → Nat
  | 0 => 0
  | k+1 => thresholdCount v k + (if k < v then 1 else 0)

theorem threshold_sum (v cap : Nat) : thresholdCount v cap = min v cap := by
  induction cap with
  | zero => simp [thresholdCount]
  | succ cap ih =>
    simp only [thresholdCount, ih]
    by_cases h : cap < v
    · rw [if_pos h]; omega
    · rw [if_neg h]; omega


/-- Every remaining physical start projects to one of the enumerated rows.
    Choosing a row leaves both other colour splits and every matching free. -/
theorem cover_by_remaining_rows {X M Row : Type} (s : X → M → X)
    (legal entry reduced solved : X → Prop) (required : Row → Prop)
    (projects : X → Row → Prop) (budget : Nat)
    (exhaustive : ∀ x, legal x → Reaches s x reduced (budget + 16) ∨
      ∃ i, required i ∧ projects x i)
    (allMatchings : ∀ i, required i → ∀ x, legal x → projects x i →
      Reaches s x entry budget)
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) :
    ∀ x, legal x → Reaches s x solved (budget + 36) := by
  intro x hx
  have reduction : Reaches s x reduced (budget + 16) := by
    rcases exhaustive x hx with old | ⟨i, hi, hproj⟩
    · exact old
    · exact reaches_join (allMatchings i hi x hx hproj) stage
  exact reaches_mono (reaches_join reduction outer) (by omega)

/-- A reduction word shared by a whole labelled fibre lifts distinct short
    outer tails to distinct starts. All lengths are measured on physical words. -/
theorem lift_distinct_short_tails {X M Y : Type} (s : X → M → X)
    (start tailState : Y → X) (short : Y → Prop) (solved : X → Prop)
    (route : List M) (a b : Nat) (length : route.length ≤ a)
    (common : ∀ y, run s (start y) route = tailState y)
    (finish : ∀ y, short y → Reaches s (tailState y) solved b)
    (separated : ∀ y z, tailState y = tailState z → y = z) :
    (∀ y, short y → Reaches s (start y) solved (a+b)) ∧
    (∀ y z, start y = start z → y = z) := by
  constructor
  · intro y hy
    obtain ⟨w, hw, hsolved⟩ := finish y hy
    exact ⟨route ++ w, by rw [List.length_append]; omega, by rwa [run_append, common]⟩
  · intro y z eq
    apply separated y z
    rw [← common y, ← common z, eq]

/-- A rectangular product of three split sets is covered by individual-axis
    certificates exactly when one whole coordinate set is certified. -/
theorem cover_three_box_iff {A B C : Type} (u p : A → Prop) (v q : B → Prop)
    (w r : C → Prop) :
    (∀ a, u a → ∀ b, v b → ∀ c, w c → p a ∨ q b ∨ r c) ↔
    (∀ a, u a → p a) ∨ (∀ b, v b → q b) ∨ (∀ c, w c → r c) := by
  constructor
  · intro h
    by_cases hp : ∀ a, u a → p a
    · exact Or.inl hp
    by_cases hq : ∀ b, v b → q b
    · exact Or.inr (Or.inl hq)
    apply Or.inr; apply Or.inr
    intro c hc
    apply Classical.byContradiction
    intro hr
    apply hp
    intro a ha
    apply Classical.byContradiction
    intro hpa
    exact hq (fun b hb => ((h a ha b hb c hc).resolve_left hpa).resolve_right hr)
  · intro h a ha b hb c hc
    rcases h with hp | hq | hr
    · exact Or.inl (hp a ha)
    · exact Or.inr (Or.inl (hq b hb))
    · exact Or.inr (Or.inr (hr c hc))

/-- The 5,599 literal triples in FarRowCover have a selected axis. Physical
    classification and the all-matching certificate at that axis are external. -/
theorem three_far_fifty {X M : Type} (s : X → M → X) (entry reduced solved : X → Prop)
    (x : X) (t : FarRowCover.Item) (listed : FarRowCover.Listed t)
    (row : ∀ r, FarRowCover.Selected r → (r = t.a ∨ r = t.b ∨ r = t.c) → Reaches s x entry 14)
    (stage : ∀ y, entry y → Reaches s y reduced 16)
    (outer : ∀ y, reduced y → Reaches s y solved 20) : Reaches s x solved 50 := by
  obtain ⟨r,hr,haxis⟩ := FarRowCover.selected_axis t listed
  exact reaches_join (reaches_join (row r hr haxis) stage) outer

/-- Given any certified reduction and outer solution, the sole remaining
    cost pair above 51 is (32,20). A replacement path only for this pair
    suffices. This theorem does not assume a particular choice of witnesses. -/
theorem finish_fifty_one_at_limit {X M : Type} (s : X → M → X)
    (x : X) (solved : X → Prop) (u v : List M)
    (hu : u.length ≤ 32) (hv : v.length ≤ 20)
    (complete : solved (run s (run s x u) v))
    (shorten : u.length = 32 → v.length = 20 → Reaches s x solved 51) :
    Reaches s x solved 51 := by
  by_cases h : u.length + v.length ≤ 51
  · exact ⟨u ++ v, by simpa [List.length_append] using h, by rwa [run_append]⟩
  exact shorten (by omega) (by omega)

/-- Along the same witnesses, three cost pairs can exceed fifty moves. -/
theorem finish_fifty_at_limit {X M : Type} (s : X → M → X)
    (x : X) (solved : X → Prop) (u v : List M)
    (hu : u.length ≤ 32) (hv : v.length ≤ 20)
    (complete : solved (run s (run s x u) v))
    (shorten : ((u.length = 31 ∧ v.length = 20) ∨
      (u.length = 32 ∧ v.length = 19) ∨ (u.length = 32 ∧ v.length = 20)) →
      Reaches s x solved 50) : Reaches s x solved 50 := by
  by_cases h : u.length + v.length ≤ 50
  · exact ⟨u ++ v, by simpa [List.length_append] using h, by rwa [run_append]⟩
  exact shorten (by omega)

end CubeBounds
