import Lean

namespace MatchingCover

/-- In the actual encoding the low bit may be any parity check on the ten
    free bits; this uniform injectivity lemma applies to the physical check. -/
theorem selector_injective (dependent : Nat → Bool) {a b : Nat}
    (eq : 2*a + (dependent a).toNat = 2*b + (dependent b).toNat) : a = b := by
  cases ha : dependent a <;> cases hb : dependent b <;> simp [ha,hb,Bool.toNat] at eq <;> omega

/-- For the side-bit parity, changing two distinct chosen pairs gives two
    successive parity flips. The instantiation only requires the one-pair law. -/
theorem two_switch_parity {C : Type} (parity : C → Bool) (swap : C → Nat → C)
    (law : ∀ c i, parity (swap c i) = !(parity c)) (c : C) (i j : Nat) :
    parity (swap (swap c i) j) = parity c := by
  rw [law, law]; cases parity c <;> rfl

/-- An actual missed matching supplies one consistent mate in each of the
    twelve rows. Its even two-switch neighbours provide witnesses for every
    incidence required by the support tests, in any choice of anchor order. -/
theorem mate_support {C P : Type} (legal : P → C → Prop) (residual : C → Prop)
    (mate : P → C → Fin 12 → Fin 12) (exchanged : C → Fin 12 → Fin 12 → Fin 12 → Fin 12 → C)
    (distinct : ∀ p c i j, legal p c → i ≠ j → mate p c i ≠ mate p c j)
    (exchangeLaw : ∀ p c i j, legal p c → i ≠ j →
      legal p (exchanged c i (mate p c i) j (mate p c j)))
    {p : P} {c : C} (hc : legal p c) (miss : ∀ h, legal p h → residual h) :
    ∃ f : Fin 12 → Fin 12, ∀ i j, i ≠ j →
        f i ≠ f j ∧ residual (exchanged c i (f i) j (f j)) := by
  exact ⟨mate p c, fun i j h => ⟨distinct p c i j hc h, miss _ (exchangeLaw p c i j hc h)⟩⟩

/-- A full legal-cut family survives each sound deletion. -/
theorem retain {C P : Type} (legal : P → C → Prop) (hit : C → Prop)
    (stages : Nat → C → Prop)
    (start : ∀ c, ¬hit c → stages 0 c)
    (next : ∀ n p, (∀ c, legal p c → stages n c) → ∀ c, legal p c → stages (n+1) c)
    {p : P} (miss : ∀ c, legal p c → ¬hit c) :
    ∀ n c, legal p c → stages n c := by
  intro n
  induction n with
  | zero => exact fun c h => start c (miss c h)
  | succ n ih => exact next n p ih

/-- A matching cannot inject all its choices into a shorter residual list.
    The explicit injection is into list INDICES so duplicate entries could
    only weaken the test. This lemma uses no external cardinality library. -/
private theorem noInjection (n : Nat) : ∀ f : Nat → Nat,
    (∀ i, i < n+1 → f i < n) →
    (∀ i j, i < n+1 → j < n+1 → f i = f j → i = j) → False := by
  induction n with
  | zero => intro f small _; have := small 0 (by decide); omega
  | succ n ih =>
    intro f small inj
    let last := f (n+1)
    let g := fun i => if f i = n then last else f i
    have diff (i : Nat) (hi : i < n+1) : f i ≠ last := by
      intro eq
      have h := inj i (n+1) (by omega) (by omega) eq
      omega
    apply ih g
    · intro i hi
      have h := small i (by omega)
      have hlast := small (n+1) (by omega)
      dsimp [g]; split <;> rename_i e
      · have ne := diff i hi
        change f (n+1) < n
        change f i ≠ f (n+1) at ne
        omega
      · omega
    · intro i j hi hj eq
      have ni := diff i hi
      have nj := diff j hj
      dsimp [g] at eq
      split at eq <;> split at eq <;> simp_all only
      all_goals apply inj i j (by omega) (by omega) <;> omega

theorem all_hit_of_small_residual {C P : Type} (legal : P → C → Prop) (hit : C → Prop)
    (stages : Nat → C → Prop) (n size : Nat) (small : size < 1024)
    (survives : ∀ p, (∀ c, legal p c → ¬hit c) → ∀ c, legal p c → stages n c)
    (choice : P → Nat → C) (valid : ∀ p i, i < 1024 → legal p (choice p i))
    (index : C → Nat) (bounded : ∀ c, stages n c → index c < size)
    (distinct : ∀ p i j, i < 1024 → j < 1024 →
       index (choice p i) = index (choice p j) → i = j) : ∀ p, ∃ c, legal p c ∧ hit c := by
  intro p
  apply Classical.byContradiction
  intro none
  have miss : ∀ c, legal p c → ¬hit c := fun c hc h => none ⟨c,hc,h⟩
  apply noInjection size (fun i => index (choice p i))
  · intro i hi
    exact bounded _ (survives p miss _ (valid p i (by omega)))
  · intro i j hi hj eq
    exact distinct p i j (by omega) (by omega) eq

end MatchingCover
