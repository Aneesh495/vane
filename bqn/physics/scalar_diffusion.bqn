# Conservative explicit scalar diffusion on a periodic rectangular array.
# Coefficient is the diffusivity-times-step value; this is a scalar reference,
# not coupled hydrodynamics.
st ← •Import "../lib/stencils.bqn"
t ← •Import "../lib/tensor.bqn"

Check ← {
  ⟨dy, dx, alpha⟩ ← 𝕨
  "expected a nonempty rank-2 field" ! (2 = ≠≢𝕩) ∧ ∧´0 < ≢𝕩
  "field must have finite values" ! ∧´⥊ (|𝕩) < ∞
  "spacing must be positive and finite" ! (0 < dy) ∧ (dy < ∞) ∧ (0 < dx) ∧ dx < ∞
  dy2 ← dy×dy
  dx2 ← dx×dx
  "squared spacing must be positive and finite" ! (0 < dy2) ∧ (dy2 < ∞) ∧ (0 < dx2) ∧ dx2 < ∞
  "coefficient must be nonnegative and finite" ! (0 ≤ alpha) ∧ alpha < ∞
  wy ← alpha÷dy2
  wx ← alpha÷dx2
  "explicit diffusion stability limit" ! (2×(wy+wx)) ≤ 1
  1
}

Update ← {
  ⟨dy, dx, alpha⟩ ← 𝕨
  dy2 ← dy×dy
  dx2 ← dx×dx
  wy ← alpha÷dy2
  wx ← alpha÷dx2
  magnitude ← ⌈´|⥊𝕩
  high ← 10⋆150
  low ← 10⋆¯150
  extreme ← (magnitude>high) ∨ (dy2<low) ∨ (dx2<low) ∨ (dy2>high) ∨ dx2>high
  Ordinary ← { 𝕩 + alpha × dy‿dx st.Laplacian2D 𝕩 }
  Scaled ← {
    scale ← 1⌈⌈´|⥊𝕩
    field ← 𝕩÷scale
    center ← 0⌈1-2×(wy+wx)
    vertical ← (¯1‿0 t.Roll2D field) + 1‿0 t.Roll2D field
    horizontal ← (0‿¯1 t.Roll2D field) + 0‿1 t.Roll2D field
    next ← (center×field) + (wy×vertical) + wx×horizontal
    scale × (⌊´⥊field) ⌈ (⌈´⥊field) ⌊ next
  }
  Nonzero ← { extreme ◶ ⟨Ordinary,Scaled⟩ 𝕩 }
  (alpha=0) ◶ ⟨Nonzero,{𝕩}⟩ 𝕩
}

PeriodicStep ⇐ {
  𝕨 Check 𝕩
  𝕨 Update 𝕩
}

RunPeriodic ⇐ {
  ⟨dy, dx, alpha, steps⟩ ← 𝕨
  "steps must be a nonnegative finite integer" ! (0 ≤ steps) ∧ (steps < ∞) ∧ steps = ⌊steps
  dy‿dx‿alpha Check 𝕩
  Step ← { dy‿dx‿alpha Update 𝕩 }
  Step⍟steps 𝕩
}

# Return final field and one native diagnostic row per state (including step zero).
# Each row is total, sum of squares, minimum and maximum on the scalar grid.
Metrics ← {
  flat ← ⥊𝕩
  ⟨+´flat, +´flat×flat, ⌊´flat, ⌈´flat⟩
}

RunPeriodicWithDiagnostics ⇐ {
  ⟨dy, dx, alpha, steps⟩ ← 𝕨
  "steps must be a nonnegative finite integer" ! (0 ≤ steps) ∧ (steps < ∞) ∧ steps = ⌊steps
  dy‿dx‿alpha Check 𝕩
  "diagnostics are bounded to 64 steps" ! steps ≤ 64
  "diagnostics are bounded to 32 cells per axis" ! ∧´32 ≥ ≢𝕩
  "diagnostics require bounded scalar values" ! ∧´1000000 ≥ |⥊𝕩
  Advance ← {
    ⟨field, history⟩ ← 𝕩
    next ← dy‿dx‿alpha Update field
    ⟨next, history ∾ ⟨Metrics next⟩⟩
  }
  Advance⍟steps ⟨𝕩, ⟨Metrics 𝕩⟩⟩
}
