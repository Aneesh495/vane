# Exhaustive finite-grid conservation and independently evaluated updates.
d ← •Import "../../bqn/physics/scalar_diffusion.bqn"

Literal ← {
  f ← 𝕩
  ⟨ny,nx⟩ ← ≢f
  Cell ← {
    y ← ⌊𝕩÷nx
    x ← nx|𝕩
    center ← y‿x ⊑ f
    north ← ((ny|y-1)‿x) ⊑ f
    south ← ((ny|y+1)‿x) ⊑ f
    west ← (y‿(nx|x-1)) ⊑ f
    east ← (y‿(nx|x+1)) ⊑ f
    (0.5×center) + 0.125×north+south+west+east
  }
  ny‿nx ⥊ Cell¨ ↕ny×nx
}

CheckBinary ← {
  field ← 3‿3 ⥊ 2 | ⌊ 𝕩 ÷ 2 ⋆ ↕9
  one ← 1‿1‿0.125 d.PeriodicStep field
  eight ← 1‿1‿0.125‿8 d.RunPeriodic field
  "literal first step" ! one ≡ Literal field
  "literal eight steps" ! eight ≡ Literal⍟8 field
  total ← +´⥊field
  "mass first step" ! total = +´⥊one
  "mass eight steps" ! total = +´⥊eight
  "lower bound" ! 0 ≤ ⌊´⥊eight
  "upper bound" ! 1 ≥ ⌈´⥊eight
  1
}
"all binary 3x3 fields" ! ∧´ CheckBinary¨ ↕512

rect ← 2‿5 ⥊ ↕10
"rectangular literal agreement" ! (1‿1‿0.125‿8 d.RunPeriodic rect) ≡ Literal⍟8 rect
"zero steps preserve field" ! rect ≡ 1‿1‿0.125‿0 d.RunPeriodic rect
single ← 1‿1 ⥊ 3.5
"single cell conserved" ! single ≡ 1‿1‿0.125‿8 d.RunPeriodic single
row ← 1‿5 ⥊ ↕5
"single row literal agreement" ! (1‿1‿0.125 d.PeriodicStep row) ≡ Literal row
constant ← 4‿3 ⥊ 2.5
"anisotropic constant field" ! constant ≡ 2‿3‿0.5‿4 d.RunPeriodic constant
"catch handler control" ! 1 = ({"forced error" ! 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) 0
"unstable coefficient is rejected" ! 1 = ({1‿1‿0.26 d.PeriodicStep 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) rect
"negative steps are rejected" ! 1 = ({1‿1‿0.125‿¯1 d.RunPeriodic 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) rect
"zero spacing is rejected" ! 1 = ({0‿1‿0.125 d.PeriodicStep 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) rect
•Out "Native scalar diffusion: 512 binary grids, 1024 independent state comparisons, conservation and bounds passed"

# Independent periodic Fourier eigenvalue and energy oracle. No stencil
# operation is reused to derive the predicted analytic eigenmodes.
pi ← 3.141592653589793
Mode ← {
  ⟨ny,nx,ky,kx⟩ ← 𝕩
  Cell ← {
    y ← ⌊𝕩÷nx
    x ← nx|𝕩
    •math.Cos (2×pi) × (ky×y÷ny) + kx×x÷nx
  }
  ny‿nx ⥊ Cell¨ ↕ny×nx
}
CheckMode ← {
  ⟨ny,nx,ky,kx,dy,dx,alpha,steps⟩ ← 𝕩
  field ← Mode ny‿nx‿ky‿kx
  sy ← •math.Sin pi×ky÷ny
  sx ← •math.Sin pi×kx÷nx
  eigen ← 1 - (4×alpha) × (((sy×sy)÷(dy×dy)) + (sx×sx)÷(dx×dx))
  ⟨final,rows⟩ ← dy‿dx‿alpha‿steps d.RunPeriodicWithDiagnostics field
  "one diagnostic row per state" ! (steps+1) = ≠rows
  "trace agrees with direct result" ! final ≡ dy‿dx‿alpha‿steps d.RunPeriodic field
  factor ← ×´ steps ⥊ eigen
  "analytic eigenmode final" ! 0.00000000001 ≥ ⌈´ |⥊ final - factor×field
  energy ← +´ (⥊field) × ⥊field
  mass ← +´⥊field
  CheckRow ← {
    step ← 𝕩
    ⟨total,squares,low,high⟩ ← step ⊑ rows
    scale ← ×´ step ⥊ eigen
    "trace mass" ! 0.00000000001 ≥ |total-mass
    "trace analytic energy" ! 0.00000000001 ≥ |squares-energy×scale×scale
    "trace values bounded" ! (low ≥ (⌊´⥊field)-0.00000000001) ∧ high ≤ (⌈´⥊field)+0.00000000001
    1
  }
  "all trace diagnostics" ! ∧´ CheckRow¨ ↕steps+1
  1
}
modes ← ⟨4‿4‿1‿0‿1‿1‿0.125‿8, 3‿5‿1‿2‿2‿3‿0.5‿8, 4‿6‿2‿3‿1‿1‿0.25‿8, 1‿7‿0‿2‿1‿1‿0.125‿8, 3‿5‿0‿0‿1‿1‿0.125‿8, 3‿5‿1‿2‿1‿1‿0.125‿0⟩
"periodic analytic Fourier modes" ! ∧´ CheckMode¨ modes
"overlong diagnostic trace is rejected" ! 1 = ({1‿1‿0.125‿65 d.RunPeriodicWithDiagnostics 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) rect
"unbounded diagnostic values are rejected" ! 1 = ({1‿1‿0.125‿1 d.RunPeriodicWithDiagnostics 𝕩 ⋄ 0}⎊{𝕩 ⋄ 1}) (1‿1 ⥊ 1000001)
•Out "Native scalar diagnostics: 6 analytic Fourier modes and 46 state diagnostics passed"

# A stable update must not form unrepresentable Laplacians from finite data.
big ← 10 ⋆ 308
wide ← 1‿2 ⥊ big‿(-big)
"zero coefficient is exact even at extreme field scale" ! wide ≡ 1‿1‿0 d.PeriodicStep wide
"constant extreme field is conserved" ! (2‿2 ⥊ big) ≡ 1‿1‿0.125 d.PeriodicStep 2‿2 ⥊ big
"opposite extreme cells diffuse to finite half amplitudes" ! (0.5×wide) ≡ 1‿1‿0.125 d.PeriodicStep wide
"stability-limit extreme cells cancel" ! (1‿2 ⥊ 0) ≡ 1‿1‿0.25 d.PeriodicStep wide
tiny ← 10 ⋆ ¯154
alpha ← 0.125×tiny×tiny
small ← 1‿2 ⥊ 1‿¯1
"small finite spacing and coefficient preserve stable weights" ! 0.00000000001 ≥ ⌈´ |⥊ (0.5×small) - tiny‿tiny‿alpha d.PeriodicStep small
•Out "Extreme scalar diffusion: zero, constant, opposite and tiny-spacing controls passed"
