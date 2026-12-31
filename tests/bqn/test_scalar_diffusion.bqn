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
