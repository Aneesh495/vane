# Bounded, uniform-grid scalar diffusion command-line driver.
# All numerical updates are performed by the native BQN module.
d ← •Import "../physics/scalar_diffusion.bqn"

"usage: rows cols steps coefficient followed by rows*cols values" ! 4 ≤ ≠•args
"too many arguments" ! 1028 ≥ ≠•args
args ← •ParseFloat¨ •args
⟨ny,nx,steps,alpha⟩ ← 4 ↑ args
"rows and columns must be integers in 1..32" ! ∧´ (1 ≤ ny‿nx) ∧ (32 ≥ ny‿nx) ∧ (ny‿nx) = ⌊ny‿nx
"steps must be an integer in 0..64" ! (0 ≤ steps) ∧ (steps ≤ 64) ∧ steps = ⌊steps
"coefficient must be in 0..0.25" ! (0 ≤ alpha) ∧ alpha ≤ 0.25
values ← 4 ↓ args
"expected rows*cols scalar values" ! (≠values) = ny×nx
"field values must be finite and bounded by 1000000" ! ∧´ 1000000 ≥ |values
field ← ny‿nx ⥊ values
result ← 1‿1‿alpha‿steps d.RunPeriodic field
•Out "VANE-SCALAR-1"
•Out •Fmt ny
•Out •Fmt nx
•Out •Fmt steps
•Out¨ •Fmt¨ ⥊result
