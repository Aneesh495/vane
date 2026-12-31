# Literal array contracts for the existing native tensor module.
t ← •Import "../../bqn/lib/tensor.bqn"

src ← 2‿3 ⥊ ↕6
"horizontal roll" ! (2‿3 ⥊ 2‿0‿1‿5‿3‿4) ≡ 0‿1 t.Roll2D src
"vertical roll" ! (2‿3 ⥊ 3‿4‿5‿0‿1‿2) ≡ 1‿0 t.Roll2D src
"roll inverse" ! src ≡ 1‿¯2 t.Roll2D ¯1‿2 t.Roll2D src

cube ← 2‿2‿3 ⥊ ↕12
"depth roll" ! (2‿2‿3 ⥊ 6‿7‿8‿9‿10‿11‿0‿1‿2‿3‿4‿5) ≡ 1‿0‿0 t.Roll3D cube
"row roll" ! (2‿2‿3 ⥊ 3‿4‿5‿0‿1‿2‿9‿10‿11‿6‿7‿8) ≡ 0‿1‿0 t.Roll3D cube
"column roll" ! (2‿2‿3 ⥊ 2‿0‿1‿5‿3‿4‿8‿6‿7‿11‿9‿10) ≡ 0‿0‿1 t.Roll3D cube

⟨xx, yy⟩ ← t.Meshgrid2D 3‿2
"grid x" ! (2‿3 ⥊ 0‿1‿2‿0‿1‿2) ≡ xx
"grid y" ! (2‿3 ⥊ 0‿0‿0‿1‿1‿1) ≡ yy
"linspace" ! 2‿4‿6 ≡ t.Linspace 2‿6‿3
"single sample" ! ⟨2⟩ ≡ t.Linspace 2‿6‿1
"logspace" ! 1‿10‿100 ≡ t.Logspace 0‿2‿3
"clamp" ! 0‿2‿3 ≡ 0‿3 t.Clamp ¯1‿2‿5
"mean" ! 2.5 = t.Mean src
"axis sum" ! 3‿5‿7 ≡ t.SumAxis0 src
padded ← 1‿1 t.PadZero2D 1+src
"zero padding" ! (4‿5 ⥊ 0‿0‿0‿0‿0‿0‿1‿2‿3‿0‿0‿4‿5‿6‿0‿0‿0‿0‿0‿0) ≡ padded
•Out "Native tensor: 15 literal contracts passed"
