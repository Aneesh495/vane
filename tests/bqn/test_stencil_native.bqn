# Literal scalar finite-difference contracts on synthetic rectangular grids.
st ← •Import "../../bqn/lib/stencils.bqn"

phi ← 3‿4 ⥊ 0‿1‿0‿¯1
⟨gx, gy⟩ ← 1‿1 st.Grad2DPeriodic phi
"periodic x gradient" ! (3‿4 ⥊ 1‿0‿¯1‿0) ≡ gx
"periodic y gradient" ! (3‿4 ⥊ 0) ≡ gy
constant ← 2‿5 ⥊ 7
"constant Laplacian" ! (2‿5 ⥊ 0) ≡ 1‿1 st.Laplacian2D constant
impulse ← 3‿3 ⥊ 0‿0‿0‿0‿1‿0‿0‿0‿0
"impulse Laplacian" ! (3‿3 ⥊ 0‿1‿0‿1‿¯4‿1‿0‿1‿0) ≡ 1‿1 st.Laplacian2D impulse
mode ← 3‿4 ⥊ 1‿¯1‿1‿¯1
"anisotropic Laplacian eigenmode" ! (-mode) ≡ 1‿2 st.Laplacian2D mode
affine ← 2‿3 ⥊ 5‿11‿17‿9‿15‿21
⟨bx, by⟩ ← 2‿3 st.Grad2DBounded affine
"bounded affine x" ! (2‿3 ⥊ 2) ≡ bx
"bounded affine y" ! (2‿3 ⥊ 2) ≡ by
single ← 1‿3 ⥊ 2‿5‿8
⟨sx, sy⟩ ← 1‿3 st.Grad2DBounded single
"single row x" ! (1‿3 ⥊ 1) ≡ sx
"single row y" ! (1‿3 ⥊ 0) ≡ sy
•Out "Native scalar stencils: 9 literal contracts passed"
