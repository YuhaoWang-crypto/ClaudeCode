---
name: 3d-print-design
description: Design parametric printable parts in Codex, check fit, loads and print orientation, and export STEP, STL, 3MF and interactive previews. 用于三维建模、3D 打印、挂钩、夹具、受力分析与配合仿真。
---
# Native print design
Use local Python/CadQuery and scikit-fem. No external artifact service required.
Start with mating dimensions, service loads, duration, clearance, material, layer direction and printer constraints. Record unknowns and limits before solving. Use mm, N and MPa.
1. Keep source drawings and material data. Construct a parametric solid. Validate solid count, bounds, STEP round trip, closed mesh, local wall features and unsupported slopes in print orientation. Inspect bevels and spring travel; start with a thin side coupon.
2. For the supplied PR #5 benchmark run model.py, fea.py and report.py in scripts in order from a writable output folder with node_modules/three and esbuild available. See README.md. Keep reference files unchanged. For other designs copy scripts to a new folder and replace geometry, contact surfaces, loads, thresholds and viewer annotations. Never reuse a fit curve or pass from a different design.
3. Use plane stress only for nearly uniform extrusions loaded across their width. For out-of-plane loading, narrow contacts or torsion use a 3D solver. Verify mesh refinement and reactions. Report support assumptions, stress concentrations, creep and friction sensitivity. Distinguish static estimates from impacts. Compare only like observables with explicit baselines and units.
4. Rebuild all outputs after edits. Check 3MF in a slicer before manufacturing. Do not infer rated capacity from an isotropic calculation. Request physical validation before relying on load-bearing parts.
