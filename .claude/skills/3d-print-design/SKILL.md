---
name: 3d-print-design
description: Design, simulate and prepare 3D-printable parts with the 3D Builds artifact type - clips, hooks, brackets, holders, enclosures, stands. Use when the user wants to 3D print something, design or change a physical part, check whether a print will hold or fit, or get a 3MF/STL/STEP file. 用于 3D 打印设计：挂钩、夹子、支架、外壳等零件的建模、受力测试、配合仿真和导出打印文件。
---

# 3D-printable part design

A workflow on top of the **3D Builds** artifact type. The type's own instructions and `--help`
guides are the authority and change between releases: where they differ from this file, follow them.

## Requirements

- The `claude-artifacts` connector, with `create_from_type`, `describe_type`, `read_file` and
  `publish_files`. Load them with ToolSearch if they are deferred. Without the connector, say so
  and stop; do not substitute a hand-written mesh script.
- Node 22 or later.

## Workflow

1. **Find the type.** Call `list_types` and take the slug titled "3D Builds". For a new design call
   `create_from_type`. For an existing one, use its slug and read its files first, since the
   person may have edited it. `describe_type` gives the current instructions without creating.
2. **Set up the kernel** exactly as those instructions say. Take the checksum from the instructions
   of the current release, never from this file. Fetch the solver pieces before stress or fit runs.
3. **Ask only what decides the fit:** the size it attaches to, the size and weight of what it holds,
   the material, the printer model. Otherwise state a sensible guess and carry on.
4. **Model** in Partdown, with main sizes as `param`s and a `// why:` comment on each choice that a
   later edit might undo. Save early, then refine.
5. **Check:** no build errors, `--check all` (minimum wall), `--overhangs SIDE`, and look at the picture.
6. **Stress test** a long-term load and a brief misuse load. Choose the pass criteria first and never
   loosen them. Fix failures that come from your own design choices, then rerun.
7. **Simulate the fit** (`--fit`) of anything that grips, snaps or slides, across the size range
   of the real object and the tight, usual and loose printers. See the lessons below.
8. **Finish** with a Try it scene, a `--final` build and a save. Export with `--3mf FILE`.
9. **Report** strength as estimates, say what was not tested, and suggest a small test print first.

Long runs (stress tests, scenes, fits) are independent: run them in parallel on copies of the design
folder, each with its own copy of the command script pointing at that copy, then copy results back.

## Lessons from real designs

- **Let the load hold the part on.** Put the hanging load under the clip's top arm, so that weight
  seats it instead of tipping it off. Grip then only has to stop it sliding.
- **Print clips and hooks on their side,** so layers run along the load. Set `frame print_bed`.
- **Grip with a bending leaf, not a rigid press fit.** Root it at the mouth so that it is also the lead-in
  ramp, and leave room under it to sink flush.
- **A spring's push is a permanent load.** Include it in the long-term test. A hand cantilever estimate
  read 16 N where the fit simulation gave 21 N, enough to turn a pass into a fail. `--fit` prints
  the total for all sides: halve it for a two-sided clip, then allow about half for PLA relaxing.
- **Try a slimmer spring before a thicker body.** Force goes with thickness cubed.
- **PLA creep governs sag.** Limit deflection as well as strength in multi-year tests.
- **To run `--fit`,** use a scratch assembly with the mating object as a `bought` part. Leave the spring
  drawn free, so that it overlaps the object by its squeeze. Never save that assembly to the design.
- **Chamfers run on along tangent edges** and can end in a step elsewhere. For a local bevel use a
  shallow `cut` with `draft: 45 deg`. A `path` belongs directly in a sketch, not in a `let`.
- **Check clearance the person may not think of:** frames or drawers under a desk, entry gap as
  well as inner height, and real thickness against nominal.
- **Fit test cheaply:** for a part of constant profile, print only the bottom few millimeters.

## Example

`examples/desk-headphone-hook/` is a tested design for a 25 mm desk in PLA: the part, two stress
tests, a Try it scene and a fit tab. Reuse its structure, not its test results: rerun every test
after any change. Its passes were simulated; it had not been printed when this was written.
