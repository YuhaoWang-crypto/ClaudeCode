---
name: 3d-build-design
description: >-
  Design a buildable physical object as a live 3D Builds artifact: a full-size
  model with a shopping list, cut plan, animated assembly steps, a stress test
  and a "Try it" scene. Use when the user wants to design, resize or build
  furniture, shelves, brackets, enclosures, printed parts or any other physical
  object, or asks for 3D Builds, 设计家具, 书架, 3D 建模, 切割清单, 装配步骤.
---

# 3D Builds design workflow

How to run Anthropic's **3D Builds** artifact type from Claude Code, with a
worked woodworking example in `examples/low-bookshelf/`.

This skill is only a guide. The modeling kernel, manual and rules live in the
artifact type and change between releases, so always load the current ones.
**Where this file and the type's own instructions differ, follow the type's**,
including its scope and safety rules.

## Needs

- The `claude-artifacts` MCP tools: `guide`, `list_types`, `describe_type`,
  `create_from_type`, `list_files`, `read_file`, `publish_files`. Load deferred
  ones with ToolSearch. If they are missing, say so and stop: there is no
  offline fallback in this repository.
- Node 22 or later.

## Workflow

1. **Get the type.** `guide(intent: "other")`, find "3D Builds" in the list, then
   `create_from_type` with a title. Read the instructions it returns in full.
   For an existing design, skip the creation and read its files instead.
2. **Sketch first.** Publish a rough `project/sketch-1.txt` straight away, so the
   user sees something. Remove it when the real model is saved.
3. **List the loads** before planning parts, if joined parts bear force
   (`artifact-type/reference/loads.md`, read with `describe_type`).
4. **Fetch the kernel** with `read_file` and `paths`, into the scratchpad and
   never into this repository. Make the checksum-verifying command script with
   the checksum in the *current* instructions, never one from an old session.
5. **Read** `partdown.md` in full, then `--help tests tabs tabs-2 work try try-2`,
   splitting calls when the command says that they don't fit.
6. **Model** each part as `NAME.part.txt` and join them in `main.asm.txt`.
   Build with `--picture`, look at the picture, and save as soon as it is right.
7. **Test the weakest part** against the listed loads. Set the target before
   solving. On a FAIL, change the design, never the load or the target.
8. **Write the tabs**: `build_it.tab.txt` (buy, cut, drill, assemble) and
   `try_it.tab.txt`. Render both with `--try FILE.png --tab NAME`, and look.
9. **Finish** with a `--final` build, publish only the changed files, and give
   the link, shopping list, cut list, steps, and what was *not* tested.

`publish_files` needs the live `base_version`: use the one from the last publish.

## Lessons from the bookshelf

- **A mirrored part flips if its joint's x axis is mirrored.** With
  `mirror: yz`, give the part's frame and its world frame `x: [0, 1, 0]`.
- **Take weight straight down.** One central lower divider gave the middle shelf
  a safety factor of 1.01 against a target of 1.5. Two dividers, each 2.25 in
  from an upper one, gave 2.9. The offset also leaves room to drive the screws.
- **Pilot holes** in the mating parts plus `threaded(...)` fits keep modeled
  screws from being reported as collisions.
- **Changing a tested part's neighbors** makes its test out of date. Correct its
  clamps and `inputs`, then rerun with `--test NAME --checked NAME`.
- **Order steps for tool access.** Check that a drill fits each opening, and
  screw subassemblies together while they are still open.
- **Square crosscuts of stock boards** (1×12, 1×4) suit someone with just a saw
  and a drill. Let the `size` and `pieces` of a `buy` item make the cut plan.
- **A back rail on the outside** needs no notches, stiffens the case, clears the
  baseboard and takes the wall screws.
- **"Fits under" may mean the opening's exact size.** Ask, and leave clearance.
- To save time, run the test and each tab at once on separate copies of
  `project/`, since a run rewrites its files.

## Reusing the example

`examples/low-bookshelf/` holds the source of a shelf 48 in wide, 28 in tall and
12 in deep. Copy its files to `project/` in a *new* artifact, and change
the params at the top of `main.asm.txt`. Some screw positions are typed for this
size, so check them, the cut plan and the `inputs` ranges after any resize.
Rerun the stress test: its saved result is left out on purpose.
If the format has moved on, run the command's `--migrate` first.

## Reporting

Call a passing test an *estimated* pass, and name what it leaves out (screws,
glue, tipping, wall anchors). Tall or loaded furniture should be fixed to studs.
