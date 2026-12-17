# Demo: `/tdd` skill (mattpocock/skills)

`rank_regulators(edges)` takes transcription-factor → target edges and returns
`[(regulator, n_distinct_targets)]`, most targets first, ties alphabetical.
Built with the `/tdd` skill's red → green loop, one vertical slice per cycle.

**Seam under test:** the single public function `rank_regulators`.
Catches ordering, de-duplication and tie rules; deliberately does not look at
internals (Counter / set / sort are free to change).

| Cycle | Test added (RED) | Failure seen | Minimal change (GREEN) |
|---|---|---|---|
| 1 | single edge → `[("TP53", 1)]` | `ImportError` (no function) | return first edge's regulator with 1 |
| 2 | rank by number of targets | `[('MYC', 1)] != [('MYC', 3), ('TP53', 2)]` | `Counter(...).most_common()` |
| 3 | duplicate edge counts once | `[('TP53', 2), ('MYC', 2)] != [('MYC', 2), ('TP53', 1)]` | count over `set(edges)` |
| 4 | ties broken A→Z | fails (order follows hashing/insertion) | `sorted(key=(-count, name))` |

Cycle 3's fix (`set`) made output order depend on string hashing; cycle 4's
test pinned it down. Final suite passes under `PYTHONHASHSEED=0..4`.

```bash
cd demos/tdd_rank_regulators && python3 -m pytest -v
```
