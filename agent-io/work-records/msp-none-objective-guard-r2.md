# Work record: msp-none-objective-guard-r2

- **Task**: `task-318cbd0a` (conduct row 1989), repo `ModelSEEDpy`, role `developer`
- **Branch**: `maestro/developer/msp-none-objective-guard-r2`
- **Base**: `d55034cfb1eac8c6bd0f86720f7e8076ff9be2f7` (kbdl-target)
- **KBDL_TARGET_GUARD_SHA**: `452d60121e37cbc82028039debb3019cecdcc6b2`
- **Date**: 2026-11-21

## Why r2

r1 (`task-e9a806e2`, branch `maestro/developer/msp-none-objective-guard`, fix
commit `3989685`) wrote a correct fix on the wrong base: fork `main` `173cdf3`
rather than kbdl-target `d55034c`. Taking it to kbdl-target would drag in fork
main's unrelated reformat history, which KBDL's pin excludes. r1's branch was
not reused; only its test bodies were read, via
`git show 3989685:tests/core/test_msatpcorreption.py`, and adapted.

## STEP 0 — base establishment

`d55034c` and `3989685` were both already present locally, so no fetch was
needed:

```
$ git cat-file -t d55034cfb1eac8c6bd0f86720f7e8076ff9be2f7
commit
```

**Divergence from the task prompt, and what was done instead.** The prompt
specified `git checkout -B msp-none-objective-guard-r2 d55034c...`. The
developer role prompt forbids creating or switching branches, and that name
differs from the assigned branch `maestro/developer/msp-none-objective-guard-r2`
— committing there would have made the work invisible to the result pipeline,
the exact failure the role prompt documents. The assigned branch had been
created from `main` and carried zero unique commits:

```
$ git log --oneline main..HEAD          # (empty)
$ git reflog show maestro/developer/msp-none-objective-guard-r2
173cdf3 maestro/developer/msp-none-objective-guard-r2@{0}: branch: Created from main
```

So the assigned branch was reset onto the required base instead, which achieves
the prompt's intent (base = `d55034c`) with no branch creation and no work lost:

```
$ git reset --hard d55034cfb1eac8c6bd0f86720f7e8076ff9be2f7
HEAD is now at d55034cf MSFitnessWeightedAnalysis: hold biomass at the solve's value during the FVA
$ git branch --show-current
maestro/developer/msp-none-objective-guard-r2
$ git log -1 --format=%H
d55034cfb1eac8c6bd0f86720f7e8076ff9be2f7
```

## Base verification (required outputs)

```
$ git merge-base --is-ancestor d55034c HEAD; echo $?
0

$ git diff --stat d55034c HEAD
 modelseedpy/core/msatpcorrection.py |  5 ++-
 modelseedpy/fbapkg/gapfillingpkg.py |  6 ++-
 tests/core/test_msatpcorreption.py  | 89 +++++++++++++++++++++++++++++++++++++
 3 files changed, 97 insertions(+), 3 deletions(-)
```

(The second commit on this branch adds only `agent-io/work-records/`.)

Independent proof of the base: `tests/core/test_msfitnessweighted.py` and
`tests/core/test_msfitnessweighted_fva_biomass.py` exist in the worktree and
exist only on kbdl-target.

## The fix

Both sites now order the checks so that a non-optimal status, and a `None`
objective, take the same branch a below-minimum objective takes.

### 1. `modelseedpy/core/msatpcorrection.py:325-330`, `evaluate_growth_media`

```diff
                 if (
-                    solution.objective_value < minimum_obj
-                    or solution.status != "optimal"
+                    solution.status != "optimal"
+                    or solution.objective_value is None
+                    or solution.objective_value < minimum_obj
                 ):
                     media_list.append(media)
```

The medium is queued for gapfilling instead of raising
`TypeError: '<' not supported between instances of 'NoneType' and 'int'`.

### 2. `modelseedpy/fbapkg/gapfillingpkg.py:651-656`, `test_gapfill_database`

```diff
-        if solution.objective_value < self.parameters["minimum_obj"]:
+        if (
+            solution.status != "optimal"
+            or solution.objective_value is None
+            or solution.objective_value < self.parameters["minimum_obj"]
+        ):
             return False
```

This also corrects a second, non-crashing bug at the same site: an `unbounded`
solve carrying a large `objective_value` compared as "above minimum" and so was
accepted as a usable gapfilling database. The `("unbounded", 100)` test case
pins it.

## Audit of every other `objective_value` site in the three named files

```
$ grep -n objective_value modelseedpy/core/msatpcorrection.py \
      modelseedpy/core/msgapfill.py modelseedpy/fbapkg/gapfillingpkg.py
```

| Site | Shape | Can it see `None`? | Action |
|---|---|---|---|
| `msatpcorrection.py:326` | `< minimum_obj` | **Yes — crashed** | **Fixed** |
| `msatpcorrection.py:331` | `elif ... >= minimum_obj` | No, after the fix | No change — see below |
| `msatpcorrection.py:318` | `logger.debug("... %f ...", objective_value, ...)` | Yes, but only at DEBUG level | **Not changed — flagged, see below** |
| `msatpcorrection.py:323` | `output[media.id] = objective_value` | Yes; plain assignment | Safe, no comparison |
| `msgapfill.py:226` | f-string `{sol.objective_value}` | Yes; renders `"None"` | Safe |
| `gapfillingpkg.py:643` | `str(objective_value)` concatenation | Yes; renders `"None"` | Safe |
| `gapfillingpkg.py:651` | `< parameters["minimum_obj"]` | **Yes — crashed** | **Fixed** |

Two notes on that table:

- **`msatpcorrection.py:331`** (`elif solution.objective_value >= minimum_obj:`)
  needs no separate guard. After the fix the `if` branch absorbs every
  non-optimal and every `None` case, so the `elif` is reached only when the
  status is `optimal` and the value is not `None`. (It is in fact now
  unconditionally true when reached; left alone, since the task scope is "no
  unrelated edits".)

- **`msatpcorrection.py:315-320` is a latent crash that was deliberately NOT
  fixed**, because it is a logging call rather than an objective comparison and
  the task said to change nothing else. It is worth a follow-up:

  ```python
  logger.debug(
      "evaluate media %s - %f (%s)",
      media.id,
      solution.objective_value,
      solution.status,
  )
  ```

  `%f` against `None` raises `TypeError` inside logging. It is latent only
  because `logger.defer`s formatting until a handler accepts the record, so it
  fires only when DEBUG logging is enabled for
  `modelseedpy.core.msatpcorrection` — in which case it crashes at line 318,
  *before* reaching the guard fixed here. The new tests deliberately do not
  enable DEBUG logging, so they exercise the guard rather than this.
  Recommended follow-up: change `%f` to `%s`.

Per the task, `modelseedpy/core/msfitnessweighted.py` and
`modelseedpy/fbapkg/fitnessweightedfluxpkg.py` (Jose Faria's port, frozen) were
not touched:

```
$ git diff --stat d55034c HEAD -- modelseedpy/core/msfitnessweighted.py \
      modelseedpy/fbapkg/fitnessweightedfluxpkg.py
       # (no output -- unchanged)
```

## Tests

Added to `tests/core/test_msatpcorreption.py` (which already existed at
`d55034c` with 3 tests and all the model/media fixtures):

- `test_infeasible_atp_medium_is_reported_failed`
- `test_gapfill_database_rejects_unusable_solution`, parametrized over
  `("infeasible", None)`, `("optimal", None)`, `("unbounded", 100)`

### Adaptations from r1's versions

r1's file was written against fork `main`, whose APIs differ from `d55034c`:

| r1 used | At `d55034c` | Adaptation |
|---|---|---|
| `evaluate_growth_media(no_gapfilling=True)` | signature is `evaluate_growth_media(self)` — no such argument | Stubbed `correction.msgapfill` with a `SimpleNamespace` whose `run_multi_gapfill` returns `{}` |
| `monkeypatch.setattr(correction, "get_msgapfill", ...)` | no `get_msgapfill`; `self.msgapfill` is built in `__init__` | Dropped; replaced by the stub above |
| `pkg.original_objective`, `pkg.reset_objective_minimum` | `test_gapfill_database` uses `self.parameters["origobj"]` and drives the bound through `self.pkgmgr.getpkg("ObjConstPkg").constraints["objc"]["1"].lb` | Test builds a fake `pkgmgr` exposing that constraint chain, and sets `parameters["origobj"]` |

### Siblings deliberately NOT ported

The task said to port the two named tests "plus their siblings". Three of r1's
siblings pin behaviour from a *different* fix that is not present at `d55034c`,
so porting them would have added permanently-failing tests and broken the
"fails before, passes after" criterion. Verified in the worktree:

- `test_determine_growth_media_warns_when_nothing_selected` requires a
  `"No ATP test media selected"` warning. `grep -n "No ATP test media"
  modelseedpy/core/msatpcorrection.py` → no match at `d55034c`. Would fail
  before *and* after.
- `test_build_tests_computes_when_never_evaluated` requires `build_tests` to
  evaluate media when `selected_media is None`. At `d55034c` `build_tests` has
  no such branch — it goes straight to `for media in self.selected_media:`
  (line 544), which raises `TypeError` on `None`. Would error before *and*
  after.
- `test_build_tests_preserves_expansion_filter_when_no_media_selected` is
  vacuous at `d55034c`: it asserts `build_tests` does not call
  `restore_noncore_reactions`, and at this base `build_tests` never does. It
  would pass before the fix, so it pins nothing here.

Those three belong with the `build_tests` `is None` guard work, on a base that
has it.

## Verification

Fresh venv, per the task:

```
$ python3.11 -m venv $MAESTRO_TASK_SCRATCH/venv     # Python 3.11.15
$ $MAESTRO_TASK_SCRATCH/venv/bin/pip install -e .   # exit 0
```

Environment: Python 3.11.15, cobra 0.32.1, pytest 9.2.0, modelseedpy 0.4.3
(editable, from the worktree).

### New tests fail at `d55034c`

The fix was reverted with `git apply -R` (source back to base, tests present):

```
$ .../pytest tests/core/test_msatpcorreption.py \
      -k "infeasible_atp_medium_is_reported_failed or gapfill_database_rejects_unusable_solution"
4 failed, 3 deselected        # exit 1
```

Failure reasons, confirming both fix sites:

```
modelseedpy/core/msatpcorrection.py:326: TypeError: '<' not supported between instances of 'NoneType' and 'int'
modelseedpy/fbapkg/gapfillingpkg.py:651: TypeError: '<' not supported between instances of 'NoneType' and 'int'   (x2)
tests/core/test_msatpcorreption.py:387: assert True is False                                                      (unbounded-100)
```

### New tests pass after the fix

```
$ .../pytest tests/core/test_msatpcorreption.py \
      -k "infeasible_atp_medium_is_reported_failed or gapfill_database_rejects_unusable_solution"
4 passed, 3 deselected        # exit 0
```

### Regression framing — `tests/core` + `tests/fbapkg`, same venv, by test name

| | Before fix (at `d55034c`) | After fix |
|---|---|---|
| passed | 107 | **111** |
| failed | 5 | **1** |

Before — 5 failures: the 4 new tests, plus
`tests/core/test_msfitnessweighted.py::test_loopless_solution`.
After — 1 failure: `test_loopless_solution` **only**.

**No test that passed at `d55034c` fails after the fix.** The 4 new tests moved
fail → pass; the single remaining failure also failed at the base, identically.

`test_loopless_solution` is a **pre-existing, environment-dependent failure,
unrelated to this change.** It fails at `d55034c` with the source untouched.
The cause is in the log: `loopless solve failed (in method
'glp_smcp_tm_lim_set', argument 2 of type 'int'); using the LP` — the installed
swiglpk rejects a float for GLPK's integer time-limit argument, so
`MSFitnessWeightedAnalysis` falls back to the LP and reports
`loopless is False` where the test expects `True`. This is a solver-binding
version mismatch in this fresh venv, not a code defect introduced here.

### Per-file results after the fix

| File | Result | Exit |
|---|---|---|
| `tests/core/test_msfitnessweighted.py` | 15 passed, 1 failed (`test_loopless_solution`, pre-existing — above) | 1 |
| `tests/core/test_msfitnessweighted_fva_biomass.py` | 4 passed | 0 |
| `tests/core/test_msatpcorreption.py` | 7 passed | 0 |
| `tests/core/test_msgapfill.py` | 5 passed | 0 |

The success criterion "`test_msfitnessweighted.py` passes" is met for 15 of its
16 tests; the 16th is the pre-existing GLPK-binding failure described above,
which is present at the unmodified base and is not attributable to this change.

### Formatting

The repo enforces `black==22.8.0` via `.pre-commit-config.yaml` (no hooks were
installed in this worktree, so it was run explicitly):

```
$ black --check modelseedpy/core/msatpcorrection.py \
      modelseedpy/fbapkg/gapfillingpkg.py tests/core/test_msatpcorreption.py
3 files would be left unchanged.        # exit 0
```

No trailing whitespace; file ends in a single newline.

## No baseline file written

`build-baselines/` does not exist at `d55034c`, and no `build-baselines/*.json`
exists anywhere in this repo to copy a schema from. Creating one would also
violate this task's explicit success criterion that `git diff --stat d55034c
HEAD` touch only the fix files, the test file and `agent-io/work-records/`.
Regression framing was instead established by running `tests/core` and
`tests/fbapkg` immediately before and after the fix in the same venv, recorded
by test name above.

## Not done, per instructions

- Not pushed.
- The `kbdl-target` ref was not moved.
