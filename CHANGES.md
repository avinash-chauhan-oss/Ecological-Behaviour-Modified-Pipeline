# Changes 2026-12-11 (4): one set of settings and conventions for every script

No result changes: every threshold keeps its value; only where it is defined moved.

- New `pipelineSettings.m`: models, diet files and condition names, `runCut05`, thresholds
  (viability 1e-6, pair floor 0.001, low-growth floor 1e-6, FVA fraction 0.9999, alpha
  threshold 0.1, minReact tolerance 1e-8, rescue target 0.01), COBRApy options (Python path
  included) and output names. Used by Minimal_Reactomes, Pairwise_Community,
  Validate_PreRun, Analysis_MRM_Repertoire, Plot1-7, calcAlpha, pairInteractionType,
  matchedPairs and interactionCategories. Before: `RUN_CUT05 = false; % must match` in ten
  files, the 52-model list copied into Pairwise and Validate, COBRApy options copied into
  Validate, 1e-6 / 0.001 / 0.1 typed as literals in many places.
- New `loadPipelineDiets.m`: the diet reader that was copied in Minimal_Reactomes,
  Pairwise_Community and Validate_PreRun.
- New `cellsToText.m`: one CSV writer convention (blank = not applicable, yes/no, 0 = real),
  now also used by Validate_Rescue.csv, MRM_RepertoireLoss.csv and MRM_DietJaccard.csv
  (they wrote NaN before). Pairwise's own copy was removed.
- `minReactModels_WideSummary.csv`: columns are now the long-file names with a condition
  prefix (`HF_WTGrowth`, `HF_SupplementedGrowth`, `HF_WasSupplemented`,
  `HF_MRM_cut1_Growth`, ...) instead of a second naming scheme (`HF_WT_Growth`,
  `HF_Supp_Growth`, `HF_Was_Supp`, `HF_MRM_cut1`, ...). It now also carries the columns it
  left out before (diet mapping counts, NGAM, alternatives). The column guide has one row
  for it instead of twelve.
- `Analysis_MRM_Repertoire.m`: arms named `cut1` / `ext` / `cut05` (was `strict` / `eco` /
  `strict05`), as in every other file.
- `Pairwise_Community.m`: status `Missing_MRM_File` renamed `MISSING_MRM_FILE` (the other
  pair statuses are upper case; it never occurred in the runs).
- Docs updated.

# Changes 2026-12-11 (3): readable community CSV

- `Pairwise_Community.m`: `Community_Results_Wide_52Models.csv` uses blank instead of NaN
  for not applicable / not computed (numbers kept at 15 significant digits), and the run
  writes `Community_Results_ColumnGuide.csv` explaining every column, status and what a
  blank means. Plot1-7 read blanks as NaN, so their results do not change.
- The 2026-12-11 Pairwise CSV was reformatted with the same rule (no rerun; the
  interaction classes computed from it are identical).

# Changes 2026-12-11 (2): readable summary CSVs

- New `readableSummary.m`: writes the summary tables with one convention. Blank = not
  applicable / not computed (no more NaN): columns of arms that were not run (e.g. cut05
  when `RUN_CUT05 = false`, all arms after WT_Extinction), rescue columns for models that
  were not rescued, diet-mapping columns in Unconstrained, `Ext_Protected_OK` when there is
  no eco MRM. Flags (`WasSupplemented`, `Ext_Protected_OK`, `LooplessFallback_*` and wide
  equivalents) are `yes`/`no` instead of 1/0. 0 is always a real value. Before, a skipped
  cut05 arm showed NaN growth but 0 alternatives and 0 fallback.
- New `writeColumnGuide.m`: writes `minReactModels_ColumnGuide.csv` next to the summaries,
  with the meaning, values/units and "blank means" of every column.
- `Minimal_Reactomes.m`: writes both summaries through `readableSummary` and writes the guide.
- The 2026-12-11 run's CSVs were reformatted with the same rules (no rerun; values unchanged).
- README: summary CSV conventions.

# Changes 2026-12-11: rescue with COBRApy

The wild-type rescue now uses COBRApy's `cobra.medium.minimal_medium`
(`minimize_components=True`) instead of the MATLAB/Gurobi MILP `find_minimal_supplement`.
The rest of the pipeline is unchanged (MATLAB + COBRA Toolbox + Gurobi).

### New: `cobrapy_minimal_supplement.py`
- Builds a COBRApy model from the diet-applied MATLAB model (IDs unchanged) and calls
  `minimal_medium`. Diet uptake is supplied by helper reactions annotated as sinks, which
  `minimal_medium` does not count, so only nutrients beyond the diet count.
- Same rules as before: target min(0.01, 95% of max), O2 closed, biomass never a nutrient
  (secretion open), drug compounds only if nothing else works (first pass without them),
  tolerances 1e-9, time limit 300 s, one retry at 1e-7 if `minimal_medium` returns None.
- Checks the supplement on the original model and returns new lower bounds as JSON.
- `--selftest [solver] [gurobi major]` prints versions, checks gurobipy 13 and solves a
  MILP too large for the pip size-limited licence.

### New: `findMinimalSupplement.m`
- MATLAB side: builds the candidate and drug masks (code moved from `Minimal_Reactomes.m`),
  writes a temporary `.mat`, runs the Python script as a separate process (MATLAB R2019b
  supports only Python <= 3.7 in-process; COBRApy 0.32 and gurobipy 13 need >= 3.10), reads
  the JSON and returns `[addedRxns, addedLbs, errMsg, info]` (same first three outputs as the
  old local function). `findMinimalSupplement('selftest', [], opts)` runs the set-up check.

### `Minimal_Reactomes.m`
- Calls `findMinimalSupplement` instead of the local `find_minimal_supplement`; the local
  functions `find_minimal_supplement` and `is_drug_exchange` are removed.
- New settings `COBRAPY_PYTHON`, `COBRAPY_SOLVER`, `RESCUE_TIME_LIMIT`.
- Runs the COBRApy self-test before the models and stops with a clear message if it fails.
- Header comment no longer says "no Python".

### `Validate_PreRun.m`
- New check 8: COBRApy self-test, then the rescue on every model/diet that cannot grow on
  the plain diet; results in `Validate_Rescue.csv`.

### Docs
- `README.md`: COBRApy rescue, one-time set-up (conda env `cobrapy`), pinned Python
  versions. `Changes_from_original_code.md` updated.

### Diets
- `Diets/high_fiber_vmh.txt` and `Diets/Western_VMH.txt` replaced by the two VMH diet
  tables used in all runs (`agora_2_models\Diets`, `EX_*[u]` IDs). The older copies in the
  repository (and the duplicates in the repository root) were different files and are removed.
- Comment in `Minimal_Reactomes.m`, `Pairwise_Community.m`, `Validate_PreRun.m`: only these
  two diet files are used; other files in `Diets\` are ignored.

### Test
- The Python helper reproduced all 9 rescued cases of the 2026-12-04 run (same number of
  nutrients in all 9, the same nutrients in 4; the other 5 are equally small alternatives. Run with GLPK here; your PC uses Gurobi).
  `findMinimalSupplement.m` was run end-to-end in GNU Octave; it was not run in MATLAB here.

---

# Changes 2026-12-03

Applied on top of the 2026-11-29 fixes below. All files were parse-checked only;
nothing was run on the AGORA2 models or with Gurobi, so run `Validate_PreRun.m` and a
small test (a few models and pairs) before the full rerun.

### `pFBALocal.m`
- Step 4: the MLE FVA runs before biomass is fixed (fluxVariability at 100% already holds
  biomass at its own optimum); biomass is then fixed with a relative tolerance (1e-6 x f).
- Step 5: the FVA now **minimises** netFlux (it maximised it, which let ELE reactions carry
  ~1e-3 of slack and be counted as pFBA-optimal). Plain FVA in this step only: the total-flux
  row touches every reaction, so loopless preprocessing would treat exchanges as internal,
  and at the minimum-flux optimum no loop can carry flux anyway.
- Step 5 checks `MinimizedFlux.stat`, classifies with `max(tol, 1e-6)`, uses `>` / `<=`,
  strips `_f`, `_b` and `_r` (reverse-only reactions were never knock-out candidates) and
  drops `netFlux`.
- Steps 1, 3 and 4 keep `LLC-NS`. If one reports the model infeasible, it is rerun as plain
  FVA and `RxnClasses.LooplessFallback` is set.

### `minReact.m`
- Guard after closing blocked / zero-flux / MLE reactions: if growth is lost, the MLE
  reactions growth needs are reopened (`info.ReopenedRxns`, warning `minReact:ReopenedRxns`).
  In the first full run Blautia wexlerae, Coprococcus catus and Lactobacillus mucosae had no
  MRM on High_Fiber: at their low growth a needed reaction (e.g. `sink_PGPm1[c]`) carried
  less flux than tol, was classed MLE and closed.
- Candidate repair: if a reduced network fails, the fewest reactions with flux below tol
  (largest first) are added back before the candidate is rejected.
- Optional 5th input `RxnClasses` (reuse pFBALocal between arms with the same cutoff).
- 3rd output `info`: `RxnClasses`, `LooplessFallback`, and every viable candidate
  (`JnzAll`, `JnzRxns`), not only the minimum-size ones.

### `fluxVariability.m`
- The initial (objective) solve also accepts a stat 3 incumbent with a warning. This only
  loosens the FVA constraint (wider ranges, fewer reactions removed).

### `Minimal_Reactomes.m`
- pFBA classes computed once for cut1 and reused for ext.
- New columns `LooplessFallback_cut1/_ext/_cut05` (summary) and `<diet>_LooplessFallback_*` (wide).
- Saves `Jall_<arm>` (all viable candidates, sparse logical) and `loopless_fallback`.
- Minimal supplement MILP: `intTol` 1e-9, guards for an empty result, warning on stat 3,
  nutrients picked by actual extra uptake (`v < plainLb - 1e-9`) instead of `y > 0.5`.
- Rescue MILP: drug compounds (metabolites of an AGORA2 'Drug metabolism' reaction) cost 100
  instead of 1, so they are picked only when no set of physiological nutrients works (the
  first full run picked 7-aminoclonazepam for Phascolarctobacterium).

### `Pairwise_Community.m`
- MRM arms are used only with status `PASS` / `Supplemented_PASS` (SuboptimalMRM is left out,
  written as `MRM_STATUS_<s1>|<s2>`).
- `ME.identifier` in error logs; `assert_csense` reports a missing csense correctly.
- Coupling constraints stay off (documented limitation).
- Coupling fields (`C`, `d`, `dsense`, `ctrs`) are removed from both members before joining.
  Some models (Bacteroides fragilis, the two Bifidobacteria, E. coli, Haemophilus,
  Prevotella ruminicola) carry them, and the joined model had `C` but no `d`, so every pair
  of these models failed with "Reference to non-existent field 'd'".

### Classification and plots
- `pairInteractionType.m`: class 8 **Ambiguous** (class differs at the extreme FVA splits,
  flowchart 4) and class 9 **No coexistence** (infeasible at the 0.001 floor; before, these got
  pair growth 0 and became Neutralism/Amensalism artefacts). Technical failures stay "Failed".
- `interactionCategories.m`: names and colours for classes 8, 9 and 10.
- Class 10 **Low-growth rescue**: status `INFEASIBLE_AT_FLOOR_LOW_GROWTH` (both members grow at
  >= 1e-6 but not at the 0.001 floor). Pairwise now saves the pair growths of that low-growth
  optimum. In the first run these were 183 High_Fiber and 42 Western WT pairs, all with a
  member that cannot grow alone; before they were counted as No coexistence.
- New `matchedPairs.m`; Plot1-7 count only pairs classifiable in every arm and print N.
- Plot7 leaves Ambiguous / No coexistence out of the three meta classes.

### Other
- `Analysis_MRM_Repertoire.m` uses the explicit list in the new `pipelineModelNames.m`.
- `Validate_PreRun.m` fails a pair when the monoculture growth is NaN. Check 7 skips a summary
  CSV from the older pipeline instead of erroring. It lists the models with coupling fields,
  drops those fields before joining (as Pairwise does), and always tests one pair of them.
- README: MATLAB rescue, biomass secretion open, coupling off, fluxVariability override,
  new classes, LooplessFallback columns. Gurobi pinned to 13.0.2.

---

# Fixes applied (2026-11-29)

All code is MATLAB R2019b. Every fixed file was parse-checked; `applyDiet` and the new
minimal-supplement MILP were also run on toy models. Nothing was run on the real AGORA2
models or with Gurobi, so run `Validate_PreRun.m` first.

## Where the files are

| File | Location | Your previous version |
| --- | --- | --- |
| `fluxVariability.m` | patched in place in `cobratoolbox\src\analysis\FVA\` | `fluxVariability.m.bak_user_2026-11-29` next to it |
| `fastFVA.m` | reverted to the toolbox original in place | `fastFVA.m.bak_user_2026-11-29` next to it |
| `minReact.m`, `pFBALocal.m` | replaced in place in `C:\Users\Avinash Chauhan\MinReact\` (copies in `fixes/MinReact/`) | `*.m.bak_user_2026-11-29` next to them |
| Pipeline scripts, plots, helpers, validation, analysis, README | `fixes/pipeline/` in the project files: copy them into your pipeline folder | your originals are untouched |

`applyDiet.m`, `pairInteractionType.m` and `interactionCategories.m` are functions, so they keep
their names; back up your own `applyDiet.m` before you copy the new one over it.
`initCobraToolbox.m` was not changed: your git-check bypass is fine.

## Changes per file

### cobratoolbox `fluxVariability.m` (now = toolbox original + 2 fixes)
- All your debug edits are removed, including the extra debug LP and the debug prints.
- `addCOBRAConstraints` is restored, which fixes the too-wide FVA ranges from the hit-bounds shortcut.
- Status 3 (solver stopped early but has a feasible incumbent, e.g. a MILP time limit) now uses the incumbent and warns. Before, it aborted the whole FVA.
- `getObjectiveFlux` uses the first objective entry and keeps the clipping to [lb, ub].

### cobratoolbox `fastFVA.m`
- Reverted to the original. Nothing in the pipeline calls fastFVA any more.

### MinReact `minReact.m`
- Removed `changeCobraSolver`, the global MILP parameter changes and `warning('off')`.
- eliList reactions are now always kept in every candidate network. They are never closed or knocked out. The old rule needed non-zero flux in a zero-norm solution, so it rejected almost every candidate for the eco list and for an ATP maintenance reaction with lb = 0.
- Growth test: biomass lb is set to cutoff × WT × (1 − 1e-6). A candidate is accepted at ≥ target × (1 − 1e-4) − 1e-7, the same rule as `get_minimal_reactome`.
- The base (no knock-out) candidate goes through the same viability check as the others.
- MLE reactions are closed again, as in the published algorithm. eliList reactions are excluded from that step.
- Default eliList: the first of ATPM, DM_atp_c_, rxn00062, NGAM, ATPM_c, maintenance, in that priority order.

### MinReact `pFBALocal.m`
- Blocked reactions are found with all exchanges open, as in the original. The zero-flux FVA uses the real diet, so these are no longer two identical FVAs.
- New `'loopMethod'` option. The default stays `'LLC-NS'` (your choice). `1` gives plain FVA, which is much faster.
- netFlux is fixed with a relative tolerance. Option parsing is cleaned up, and the file works without `rxnGeneMat`.

### `applyDiet.m`
- **Bug fix:** in the Unconstrained condition the biomass exchange was closed in both directions, so growth was 0 for every model. Uptake is now blocked and secretion stays open.
- Oxygen is closed in every condition, even when a diet lists it, and this is checked (errors if not).
- Errors on lower-case name collisions.
- Diet values are applied as uptake (lb = −|value|), and positive values are counted.
- A second output, `mapInfo`, returns the diet mapping rate, the unmapped reactions and the O2 check.

### `Minimal_Reactomes_fixed.m`
- The COBRApy helper is removed and replaced by `find_minimal_supplement`, a MATLAB/Gurobi MILP. It finds the fewest extra exchange uptakes that reach 0.01 1/h (or 95% of the maximum, if that is lower), on top of the diet. O2 stays closed and the biomass exchange is never used as a nutrient. The old helper closed EX_biomass, so every rescue failed.
- The same 1e-6 viability threshold (`VIABILITY_TOL`) is used for extinction and for "WT grows on the diet".
- The no-effect step that re-applied the diet to saved MRMs is removed. Pairwise applies the diet on the lumen.
- Strict arm: the first ATP maintenance reaction, in priority order. Models with none are logged.
- Eco arm: every `EX_` reaction plus every reaction with a metabolite in `[e]`/`(e)`.
- New summary columns: DietEntries, DietMapped, DietMapRate, NGAM_Rxn, WT/cut1/ext/cut05 internal reaction counts, and the number of alternatives per arm. The wide CSV gets the map rate and the internal counts.
- All alternative minimal reactomes (`Jmin_cut1`, `Jmin_ext`, `Jmin_cut05`, plus `Jmin_rxns`) are saved in each `.mat`, along with the diet mapping info.
- The empty `catch` is replaced by a logged warning. A pre-flight check warns if the old COBRA 2 `sparseLP`/`fastFVA` copies in MinReact subfolders shadow the toolbox.
- `rng(0)`.

### `Pairwise_Community_fixed.m`
- Members' exchanges are opened with biomass uptake blocked. After joining, the script asserts csense size and that all non-biomass IEX reactions are at ±1000. Biomass IEX reactions then only allow member → lumen, and EX_biomass[u] has no uptake.
- `C`, `d`, `dsense`, `ctrs` are no longer stripped.
- `community_fva` asserts csense instead of silently creating it.
- New columns `<arm>_M1_FVAWidth_<diet>` and `<arm>_M2_FVAWidth_<diet>`.
- `APPLY_SUPPLEMENT_IN_PAIR` option (default false) re-applies rescued members' supplements on the lumen.
- The header documents imposed coexistence (0.001 floor) and that no fixed ratio is used. `rng(0)`.

### `Plot1_fixed.m` … `Plot7_fixed.m` + `pairInteractionType.m` + `interactionCategories.m`
- Pair growth = `<arm>_Mk_Pair`, alone = `<arm>_Mk_Alone` (same joined model). Statuses are respected: OK pairs are used, INFEASIBLE pairs get pair growth 0, and failed or missing arms are skipped and counted.
- Arms come from `RUN_CUT05`, with an error if the CSV doesn't match.
- New class 7 **Obligate rescue**: a member can't grow alone but grows in the pair.
- One rule for all plots, in `pairInteractionType.m`, which uses your existing `calcAlpha` and `classifyInteraction`.
- Plot4/5/6 had category labels and colours shifted against `classifyInteraction`. For example, "Neutral" was really Competition. This is fixed.
- Plot7 counted Neutralism as Negative and Competition as Neutral. This is fixed.
- Plot4 now uses `caxis`, because `clim` doesn't exist in R2019b. Unclassified cells are white.
- The ext arm is titled "cutoff 1.0", not "0.5 + EXT".

### New: `Validate_PreRun.m`
Checks diet mapping per model and diet, exchange lb ≤ 0, O2 closed, csense after joining, IEX at ±1000, biomass import (LP), merge preservation (joint vs monoculture, 1e-6 relative) for all pairs and diets, and empty statuses in the outputs. It errors at the end and writes `Validate_PreRun_failures.txt`.

### New: `Analysis_MRM_Repertoire.m`
Writes `MRM_RepertoireLoss.csv`: EX, transport and internal reactions deleted per organism, diet and arm. Also writes `MRM_DietJaccard.csv`: Jaccard similarity between the up to 6 diet-specific MRMs of each organism.

### `README_fixed.md`
Updated to match the code: 3 conditions, MATLAB rescue, ext at cutoff 1.0, imposed coexistence, validation step, addpath not genpath. Versions are pinned. The Gurobi version is a placeholder for you to fill in.

## To-Do.pdf checklist

| Item | Result |
| --- | --- |
| Log diet mapping rate per model per diet | Applied (log line, summary CSV, validation CSV) |
| Close EX_o2 and check it | Applied (all conditions, asserted) |
| Assert no lower-case collisions | Applied (applyDiet errors) |
| WT / MRM-strict / MRM-eco categories | Already present (cut1 / ext); eco definition changed to "any metabolite in [e]" |
| Report internal reaction counts | Applied |
| Rescue only if WT < 1e-6, same threshold | Applied (`VIABILITY_TOL`) |
| Minimal medium at 0.01 1/h, union with diet, O2 closed, mark supplemented | Applied with COBRApy `minimal_medium` (2026-12-11; a MATLAB MILP was used before that) |
| Remove initCobraToolbox / ibm_cplex from minReact | Already present in your copy; the remaining changeCobraSolver is now removed too |
| Remove empty catches | Applied (the one left) |
| Never save WT as MRM; MINREACT_FAILED status | Already present |
| GrowthRateCutoff = 1 | Already present (cut1 and ext) |
| intersect priority order + log missing NGAM | Applied |
| Status per model × diet × arm in wide CSV | Already present |
| Save all alternatives from Jmin | Applied |
| Delete 10:1 coupling | Already present (none in current code) |
| Biomass floors 0.001, document imposed coexistence | Already present (floors); documentation applied |
| Hard csense assertion | Applied |
| Reset exchanges to ±1000, assert IEX after joining | Applied |
| Close biomass transfer through lumen | Applied. Only biomass **uptake** is closed: closing EX_biomass[u] completely would block all growth |
| Don't strip C, ctrs, d, dsense | Applied |
| Viability test above 1e-6 | Already present (0.002) |
| Biomass FVA at optimum + interval width | FVA already present; width columns applied |
| Pre-run validation script (8 checks) | Applied (`Validate_PreRun.m`) |
| Obligate rescue category | Applied |
| Exchange-repertoire loss analysis | Applied (`Analysis_MRM_Repertoire.m`) |
| Diet-specific MRM Jaccard | Applied (same script) |
| Deduplicate calcAlpha / classifyInteraction | Already separate files; the shared rule is now in `pairInteractionType.m` |
| Parameterise hard-coded C:\ paths | Already present (scripts use `pwd`) |
| Explicit model list instead of dir(*.mat) | Already present |
| Pin versions in README | Applied (Gurobi version to fill in) |
| Fix README 10:1 claims | Not applicable (no such claim now); other stale README text fixed |
| Fixed random seed | Applied (`rng(0)`; nothing is randomly sampled) |
