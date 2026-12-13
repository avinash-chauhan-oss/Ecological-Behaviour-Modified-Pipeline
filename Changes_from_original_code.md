# Changes from the original code

This file lists every change in the current pipeline compared with the original code. It shows the final state of each file, not the history of edits.

- **Pipeline scripts:** compared with the original repository version.
- **`minReact.m` and `pFBALocal.m`:** compared with RamanLab's MinReact.
- **`fluxVariability.m`:** compared with the COBRA Toolbox original.

The original repository version is commit `5ee4184` (7 Oct 2026, "Initial commit: Upgraded Ecological Behaviour Pipeline").

## At a glance

**Modified (were in the original repository)**

| File | Main change |
|---|---|
| `Minimal_Reactomes.m` | Rescue now COBRApy `minimal_medium` on top of the diet (was COBRA `minimalMedium` with every exchange open at -1000 and missing ones set to -10); third condition Unconstrained; eco arm (`ext`) at cutoff 1.0 (was 0.5); cut05 optional and off (always ran before); WT never saved as an MRM; all alternatives saved; more summary columns; readable CSVs with a column guide |
| `Pairwise_Community.m` | Checks after joining (csense, IEX bounds, no biomass transfer), coupling fields removed before joining, growth in pair and alone from the same model, FVA width, infeasible pairs split into No coexistence / Low-growth rescue, only PASS MRMs used, readable CSV with a column guide |
| `applyDiet.m` | Unconstrained condition fixed (biomass secretion open), O2 always closed and checked, uptake sign fixed, mapping report as 2nd output |
| `calcAlpha.m` | Uses the shared viability threshold |
| `Plot1.m`-`Plot7.m` | Shared classifier, new classes, matched pairs, label/colour fixes (Plot4/5/6/7), R2019b fix in Plot4, settings from `pipelineSettings.m` |
| `classifyInteraction.m` | Unchanged; now called through `pairInteractionType.m` |
| `Diets/high_fiber_vmh.txt`, `Diets/Western_VMH.txt` | Replaced by the VMH tables used in the runs (`EX_*[u]` IDs) |
| `README.md` | Rewritten to match the code (set-up, pinned versions, limitations) |

**New**

| File | What it does |
|---|---|
| `pipelineSettings.m` | Every shared setting, defined once (models, diets, thresholds, COBRApy options, file names) |
| `pipelineModelNames.m` | The list of the 52 models |
| `loadPipelineDiets.m` | Reads the two diet files |
| `findMinimalSupplement.m` + `cobrapy_minimal_supplement.py` | The COBRApy rescue (MATLAB side + Python side) |
| `pairInteractionType.m` | One classification rule for a pair and arm, used by every plot |
| `interactionCategories.m` | Class names and colours |
| `matchedPairs.m` | Pairs classifiable in every arm |
| `readableSummary.m`, `writeColumnGuide.m`, `cellsToText.m` | CSV convention (blank = not applicable, yes/no, 0 = real) and the column guide |
| `Validate_PreRun.m` | Checks to run before a full run |
| `Analysis_MRM_Repertoire.m` | Reactions lost per arm, Jaccard between diet-specific MRMs |
| `Diagnose_MinReactEmpty.m` | One-off diagnostic for empty MRMs |
| `MinReact/minReact.m`, `MinReact/pFBALocal.m` | Modified MinReact files (replace the corresponding files in the MinReact folder) |
| `cobratoolbox_patch/fluxVariability.m` | Modified COBRA Toolbox FVA (replaces the toolbox file) |
| `CHANGES.md`, this file, `LICENSE` | Change history, this overview, licence |

**Removed**

| File | Why |
|---|---|
| `Western_VMH.txt`, `high_fiber_vmh.txt` (repository root) | Duplicates; the diets are read from `Diets/` only |

---

## COBRA Toolbox: `fluxVariability.m`
Replaces `cobratoolbox\src\analysis\FVA\fluxVariability.m`.

1. If Gurobi stops early (status 3) but has a feasible solution, that solution is used with a warning. Before, the whole FVA aborted. This applies to the initial objective solve and to each reaction.
2. The objective flux is clipped to the reaction's [lb, ub].
3. Everything else is the toolbox original, including `addCOBRAConstraints`.

`fastFVA.m` is the toolbox original, and the pipeline no longer calls it.

---

## MinReact: `minReact.m`

1. **Solver settings:** removed `changeCobraSolver`, the global MILP parameter changes and `warning('off')`. The pipeline sets Gurobi once.
2. **Protected reactions:**
   - Reactions in the protected list (eliList) are kept in every candidate network. They are never closed or knocked out.
   - The original kept them only if they carried flux in the zero-norm solution. That rejected almost every candidate for the eco list, and for an ATP maintenance reaction with lb = 0.
3. **Default protected reaction:** the first of ATPM, DM_atp_c_, rxn00062, NGAM, ATPM_c or maintenance found in the model, in that order.
4. **Growth target:**
   - Biomass lb is set to cutoff × WT × (1 − 1e-6), so cutoff 1.0 is not numerically infeasible.
   - A candidate is accepted if its growth is at least target × (1 − 1e-4) − 1e-7.
5. **Base candidate:** the network with no knock-out goes through the same viability check as the others.
6. **Closing unused reactions:**
   - Blocked, zero-flux and MLE reactions are closed, as in the published algorithm. Protected reactions are left open.
   - If closing them stops growth, the MLE reactions that growth needs are reopened and logged (warning `minReact:ReopenedRxns`, saved in `info.ReopenedRxns`).
   - At low growth, an essential reaction can carry less than 1e-8 flux and look unused. Example: `sink_PGPm1[c]` in Coprococcus catus on High_Fiber.
7. **Candidate repair:** if a reduced network cannot reach the growth target, the fewest reactions with flux below 1e-8 are added back, largest flux first, before the candidate is rejected.
8. **Reusing reaction classes:** optional 5th input `RxnClasses`, so pFBALocal runs once and is reused between arms with the same cutoff.
9. **Third output `info`:**
   - the reaction classes
   - the loopless fallback flag
   - every viable candidate and its size (`JnzAll`, `JnzRxns`), not only the smallest ones

---

## MinReact: `pFBALocal.m`

1. **FVA method:** fluxVariability replaces fastFVA/CPLEX.
2. **New `'loopMethod'` option:**
   - The default is `'LLC-NS'` (loopless), used in steps 1, 3 and 4.
   - If a loopless FVA reports the model infeasible, that FVA is rerun as plain FVA and flagged (`LooplessFallback`, `FallbackSteps`).
3. **Step 1 (blocked):** found with all exchanges open, as in the original. Reactions active in a pFBA solution are never called blocked or zero-flux.
4. **Step 3 (zero-flux):** uses the real diet, so it is no longer a copy of step 1.
5. **Step 4 (MLE):**
   - FVA runs at 100% of the optimum, before biomass is fixed.
   - Biomass is then fixed with a relative tolerance (1e-6 × growth).
6. **Step 5 (pFBA-optimal vs ELE):**
   - The FVA **minimises** total flux. The original maximised it, so ELE reactions could carry slack flux and be counted as pFBA-optimal.
   - Plain FVA is used, which is exact at the minimum-flux optimum.
   - The solver status is checked.
   - The classification tolerance is max(tol, 1e-6). `>` and `<=` are used, so no reaction lands in both classes.
   - The `_f`, `_b` and `_r` suffixes are stripped, and `netFlux` is dropped.
   - netFlux is fixed with a relative tolerance.
7. **Option parsing** is cleaned up, and the file works when the model has no `rxnGeneMat`.

---

## `applyDiet.m`

1. **Unconstrained condition:** the biomass exchange blocks uptake only (lb = 0, ub = 1000). The original closed it in both directions, so no model could grow.
2. **Oxygen:** closed in every condition, even when a diet lists it, and checked afterwards.
3. **Name collisions:** an error is raised if lower-casing exchange names makes two names identical.
4. **Diet values:** applied as uptake (lb = −|value|), and positive values are counted.
5. **Name fixes:** `EX_h2` and `EX_glc_D` spellings are standardised.
6. **Second output `mapInfo`:** diet entries, number mapped, mapping rate, unmapped reactions and the O2 check.

---

## `Minimal_Reactomes.m`

1. **Rescue (COBRApy):**
   - The rescue uses COBRApy's standard `cobra.medium.minimal_medium` with `minimize_components=True` (fewest nutrients), as in the original plan. The original repository version used the COBRA Toolbox `minimalMedium` at growth 0.05 with every exchange opened to -1000 (diet ignored, O2 and biomass included) and set the returned exchanges to -10.
   - New `findMinimalSupplement.m` (MATLAB side) and `cobrapy_minimal_supplement.py` (Python side). MATLAB R2019b can only load Python 3.7 or older in-process, and COBRApy 0.32 / gurobipy 13 need 3.10 or newer, so MATLAB runs the Python script as a separate process (model in a temporary `.mat`, result in a temporary `.json`). Reaction and metabolite IDs are passed unchanged (`EX_glc_D(e)`, `glc_D[e]`), so no ID mapping is needed.
   - Target: min(0.01 1/h, 95% of the maximum with all candidate exchanges open).
   - Only nutrients **beyond** the diet count: each diet amount is supplied by a helper reaction annotated as a sink, which `minimal_medium` does not count. The exchange itself carries only the extra uptake.
   - O2 stays closed, and the biomass exchange is never used as a nutrient (its secretion stays open).
   - Drug compounds (metabolites of an AGORA2 'Drug metabolism' reaction) are offered only if no supplement without them exists. `minimal_medium` has no weights, so this replaces the old cost of 100.
   - Tolerances 1e-9 (integrality, feasibility), time limit 300 s per MILP. If `minimal_medium` returns no result, it is retried once at 1e-7 (its re-solve check is sensitive to rounding).
   - New lower bound per nutrient: 1.1 x (diet + extra uptake), at least 0.1. The result is checked on the original model in Python and again in MATLAB before it is used.
   - `Minimal_Reactomes.m` runs a COBRApy self-test before the models (Python, COBRApy, gurobipy matching Gurobi 13, full licence) and stops with a clear message if it fails. Settings: `S.rescue` in `pipelineSettings.m` (Python path, solver, time limit).
2. **Viability threshold:** 1e-6 is used both for "WT grows on the diet" and for extinction.
3. **Supplement scope:** the supplement is used only to build the MRM. WT growth on the plain diet is still reported, and the MRM is flagged `Supplemented_PASS`.
4. **Arms:**
   - **cut1 (strict):** cutoff 1.0, only the ATP maintenance reaction protected.
   - **ext (eco):** cutoff 1.0 (was 0.5 in the original), every `EX_` reaction and every reaction with a metabolite in `[e]`/`(e)` protected.
   - **cut05:** optional (`runCut05` in `pipelineSettings.m`, off by default; the original always ran it).
5. **Shared classes:** pFBA classes are computed once per model and diet and shared by cut1 and ext.
6. **WT never saved as MRM:** if MinReact fails or finds nothing, the arm gets a status (`MINREACT_FAILED`, `MINREACT_EMPTY`).
7. **Saved alternatives:** every minimum-size alternative (`Jmin_<arm>`) and every viable candidate (`Jall_<arm>`) is saved in each `.mat`.
8. **Summary columns:**
   - diet entries, mapped, mapping rate
   - ATP maintenance reaction used
   - WT and MRM internal reaction counts
   - number of alternatives
   - loopless fallback per arm
9. **Wide CSV:** one row per model with every summary column per condition, named `<HF|WES|UNC>_<column>` (e.g. `HF_WTGrowth`).
10. **Removed:** the step that re-applied the diet to saved MRMs, which had no effect.
11. **Other:** the empty `catch` is replaced by a logged warning. There is a check that old COBRA 2 copies in MinReact subfolders do not shadow the toolbox. Also `rng(0)`.
12. **Conditions:** High_Fiber, Western and Unconstrained (three conditions; the original had the two diets only).

---

## `Pairwise_Community.m`

1. **Diet:** communities grow on the original, unsupplemented diet applied to the shared lumen. `APPLY_SUPPLEMENT_IN_PAIR = true` also gives rescued members their supplement.
2. **Coexistence:** imposed with a biomass floor of 0.001 per member. No fixed abundance ratio is used.
3. **Members' exchanges:** opened to ±1000 with biomass uptake blocked.
4. **Checks after joining:**
   - csense size and all non-biomass IEX reactions at ±1000 are asserted.
   - Biomass can only go member → lumen, so it cannot pass between members.
5. **Coupling fields:** `C`, `d`, `dsense` and `ctrs` are removed before joining. Coupling is off by design, and six models carry these fields, which broke joining with "non-existent field 'd'".
6. **Growth reported:**
   - each member's growth in the pair, and alone in the same joined model
   - biomass FVA at 99.99% of the community optimum, with the interval width (`FVAWidth` columns)
7. **Infeasible pairs:** labelled `INFEASIBLE_AT_FLOOR_NO_COEXISTENCE`, or `INFEASIBLE_AT_FLOOR_LOW_GROWTH` when both members can still grow at 1e-6. For low-growth pairs, the growths of that optimum are saved.
8. **MRM arms used:** only those with status `PASS` or `Supplemented_PASS`. Others are written as `MRM_STATUS_<status>` and left out.
9. **Other:** `community_fva` asserts csense instead of silently creating it. Error logs include the error identifier. `rng(0)`.

---

## Classification and plots

1. **Pair growth:** taken from the pair optimum, and growth alone from the same joined model. The original used each member's FVA maximum separately, and those maxima cannot happen together.
2. **One shared rule:** `pairInteractionType.m` uses `calcAlpha` and `classifyInteraction`.
3. **New classes:**
   - **Obligate rescue:** a member cannot grow alone but grows in the pair.
   - **Ambiguous:** the class differs at the reported split and at the two extreme FVA splits (flowchart 4).
   - **No coexistence:** the pair cannot coexist even at 1e-6. It is no longer counted as pair growth 0, which produced Neutralism artefacts.
   - **Low-growth rescue:** both members grow at 1e-6 but not at the 0.001 floor. These are usually members that cannot grow alone and are weakly rescued by the partner. They are no longer counted as No coexistence.
4. **Failed pairs:** technical failures are "Failed" and left out.
5. **`interactionCategories.m`:** names and colours for all classes.
6. **Matched pairs:** each diet's plots count only the pairs classifiable in every arm (`matchedPairs.m`), so WT and MRM bars count the same pairs. N is printed.
7. **Label and colour fixes:**
   - Plot4/5/6 had category labels and colours shifted (for example, "Neutral" was really Competition). This is fixed.
   - Plot7 counted Neutralism as Negative and Competition as Neutral. This is fixed.
   - Plot7 leaves Ambiguous, No coexistence and Low-growth rescue out of the three meta classes.
8. **Plot4:** uses `caxis`, because `clim` does not exist in R2019b. Unclassified cells are white.
9. **Titles:** the ext arm is titled "cutoff 1.0".
10. **Unconstrained:** computed but not plotted (reference condition).

---

## New files

- **`Validate_PreRun.m`:** run before a full run. It checks:
  - diet mapping, exchange lb ≤ 0, O2 closed
  - csense and IEX bounds after joining, biomass import
  - merge preservation (joint vs monoculture growth), statuses
  - models with coupling fields, always testing one pair of them
  - the COBRApy rescue (check 8): set-up self-test, then the rescue on every model/diet that cannot grow on the plain diet (`Validate_Rescue.csv`)

  It skips an old-format summary CSV and writes `Validate_PreRun_failures.txt`.
- **`Analysis_MRM_Repertoire.m`:** exchange, transport and internal reactions deleted per organism, diet and arm, plus the Jaccard similarity between diet-specific MRMs.
- **`pipelineModelNames.m`:** explicit list of the 52 models.
- **`matchedPairs.m`:** pairs classifiable in every arm.
- **`Diagnose_MinReactEmpty.m`:** diagnostic for models with no minimal reactome.
- **`readableSummary.m`** and **`writeColumnGuide.m`:** summary CSVs use blank for not applicable and yes/no for flags; `minReactModels_ColumnGuide.csv` explains every column.
- **`findMinimalSupplement.m`** and **`cobrapy_minimal_supplement.py`:** the COBRApy rescue (see `Minimal_Reactomes.m` above).
- **`pipelineSettings.m`:** every shared setting defined once (models, diet files and names, `runCut05`, thresholds, COBRApy options, output names). Before, each script had its own copy (the 52-model list three times, the diet reader three times, `RUN_CUT05` in ten files).
- **`loadPipelineDiets.m`:** the one diet reader (`EX_*[u]` -> `EX_*(e)`, `EX_H2` / `EX_glc` renames).
- **`cellsToText.m`:** the one CSV convention (blank = not applicable, yes/no, 15 significant digits), used by every CSV the pipeline writes.

## README

Updated to match the code:
- three conditions
- COBRApy rescue and its one-time set-up (conda env `cobrapy`)
- biomass secretion open
- coupling off, listed as a limitation
- the `fluxVariability.m` replacement
- the new classes and fallback columns
- `addpath` (not `genpath`) for MinReact
- pinned versions (MATLAB R2019b, Gurobi 13.0.2, COBRA Toolbox, MinReact, Python 3.11, COBRApy 0.32.1, gurobipy 13.0.2)

## Known limitations

- Coupling constraints are not used in pairs.
- The rescue can still pick a drug compound if no physiological set works (warning `minSupp:Drug`). Check `AddedNutrients`.
- `minimal_medium` returns one of several equally small supplements. For 5 of the 9 rescued cases it picks a different single nutrient than the old MATLAB MILP (e.g. `EX_succ` instead of `EX_alaasp` for Akkermansia on High_Fiber); the number of nutrients is the same in all 9.
- MRMs are not unique. All alternatives are saved, but the pairs use the first one.
