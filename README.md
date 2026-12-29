# Ecological Behaviour of Minimal Reactomes (Modified Pipeline)

This repository contains the upgraded MATLAB pipeline for extracting Minimal Reactomes from 52 AGORA2 gut microbiome models and analysing their pairwise ecological interactions under three conditions (High Fiber, Western, Unconstrained).

## Pipeline Overview

### 0. Shared settings (`pipelineSettings.m`)
Every setting used by more than one script is defined once in `pipelineSettings.m`: the model list, the two diet files and condition names, `runCut05`, the thresholds (viability 1e-6, pair floor 0.001, low-growth floor 1e-6, FVA fraction 0.9999, alpha threshold 0.1, minReact tolerance 1e-8, rescue target 0.01), the COBRApy options (including the Python path) and the output file names. Change a value there, not in the scripts. Diets are read by `loadPipelineDiets.m` and every CSV is written with `cellsToText.m` (blank = not applicable, yes/no flags, 0 = a real value).

### 1. Diet Application (`applyDiet.m`)
- Applies two physiological diets, **High Fiber** and **Western** (VMH), plus an **Unconstrained** condition (all exchanges open).
- Only two diet files are used: `Diets/high_fiber_vmh.txt` and `Diets/Western_VMH.txt` (VMH tables, lumen IDs `EX_*[u]`, converted to `(e)` for single models). Other files in `Diets/` are ignored.
- Oxygen exchange is closed in every condition (anaerobic gut); biomass cannot be taken up.
- Standardises metabolite nomenclature (`EX_h2`, `EX_glc_D`), refuses ambiguous lowercase name collisions, and reports the diet mapping rate per model.

### 2. Minimal Reactome Extraction (`Minimal_Reactomes.m`)
- **Wild-Type Rescue (COBRApy):** if WT growth on the plain diet is below 1e-6 (the same threshold used for extinction), a minimal supplement is found with COBRApy's standard `cobra.medium.minimal_medium` (`minimize_components=True`, a MILP for the fewest nutrients) at min(0.01 1/h, 95% of the maximum). `findMinimalSupplement.m` sends the diet-applied model to `cobrapy_minimal_supplement.py`, which runs in a separate Python process (MATLAB R2019b can only load Python 3.7 or older, and COBRApy 0.32 / gurobipy 13 need Python 3.10 or newer). Rules:
  - diet uptake is free: each diet amount is supplied by a helper reaction that `minimal_medium` does not count, so only nutrients taken up **beyond** the diet count;
  - oxygen stays closed; the biomass exchange is never a nutrient and its secretion stays open;
  - drug compounds (metabolites of an AGORA2 'Drug metabolism' reaction) are offered only if no supplement without them exists;
  - solver tolerances 1e-9 (integrality, feasibility), so trace nutrients are reported; the result is checked on the original model before it is used.
  The supplement is used only to build the MRM; WT growth on the plain diet is still reported as 0 and the MRM is flagged `Supplemented`.
- **Biomass exchange:** in every condition its uptake is closed (lb = 0) and its secretion stays open (ub = 1000). Closing it in both directions would make growth infeasible, because biomass would have nowhere to go.
- **Model categories:**
  - **WT:** the unmodified AGORA2 model.
  - **MRM-strict (`cut1`):** `GrowthRateCutoff = 1.0`, only the ATP maintenance reaction protected.
  - **MRM-eco (`ext`):** `GrowthRateCutoff = 1.0`, every `EX_` reaction and every reaction with a metabolite in `[e]` protected (the ecological interface).
  - Optional **`cut05`** (`S.runCut05 = true` in `pipelineSettings.m`): strict arm at `GrowthRateCutoff = 0.5`.
- **Summary CSVs** (`minReactModels/minReactModels_Summary.csv`, one row per model and condition; `minReactModels_WideSummary.csv`, one row per model, with the same column names prefixed `HF_` / `WES_` / `UNC_`, e.g. `HF_WTGrowth`): a blank cell means "not applicable / not computed" (arm not run, model not rescued, no diet in Unconstrained), flags are `yes`/`no`, and 0 is always a real value (e.g. `WTGrowth` 0 = no growth on the plain diet). Every column is explained in `minReactModels/minReactModels_ColumnGuide.csv`.
- Internal (non-exchange, non-transport) reaction counts are reported so strict and eco arms are comparable. All alternative minimal reactomes of minimum size (`Jmin_<arm>`) and every viable candidate found by MinReact (`Jall_<arm>`, sparse logical) are saved.
- **pFBA classes (`pFBALocal.m`):** blocked, zero-flux and MLE reactions use loopless FVA (`LLC-NS`). If a loopless FVA reports the model infeasible (LP growth that needs an energy-generating cycle), that FVA is rerun as plain FVA and the arm is flagged in the `LooplessFallback_<arm>` columns of `minReactModels_Summary.csv`. The pFBA-optimal / ELE step minimises total flux and uses plain FVA: at the minimum-flux optimum no loop can carry flux, so it is exact (loopless preprocessing would also misread the total-flux row). The classes are computed once and shared by `cut1` and `ext` (they do not depend on the protected list).

### 3. Pairwise Community Analysis (`Pairwise_Community.m`)
- Communities are grown on the **original, unsupplemented diets** applied to the shared lumen (set `APPLY_SUPPLEMENT_IN_PAIR = true` to also give rescued members their supplement).
- Coexistence is **imposed**, as in the standard method (`simulatePairwiseInteractions`): each member's biomass has a floor of 0.001. No fixed abundance ratio is used.
- Biomass cannot pass between members; csense and IEX bounds are checked after joining.
- Evaluates WT and the MRM arms in pairwise combinations (1,326 pairs).
- Reports each member's growth in the pair and alone in the same joined model, plus biomass FVA at 99.99% of the community optimum and the interval width.
- **Output** `Community_Results_Wide_52Models.csv`: blank = not applicable / not computed (e.g. no pair growth for `INFEASIBLE_AT_FLOOR_NO_COEXISTENCE`, no FVA unless the status is `OK`), 0 is a real value (e.g. `M1_Alone` 0 = cannot grow alone). Every column and status is explained in `Community_Results_ColumnGuide.csv`.
- Only MRM arms with status `PASS` or `Supplemented_PASS` are used; other arms (e.g. `SuboptimalMRM`) are written as `MRM_STATUS_<status>` and left out.
- **Coupling constraints are not used** (by design, as in flowchart 3). Limitation: a member held at the 0.001 floor can still carry large metabolic flux for its partner. `coupleRxnList2Rxn` (c = 400, u = 0.01, as in `joinModelsPairwiseFromList`) can be added after joining in a later version.

### 4. Visualisation (`Plot1.m` – `Plot7.m`)
- **Plot 1:** Interaction types stacked bar chart (WT + 3 MRM cuts × 2 diets)
- **Plot 2:** Monoculture vs community growth scatter (4×2 grid)
- **Plot 3:** Interaction composition as normalised percentages
- **Plot 4:** 52×52 heatmap (upper triangle = WT, lower triangle = MRM)
- **Plot 5:** Sankey transition diagram (WT → MRM interaction shifts)
- **Plot 6:** Phylum-pair interaction composition (scaled pie charts)
- **Plot 7:** Jaccard similarity vs interaction type (tertile bins)
- Helper functions (shared, not copied into each plot): `calcAlpha.m`, `classifyInteraction.m`, `pairInteractionType.m`, `interactionCategories.m`
- An extra **Obligate rescue** class marks pairs where a member that cannot grow alone grows in the pair.
- **Ambiguous (FVA):** the class is computed at the reported split and at both extreme splits of the biomass FVA range; if they differ, the pair is Ambiguous (implements "FVA at the optimum confirms the split is unique" in flowchart 4).
- **No coexistence / Low-growth rescue:** pairs that cannot coexist at the 0.001 floor are "Low-growth rescue" if both members still grow at 1e-6, else "No coexistence"; they get their own classes instead of being counted with pair growth 0. Technical failures (MRM not PASS, missing file, solver error) are "Failed" and left out.
- **Matched pairs:** each diet's plots count only the pairs classifiable in every arm (`matchedPairs.m`), so WT and MRM bars count the same pairs; N is printed and shown in the labels.
- The Unconstrained condition is a reference condition: it is computed but not plotted.

### 5. Validation and analysis
- `Validate_PreRun.m`: run before a full run; raises an error on failed diet mapping, bounds, csense, IEX, biomass-transfer, merge-preservation, status and COBRApy rescue checks (check 8 runs the rescue on every model/diet that cannot grow on the plain diet and writes `Validate_Rescue.csv`).
- `Analysis_MRM_Repertoire.m`: exchange/transport/internal reactions deleted per organism and diet (arms named `cut1` = strict, `ext` = eco, as everywhere else; blank = no MRM), and Jaccard similarity between diet-specific MRMs of the same organism. Uses the explicit model list in `pipelineModelNames.m`.

## Hypothesis
- Greater genome reduction leads to more inter-species interactions, as streamlined organisms depend more heavily on metabolic partners.
- Larger genomes allow organisms to remain metabolically self-sustaining, resulting in fewer pairwise interactions.
- Below a very small genome size, the potential for metabolic exchange—and thus interaction—may also decrease.
- Adjusting the growth-rate cutoff alters the minimal genome size, which in turn shifts pairwise interaction types.

## Execution
Run the scripts in order using MATLAB R2019b+ with the COBRA Toolbox and Gurobi:
1. `Validate_PreRun.m`
2. `Minimal_Reactomes.m`
3. `Pairwise_Community.m`
4. `Plot1.m` through `Plot7.m` and `Analysis_MRM_Repertoire.m` (require the outputs of steps 2–3)

Before the first run, set up COBRApy once (see **COBRApy set-up** below). `Minimal_Reactomes.m` checks it before it starts and stops with a clear message if Python, COBRApy, gurobipy or the Gurobi licence is not found.

Add the MinReact folder with `addpath` (not `genpath`): its `sparseLP` and `fastFVA` subfolders are old COBRA 2 copies that shadow COBRA Toolbox 3.

Files outside this folder:
- `MinReact/minReact.m`, `MinReact/pFBALocal.m`: replace the corresponding files in the RamanLab MinReact folder.
- `cobratoolbox_patch/fluxVariability.m`: **replaces** COBRA Toolbox's `src/analysis/FVA/fluxVariability.m` on purpose (stat-3 incumbents are used with a warning instead of aborting, `addCOBRAConstraints` restored, objective flux clipping). `fastFVA.m` is not part of this repository and is not called by the pipeline.

## COBRApy set-up (once)
In the Anaconda/Miniconda Prompt:
```
conda create -n cobrapy python=3.11 -y
conda activate cobrapy
pip install cobra==0.32.1 gurobipy==13.0.2 scipy
python cobrapy_minimal_supplement.py --selftest gurobi 13
```
The last line (run in the pipeline folder) must print `"selftest": "OK"`. It solves a problem larger than the size-limited licence bundled with pip, so it also confirms that gurobipy uses the full Gurobi licence (the same `gurobi.lic` as MATLAB; set `GRB_LICENSE_FILE` if it is not in a default location).

The scripts find Python in this order: `S.rescue.python` in `pipelineSettings.m` (empty = automatic), the environment variable `COBRAPY_PYTHON`, `%USERPROFILE%\miniconda3\envs\cobrapy\python.exe`, `%USERPROFILE%\anaconda3\envs\cobrapy\python.exe`, then `python` on the PATH. Keep `findMinimalSupplement.m` and `cobrapy_minimal_supplement.py` in the same folder as the pipeline scripts.

## Requirements (pinned versions)
- MATLAB R2019b
- Gurobi Optimizer 13.0.2 (build v13.0.2rc1, win64), MATLAB interface in `C:\gurobi1302\win64\matlab`
- COBRA Toolbox: opencobra/cobratoolbox commit `a02e4a0` (May 2026), with the local `fluxVariability.m` patch (stat 3 handling on the initial solve and per reaction, bound clipping) and the `initCobraToolbox.m` git-check bypass
- MinReact: RamanLab/MinReact commit `138dfb2`, with the modified `minReact.m` and `pFBALocal.m` from this repository
- Rescue only: Python 3.11 (conda env `cobrapy`), COBRApy 0.32.1, gurobipy 13.0.2 (must match the Gurobi major version used by MATLAB), scipy

## Author
**Avinash Chauhan**
GitHub: [@avinash-chauhan-oss](https://github.com/avinash-chauhan-oss)

## License
The scripts written for this project are under the MIT licence, see [LICENSE](LICENSE). Two parts are modified versions of other people's code and stay under their original licences:

- `cobratoolbox_patch/fluxVariability.m` is from the [COBRA Toolbox](https://github.com/opencobra/cobratoolbox).
- `MinReact/` is from [RamanLab/MinReact](https://github.com/RamanLab/MinReact) (Sambamoorthy and Raman, 2020).
