"""Minimal-supplement rescue with COBRApy's minimal_medium (called from MATLAB).

Used by findMinimalSupplement.m (Minimal_Reactomes.m and Validate_PreRun.m).
MATLAB R2019b can only load Python 2.7/3.6/3.7 in-process (pyenv), while current
COBRApy (0.32) and gurobipy 13 need Python >= 3.10, so MATLAB runs this script as
a separate process and exchanges data through a .mat file (input) and a .json
file (output).

Usage
    python cobrapy_minimal_supplement.py INPUT.mat OUTPUT.json
    python cobrapy_minimal_supplement.py --selftest [gurobi|glpk|highs] [expected_gurobi_major]

What it does (same rescue rules as before, now with cobra.medium.minimal_medium)
    1. Builds a cobra.Model from the diet-applied MATLAB model (S, lb, ub, c,
       rxns, mets). Reaction and metabolite IDs are kept exactly as in MATLAB,
       e.g. EX_glc_D(e) and glc_D[e]; the compartment is read from the [x] suffix.
    2. Diet uptake is free: each diet exchange gets a separate "diet supply"
       reaction (annotated as a sink, so minimal_medium does not count it) that can
       supply up to the diet amount. The exchange itself can take up extra
       (supplement) only for candidate exchanges, and every exchange that carries
       extra uptake is counted by minimal_medium. So minimal_medium returns the
       fewest nutrients needed BEYOND the diet.
    3. Oxygen and the biomass exchange are never candidates (their uptake stays 0);
       biomass secretion stays open.
    4. Target growth = min(minGrowth, 0.95 * max growth with every candidate open).
    5. First try without drug compounds (metabolites of an AGORA2 'Drug metabolism'
       reaction); only if that is infeasible, try again with them allowed.
    6. Checks the result on the original model (diet + supplement, no helper
       reactions) and returns the new lower bounds.
"""

import json
import sys
import time
import traceback

VIABILITY_TOL = 1e-6


def _cellstr(x):
    """scipy.io.loadmat cell array of strings -> list of str."""
    import numpy as np
    out = []
    for v in np.asarray(x, dtype=object).ravel():
        if isinstance(v, np.ndarray):
            v = v.ravel()
            v = str(v[0]) if v.size else ""
        out.append(str(v).strip())
    return out


def _scalar(d, key, default):
    if key not in d:
        return default
    import numpy as np
    v = np.asarray(d[key]).ravel()
    if v.size == 0:
        return default
    v = v[0]
    if isinstance(v, np.ndarray):
        v = v.ravel()[0]
    return v.item() if hasattr(v, "item") else v


def _string(d, key, default):
    if key not in d:
        return default
    s = _cellstr(d[key])
    return s[0] if s and s[0] else default


def _bool_vec(d, key, n):
    import numpy as np
    v = np.asarray(d[key]).ravel().astype(bool)
    if v.size != n:
        raise ValueError(f"{key} has {v.size} entries, expected {n}")
    return v


def build_model(S, lb, ub, c, rxns, mets):
    import re
    import cobra
    model = cobra.Model("rescue")
    met_objs = []
    for m in mets:
        mm = re.search(r"\[([^\]]+)\]$", m) or re.search(r"\(([^\)]+)\)$", m)
        met_objs.append(cobra.Metabolite(m, compartment=mm.group(1) if mm else "c"))
    model.add_metabolites(met_objs)
    S = S.tocsc()
    rxn_objs = []
    for j, rid in enumerate(rxns):
        r = cobra.Reaction(rid)
        col = S.getcol(j)
        r.add_metabolites({met_objs[i]: float(v) for i, v in zip(col.indices, col.data)})
        rxn_objs.append(r)
    model.add_reactions(rxn_objs)
    for j, r in enumerate(model.reactions):
        r.bounds = (float(lb[j]), float(ub[j]))
    obj = {model.reactions[j]: float(c[j]) for j in range(len(rxns)) if c[j] != 0}
    if not obj:
        raise ValueError("model.c is all zero (no biomass objective)")
    model.objective = obj
    model.objective_direction = "max"
    return model


def uptake_metabolite(rxn):
    """Single metabolite of an exchange written as 'met <=>' (uptake = negative flux)."""
    mets = list(rxn.metabolites.items())
    if len(mets) != 1 or mets[0][1] >= 0:
        raise ValueError(f"{rxn.id} is not a single-metabolite exchange 'met <=>'")
    return mets[0][0], -mets[0][1]


def run_rescue(inp):
    import numpy as np
    import cobra
    from cobra.medium import minimal_medium, find_boundary_types
    from cobra.medium.annotations import sbo_terms

    t0 = time.time()
    rxns = _cellstr(inp["rxns"])
    mets = _cellstr(inp["mets"])
    n = len(rxns)
    lb = np.asarray(inp["lb"], dtype=float).ravel()
    ub = np.asarray(inp["ub"], dtype=float).ravel()
    c = np.asarray(inp["c"], dtype=float).ravel()
    is_ex = _bool_vec(inp, "isEx", n)
    cand = _bool_vec(inp, "cand", n)
    drug = _bool_vec(inp, "drug", n)
    min_growth = float(_scalar(inp, "minGrowth", 0.01))
    time_limit = float(_scalar(inp, "timeLimit", 300))
    tol = float(_scalar(inp, "tol", 1e-9))
    solver = _string(inp, "solver", "gurobi")

    res = {"status": "ERROR", "message": "", "addedRxns": [], "addedLbs": [],
           "extraUptake": [], "usedDrugs": False, "targetGrowth": None,
           "maxGrowth": None, "checkGrowth": None, "solver": solver,
           "cobraVersion": cobra.__version__, "seconds": None}

    model = build_model(inp["S"], lb, ub, c, rxns, mets)
    model.solver = solver
    model.tolerance = tol
    model.solver.configuration.timeout = int(round(time_limit))

    # Exchanges as COBRApy sees them (boundary reactions in the external compartment)
    cobra_ex = {r.id for r in find_boundary_types(model, "exchange")}
    ex_ids = [rxns[j] for j in range(n) if is_ex[j]]
    cand_ids = [rxns[j] for j in range(n) if cand[j]]
    not_seen = [r for r in cand_ids if r not in cobra_ex]
    if not_seen:
        # COBRApy would not count these in minimal_medium, so they would be free.
        # Keep them closed beyond the diet and say so.
        print(f"[cobrapy] {len(not_seen)} candidate EX_ reactions are not exchanges for "
              f"COBRApy and are not offered: {', '.join(not_seen[:5])}", flush=True)
    cand_ids = [r for r in cand_ids if r in cobra_ex]
    drug_ids = {rxns[j] for j in range(n) if drug[j]}
    plain_lb = {rxns[j]: lb[j] for j in range(n)}
    if not cand_ids:
        res["status"] = "NO_CANDIDATES"
        res["message"] = "No candidate exchanges to supplement"
        return res

    def setup(open_val, allow_drugs):
        """Diet supply via sink reactions, exchanges take up only extra (candidates)."""
        sinks = []
        for rid in ex_ids:
            r = model.reactions.get_by_id(rid)
            if plain_lb[rid] < 0:
                met, coef = uptake_metabolite(r)
                s = cobra.Reaction("DIETSUPPLY__" + rid)
                s.add_metabolites({met: coef})
                s.bounds = (0.0, -plain_lb[rid])
                s.annotation["sbo"] = sbo_terms["sink"]
                sinks.append(s)
            r.lower_bound = 0.0
        model.add_reactions(sinks)
        for rid in cand_ids:
            if allow_drugs or rid not in drug_ids:
                model.reactions.get_by_id(rid).lower_bound = -open_val

    # Step 1: maximum growth with every candidate open (10, then 1000), drugs included
    max_g, open_used = None, None
    for open_val in (10.0, 1000.0):
        with model:
            setup(open_val, True)
            g = model.slim_optimize(error_value=None)
        if g is not None and g >= VIABILITY_TOL:
            max_g, open_used = g, open_val
            break
    if max_g is None:
        res["status"] = "INFEASIBLE_OPEN"
        res["message"] = "Infeasible anaerobically even with all non-O2 exchanges open"
        return res
    target = min(min_growth, 0.95 * max_g)
    res["maxGrowth"], res["targetGrowth"] = max_g, target

    # Step 2: COBRApy minimal_medium (MILP, fewest components), drugs only if needed.
    # minimal_medium returns None when the MILP is infeasible, hits the time limit,
    # or when its re-solve differs numerically from the first solve; in that last
    # case one retry with a looser tolerance (1e-7) usually works.
    medium = None
    for allow_drugs in (False, True):
        if allow_drugs and not (drug_ids & set(cand_ids)):
            break
        for try_tol in (tol, max(tol, 1e-7)):
            model.tolerance = try_tol
            with model:
                setup(open_used, allow_drugs)
                medium = minimal_medium(model, min_objective_value=target,
                                        minimize_components=True, open_exchanges=False)
            if medium is not None or try_tol == max(tol, 1e-7):
                break
        res["tolUsed"] = try_tol
        if medium is not None and len(medium) > 0:
            res["usedDrugs"] = allow_drugs
            break
    model.tolerance = tol
    if medium is None:
        res["status"] = "NO_SUPPLEMENT_FOUND"
        res["message"] = ("minimal_medium found no supplement (infeasible, time limit, "
                          "or numerical trouble; see the Python log above)")
        return res
    if len(medium) == 0:
        res["status"] = "NO_SUPPLEMENT_NEEDED"
        res["message"] = "minimal_medium needs nothing beyond the diet (plain-diet growth is above the target)"
        return res

    # Only candidate exchanges can carry extra uptake; anything else would be a bug
    extra = {rid: float(v) for rid, v in medium.items() if v > res["tolUsed"]}
    bad = [rid for rid in extra if rid not in cand_ids]
    if bad:
        raise RuntimeError("minimal_medium used non-candidate exchanges: " + ", ".join(bad))

    added, new_lbs, extras = [], [], []
    for rid in sorted(extra, key=rxns.index):
        total = -plain_lb[rid] + extra[rid]            # diet + extra uptake
        new_lb = min(plain_lb[rid], -max(1.10 * total, 0.1))
        added.append(rid)
        new_lbs.append(new_lb)
        extras.append(extra[rid])

    # Step 3: check on the original model (diet + supplement, no helper reactions)
    with model:
        for rid, nl in zip(added, new_lbs):
            model.reactions.get_by_id(rid).lower_bound = nl
        g = model.slim_optimize(error_value=None)
    res["checkGrowth"] = g
    res["addedRxns"], res["addedLbs"], res["extraUptake"] = added, new_lbs, extras
    if g is None or g < VIABILITY_TOL:
        res["status"] = "CHECK_FAILED"
        res["message"] = "Model does not grow with the supplement applied"
        return res
    res["status"] = "OK"
    res["seconds"] = round(time.time() - t0, 1)
    return res


def selftest(solver="gurobi", expected_major=None):
    """Print versions and solve a MILP too large for the size-limited pip licence."""
    import platform
    import cobra
    import optlang
    info = {"python": platform.python_version(), "executable": sys.executable,
            "cobra": cobra.__version__, "optlang": optlang.__version__,
            "solver": solver}
    if solver == "gurobi":
        import gurobipy as gp
        ver = gp.gurobi.version()
        info["gurobipy"] = ".".join(str(v) for v in ver)
        if expected_major is not None and ver[0] != int(expected_major):
            raise RuntimeError(f"gurobipy {info['gurobipy']} does not match Gurobi {expected_major}.x used by MATLAB")
    # 2,500 reactions in a chain + binaries: more than the 2,000-variable pip licence allows
    m = cobra.Model("selftest")
    a = [cobra.Metabolite(f"m{i}[c]", compartment="c") for i in range(2501)]
    ex = cobra.Reaction("EX_m0(e)")
    e = cobra.Metabolite("m0[e]", compartment="e")
    ex.add_metabolites({e: -1})
    ex.bounds = (-1000, 1000)
    tr = cobra.Reaction("T_m0")
    tr.add_metabolites({e: -1, a[0]: 1})
    rx = []
    for i in range(2500):
        r = cobra.Reaction(f"R{i}")
        r.add_metabolites({a[i]: -1, a[i + 1]: 1})
        rx.append(r)
    bio = cobra.Reaction("BIOMASS")
    bio.add_metabolites({a[-1]: -1})
    m.add_reactions([ex, tr] + rx + [bio])
    m.objective = "BIOMASS"
    m.solver = solver
    med = __import__("cobra.medium", fromlist=["minimal_medium"]).minimal_medium(
        m, 0.5, minimize_components=True)
    if med is None or list(med.index) != ["EX_m0(e)"]:
        raise RuntimeError(f"self-test MILP gave {med}")
    info["selftest"] = "OK"
    print(json.dumps(info))


def main(argv):
    if len(argv) >= 2 and argv[1] == "--selftest":
        selftest(argv[2] if len(argv) > 2 else "gurobi", argv[3] if len(argv) > 3 else None)
        return 0
    if len(argv) != 3:
        print(__doc__)
        return 2
    in_path, out_path = argv[1], argv[2]
    try:
        import warnings
        import scipy.io
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            inp = scipy.io.loadmat(in_path)
        res = run_rescue(inp)
    except Exception as exc:  # report every failure back to MATLAB
        traceback.print_exc()
        res = {"status": "ERROR", "message": f"{type(exc).__name__}: {exc}",
               "addedRxns": [], "addedLbs": [], "extraUptake": []}
    with open(out_path, "w") as fh:
        json.dump(res, fh)
    print(f"[cobrapy] {res['status']}: {len(res['addedRxns'])} nutrient(s) "
          f"{';'.join(res['addedRxns'])} {res.get('message', '')}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
