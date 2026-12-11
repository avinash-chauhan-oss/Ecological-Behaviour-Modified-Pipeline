function writeColumnGuide(outFile)
% WRITECOLUMNGUIDE  Writes minReactModels_ColumnGuide.csv: what every column of
% minReactModels_Summary.csv and minReactModels_WideSummary.csv means.
% Called by Minimal_Reactomes.m next to the summary files (2026-12-11).
%
% Conventions used in both summary files (see readableSummary.m):
%   blank = not applicable / not computed; yes/no = flag; 0 = a real zero.

G = {
% Column, Meaning, Values / units, Blank means
'(all files)', 'Conventions', 'Blank = not applicable or not computed. yes/no = flag. 0 is always a real value.', ''
'Model', 'AGORA2 model (file name without .mat)', 'text', ''
'Diet', 'Condition', 'High_Fiber, Western, Unconstrained (all exchanges open except O2 and biomass uptake)', ''
'WTGrowth', 'Wild-type growth on the plain diet (no supplement)', '1/h; 0 = cannot grow on the plain diet (below 1e-6)', 'model or diet could not be loaded'
'SupplementedGrowth', 'Wild-type growth with the minimal supplement (COBRApy minimal_medium) added to the diet', '1/h', 'model was not rescued (grows on the plain diet, or rescue failed: see Status_cut1)'
'WasSupplemented', 'Was the model rescued with a minimal supplement before building the MRM?', 'yes / no', 'never blank'
'AddedNutrients', 'Supplement used to build the MRM', 'exchange:new lower bound, separated by ; (negative = uptake, mmol/gDW/h)', 'model was not rescued'
'WTRxns', 'Reactions in the wild-type model', 'count', 'model could not be loaded'
'MRM_cut1_Growth', 'Growth of the strict MRM (cut1: GrowthRateCutoff 1.0, only ATP maintenance protected)', '1/h', 'arm not run or no MRM found (see Status_cut1)'
'MRM_cut1_Rxns', 'Reactions in the strict MRM', 'count', 'arm not run or no MRM found'
'Status_cut1', 'Outcome of the strict arm', 'PASS; Supplemented_PASS (built on the supplemented diet); SuboptimalMRM (only a non-minimal reduced model grew; not used in pairs); Unreducible; MINREACT_EMPTY; MINREACT_FAILED: <error>; WT_Extinction (<reason>) = cannot grow and rescue failed; DIET_FAIL / LOAD_FAIL: <error>; NOT_RUN', 'never blank'
'MRM_ext_Growth', 'Growth of the eco MRM (ext: cutoff 1.0, every EX_ reaction and every reaction with a metabolite in [e] protected)', '1/h', 'arm not run or no MRM found (see Status_ext)'
'MRM_ext_Rxns', 'Reactions in the eco MRM', 'count', 'arm not run or no MRM found'
'Status_ext', 'Outcome of the eco arm', 'as Status_cut1, plus suffix _MISSING_PROTECTED if a protected reaction was lost', 'never blank'
'Ext_Protected_OK', 'Does the eco MRM keep every protected exchange/transport reaction?', 'yes / no', 'eco arm not run or no MRM'
'Ext_Missing_Protected_Count', 'Protected reactions missing from the eco MRM', 'count (0 = all kept)', 'eco arm not run or no MRM'
'MRM_cut05_Growth', 'Growth of the optional strict MRM at GrowthRateCutoff 0.5', '1/h', 'arm not run (RUN_CUT05 = false gives Status_cut05 = SKIPPED) or no MRM'
'MRM_cut05_Rxns', 'Reactions in the cut05 MRM', 'count', 'arm not run or no MRM'
'Status_cut05', 'Outcome of the cut05 arm', 'as Status_cut1, or SKIPPED', 'never blank'
'DietEntries', 'Distinct entries in the diet file', 'count', 'Unconstrained (no diet file) or diet not loaded'
'DietMapped', 'Diet entries that match an exchange of this model', 'count', 'Unconstrained or diet not loaded'
'DietMapRate', 'DietMapped / DietEntries', 'fraction 0-1', 'Unconstrained or diet not loaded'
'NGAM_Rxn', 'ATP maintenance reaction protected in the strict arms', 'reaction ID; NONE = model has none', 'model could not be loaded'
'WT_InternalRxns', 'Internal (non-exchange, non-transport) reactions in the wild type', 'count', 'model could not be loaded'
'MRM_cut1_InternalRxns', 'Internal reactions in the strict MRM', 'count', 'arm not run or no MRM'
'MRM_ext_InternalRxns', 'Internal reactions in the eco MRM', 'count', 'arm not run or no MRM'
'MRM_cut05_InternalRxns', 'Internal reactions in the cut05 MRM', 'count', 'arm not run or no MRM'
'Jmin_cut1_nAlt', 'Alternative minimal reactomes of minimum size found for the strict arm (pairs use the first)', 'count; 0 = MinReact found none', 'arm not run'
'Jmin_ext_nAlt', 'Same for the eco arm', 'count', 'arm not run'
'Jmin_cut05_nAlt', 'Same for the cut05 arm', 'count', 'arm not run'
'LooplessFallback_cut1', 'Did pFBALocal rerun a loopless FVA as plain FVA (loopless FVA infeasible) in the strict arm?', 'yes / no', 'arm not run'
'LooplessFallback_ext', 'Same for the eco arm (shares the strict arm classes)', 'yes / no', 'arm not run'
'LooplessFallback_cut05', 'Same for the cut05 arm', 'yes / no', 'arm not run'
'(Wide file) HF_ / WES_ / UNC_ prefix', 'minReactModels_WideSummary.csv has one row per model; each column is prefixed with the condition', 'HF = High_Fiber, WES = Western, UNC = Unconstrained', ''
'(Wide) <prefix>_WT_Growth', '= WTGrowth', '1/h', 'see WTGrowth'
'(Wide) <prefix>_Supp_Growth', '= SupplementedGrowth', '1/h', 'see SupplementedGrowth'
'(Wide) <prefix>_Was_Supp', '= WasSupplemented', 'yes / no', 'see WasSupplemented'
'(Wide) <prefix>_WT_Rxns', '= WTRxns', 'count', ''
'(Wide) <prefix>_MRM_cut1 / _Rxns_cut1 / _Status_cut1', '= MRM_cut1_Growth / MRM_cut1_Rxns / Status_cut1', '', 'see long columns'
'(Wide) <prefix>_MRM_ext / _Rxns_ext / _Status_ext', '= MRM_ext_Growth / MRM_ext_Rxns / Status_ext', '', 'see long columns'
'(Wide) <prefix>_Ext_Prot_OK', '= Ext_Protected_OK', 'yes / no', 'see Ext_Protected_OK'
'(Wide) <prefix>_DietMapRate', '= DietMapRate', 'fraction 0-1', 'see DietMapRate'
'(Wide) <prefix>_WT_IntRxns / _IntRxns_cut1 / _IntRxns_ext', '= WT_InternalRxns / MRM_cut1_InternalRxns / MRM_ext_InternalRxns', 'count', 'see long columns'
'(Wide) <prefix>_LooplessFallback_cut1 / _ext', '= LooplessFallback_cut1 / _ext', 'yes / no', 'see long columns'
'(Wide) <prefix>_MRM_cut05 ... _cut05', 'cut05 columns, only when RUN_CUT05 = true', '', 'see long columns'
};
T = cell2table(G, 'VariableNames', {'Column', 'Meaning', 'Values_or_units', 'Blank_means'});
writetable(T, outFile);
end
