function C = cicada_group_make_review_context(Q)
% Compact, typed projection of the saved QC result. No images or writes.
% Preserve both table and separately stored exact flags for legacy checks.
assert(isstruct(Q) && isscalar(Q) && isfield(Q,'final_qc_table') && ...
    istable(Q.final_qc_table),'Invalid Group QC table.');
C=struct('SchemaVersion',1,'final_qc_table',Q.final_qc_table);
fields={'high_retained_motion','low_gm_jaccard', ...
    'low_GM_NotGM_mean_var_prop','low_power_overlap', ...
    'low_boldfreq_highfreq_ratio','low_ics_labeled_signal', ...
    'improvement_screen_failed'};
for i=1:numel(fields)
    f=fields{i};
    if isfield(Q,f), C.(f)=Q.(f); end
end
if isfield(Q,'Provenance') && isfield(Q.Provenance,'Runs')
    P=Q.Provenance.Runs;
    keep={'Subject','Session','Task','ICSelectionFile'};
    C.Provenance=struct('Runs',rmfield(P,setdiff(fieldnames(P),keep)));
end
end
