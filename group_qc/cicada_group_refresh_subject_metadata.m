function M = cicada_group_refresh_subject_metadata(Old,sub)
% Return exact frozen subject metadata for the changed scans. No new
% spreadsheet import or type inference during a QC refresh.
M=table();
if ~isfield(Old,'SubjectLevelDataTable'), return; end % legacy no-metadata runs
S=Old.SubjectLevelDataTable;
assert(istable(S),'Invalid frozen subject metadata.');
if isempty(S), return; end
assert(ismember('subject',S.Properties.VariableNames), ...
    'Frozen subject metadata lacks subject key.');
keys=string(S.subject);
assert(all(~ismissing(keys) & strlength(keys)>0) && ...
    numel(unique(keys))==height(S),'Invalid or duplicate frozen subject keys.');
requested=unique(string(sub(:)),'stable');
[found,loc]=ismember(requested,keys);
assert(all(found),'Missing frozen metadata for changed subject(s).');
M=S(loc,:);
end
