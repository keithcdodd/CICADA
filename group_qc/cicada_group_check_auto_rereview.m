function reason = cicada_group_check_auto_rereview(Q,reason)
% Conservative re-review gate: an Auto acceptance with no Manual generation.
% Never remove or overwrite a draft, an applied result, or partial products.
assert(height(Q)==1 && ismember(Q.review_status, ...
    ["reviewed_auto_accepted","auto_accepted"]) && ...
    strcmpi(Q.recorded_source,"Auto") && ...
    Q.manual_checker_state=="not_prepared" && ~Q.manual_artifacts_present, ...
    'Re-review currently requires a recorded Auto acceptance without Manual results.');
p=char(Q.task_directory);
assert(~isfile(fullfile(p,'ic_auto_selection','IC_manual_checker.csv')), ...
    'Manual checker appeared; re-review refused.');
for d={'ic_manual_selection','support_products/ic_manual'}
    path=fullfile(p,d{1});
    if isfolder(path)
        entries=dir(path); entries=entries(~ismember({entries.name},{'.','..'}));
        assert(isempty(entries),'Manual products or partial processing exist: %s',path);
    end
end
for d={'','cleaned','qc'}
    files=dir(fullfile(p,d{1},'*CICADA*manual*'));
    assert(isempty(files),'Existing Manual products; re-review refused.');
end
assert(~isfile(fullfile(p,'funcmask_CICADA_manual_signal_constrained.nii.gz')), ...
    'Existing Manual signal mask; re-review refused.');
if nargin<2, reason=''; return; end
reason=strip(string(reason));
assert(isscalar(reason) && ~ismissing(reason) && strlength(reason)>0 && ...
    strlength(reason)<=1024 && ~any(ismember(char(reason),[char(9),char(10),char(13)])) && ...
    ~contains(upper(reason),'PLACEHOLDER'), ...
    'Re-review requires a concise single-line rationale.');
reason=char(reason);
end
