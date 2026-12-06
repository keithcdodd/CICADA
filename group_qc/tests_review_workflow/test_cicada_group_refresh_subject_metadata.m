function test_cicada_group_refresh_subject_metadata
% Test exact typed metadata reuse, subset ordering and legacy behavior.
M=table({'101';'113';'146'},[33.123456789;NaN;40], ...
    ["Female";"Male";missing],{'5 mg';7;''}, ...
    'VariableNames',{'subject','clinical_age','clinical_sex','clinical_dose'});
O=struct('SubjectLevelDataTable',M);
S=cicada_group_refresh_subject_metadata(O,{'146';'101';'146'});
assert(isequaln(S,M([3 1],:)));
assert(isempty(cicada_group_refresh_subject_metadata(struct(),{'101'})));
assert(isempty(cicada_group_refresh_subject_metadata( ...
    struct('SubjectLevelDataTable',table()),{'101'})));
failed=false;
try, cicada_group_refresh_subject_metadata(O,{'999'}); catch, failed=true; end
assert(failed,'Missing metadata accepted.');
O.SubjectLevelDataTable=[M;M(1,:)]; failed=false;
try, cicada_group_refresh_subject_metadata(O,{'101'}); catch, failed=true; end
assert(failed,'Duplicate metadata accepted.');
fprintf('PASS: frozen typed subject metadata, changed-scan subset and legacy behavior.\n');
end
