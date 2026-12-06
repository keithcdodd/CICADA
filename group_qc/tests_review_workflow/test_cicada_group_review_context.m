function test_cicada_group_review_context()
% Verify exact legacy/compact equivalence and cache invalidation.
base=tempname; mkdir(base);
cleanup=onCleanup(@()rmdir(base,'s')); %#ok<NASGU>
clear cicada_group_load_review_context
path=fullfile(base,'group_qc.mat');
Group_QC.final_qc_table=table({'136';'160'},{'01';'01'},{'rest';'rest'}, ...
    logical([0;1]),logical([1;0]),'VariableNames', ...
    {'subject','session','task','cicada_outliers','image_keep'});
Group_QC.low_boldfreq_highfreq_ratio=logical([0;1]);
Group_QC.Provenance.Runs=struct('Subject',{'136','160'}, ...
    'Session',{'01','01'},'Task',{'rest','rest'}, ...
    'ICSelectionFile',{'a.csv','b.csv'},'UnusedField',{1,2});
Group_QC.UnusedLargeArray=zeros(100,100);
save(path,'Group_QC');
[A,src]=cicada_group_load_review_context(path); assert(src=="legacy");
[B,src,h]=cicada_group_load_review_context(path); assert(src=="memory" && isequaln(A,B));
[F,src,hFast]=cicada_group_load_review_context(path,false);
assert(src=="memory_unverified" && isequaln(B,F) && strcmp(h,hFast));
assert(isequaln(A.final_qc_table,Group_QC.final_qc_table));
assert(isequal(A.low_boldfreq_highfreq_ratio,logical([0;1])));
assert(~isfield(A,'UnusedLargeArray') && ~isfield(A.Provenance.Runs,'UnusedField'));
Group_Review_Context=cicada_group_make_review_context(Group_QC);
save(path,'Group_QC','Group_Review_Context','-v7.3');
[C,src]=cicada_group_load_review_context(path); assert(src=="compact" && isequaln(A,C));
Group_QC.final_qc_table.cicada_outliers=logical([1;0]);
Group_QC.final_qc_table.image_keep=logical([0;1]);
Group_QC.low_boldfreq_highfreq_ratio=logical([1;0]);
Group_QC.Provenance.Runs(1).ICSelectionFile='changed.csv';
Group_Review_Context=cicada_group_make_review_context(Group_QC);
save(path,'Group_QC','Group_Review_Context','-v7.3');
[D,src,hNew]=cicada_group_load_review_context(path); assert(src=="compact" && ~strcmp(h,hNew));
assert(~isequaln(C,D) && strcmp(D.Provenance.Runs(1).ICSelectionFile,'changed.csv'));
assert(isequal(D.low_boldfreq_highfreq_ratio,logical([1;0])));
% A replacement legacy file must invalidate a cached compact result too.
save(path,'Group_QC');
[E,src]=cicada_group_load_review_context(path); assert(src=="legacy" && isequaln(D,E));
clear cicada_group_load_review_context
fprintf('PASS: compact/legacy review context, exact flags and provenance, content-keyed invalidation.\n');
end
