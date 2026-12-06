function args = cicada_group_refresh_producer_args(args)
% Current Group invocation for an incremental QC-only refresh.
% First 24 positions retain the frozen parent recipe and sampling count.
% Disable path relocation and advisor assessment for this changed subset.
assert(iscell(args) && isvector(args) && numel(args)==24, ...
    'Expected the 24 base Group QC refresh arguments.');
args=reshape(args,1,[]);
assert(isequal(args{20},false) && isequal(args{21},true), ...
    'Refresh requires QC-only processing and per-scan checkpoints.');
args=[args,{false,'off',struct()}];
end
