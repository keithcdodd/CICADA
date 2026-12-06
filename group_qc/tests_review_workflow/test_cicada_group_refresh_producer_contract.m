function test_cicada_group_refresh_producer_contract
% No imaging or Group processing. Exercise the exact argument builder used
% by the changed-scan refresh, including the current producer signature.
assert(nargin('cicada_group_qc')>=27,'Install current Group producer.');
a={'root','out','foodpics_run-01','subset','_auto_',0,0,[0 .18],3, ...
    false,{'113'},{'01'},{'0'},{'1'},'8p',{'events.tsv'},table(), ...
    'matched','bids',false,true,'','reference-cache',121};
b=cicada_group_refresh_producer_args(a);
assert(numel(b)==27 && isequaln(b(1:24),a));
assert(isequal(b{25},false) && strcmp(b{26},'off') && ...
    isstruct(b{27}) && isempty(fieldnames(b{27})));
for k=[20 21]
    bad=a;bad{k}=~bad{k}; failed=false;
    try, cicada_group_refresh_producer_args(bad); catch, failed=true;end
    assert(failed,'Invalid Group processing mode accepted.');
end
fprintf('PASS: current Group producer, frozen task recipe, QC-only refresh and no subset advisor.\n');
end
