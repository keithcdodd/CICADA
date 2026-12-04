function [U, map, counts]=cicada_task_filter_unique_designs(A)
% Exact equality, not approximate matching of slice timing or event names.
% Distinct acquisitions remain in the coverage manifest. This only reduces
% repeated mathematical evaluations; identical scans have full multiplicity.
assert(isstruct(A) && ~isempty(A));
U=A([]); map=zeros(numel(A),1);
for i=1:numel(A)
    hit=0;
    for j=1:numel(U)
        if isequal(A(i).TR,U(j).TR) && isequaln(A(i).Models,U(j).Models)
            hit=j; break
        end
    end
    if hit==0, U(end+1)=A(i); hit=numel(U); end %#ok<AGROW>
    map(i)=hit;
end
counts=accumarray(map,1,[numel(U) 1]);
assert(sum(counts)==numel(A));
end
