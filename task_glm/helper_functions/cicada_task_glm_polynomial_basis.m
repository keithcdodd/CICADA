function [P,names] = cicada_task_glm_polynomial_basis(N,degree)
% Centered polynomial nuisance basis, intercept supplied by caller.
% Preserve degree-1/2 column values and names for backward compatibility.
validateattributes(N,{'numeric'},{'real','finite','scalar','integer','positive'});
validateattributes(degree,{'numeric'},{'real','finite','scalar','integer','>=',0,'<=',5});
assert(N>degree+1,'Insufficient samples for polynomial drift model');
t=linspace(-1,1,N)';
P=zeros(N,degree); names=cell(1,degree);
labels={'linear_drift','quadratic_drift','cubic_drift','quartic_drift','quintic_drift'};
for k=1:degree
    if k==1, P(:,k)=t; else, P(:,k)=t.^k-mean(t.^k); end
    names{k}=labels{k};
end
end
