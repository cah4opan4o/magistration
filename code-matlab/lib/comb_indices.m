function idx = comb_indices(N,count)
%COMB_INDICES Равномерная периодическая сетка пилотов.
validateattributes(count,{'numeric'},{'integer','scalar','positive','<=',N});
assert(mod(N,count)==0,'Число пилотов должно делить N без остатка.');
idx = 1:(N/count):N;
end
