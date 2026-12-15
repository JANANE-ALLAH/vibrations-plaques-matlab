function [om,Phi] = modes(K,M,libres,nm)
% nm premières pulsations et modes normés à la masse.
Kl = K(libres,libres); Ml = M(libres,libres);
if numel(libres) <= 1500
  [V,D] = eig(full(Kl),full(Ml));
else
  [V,D] = eigs(Kl,Ml,nm,'smallestabs');
end
[d,i] = sort(real(diag(D))); i = i(1:nm); d = d(1:nm);
om = sqrt(d); Phi = zeros(size(K,1),nm);
for k = 1:nm
  v = V(:,i(k)); v = v/sqrt(v'*Ml*v); Phi(libres,k) = v;
end
end
