function F = mhb_projeter(P,B,fe)
% Assemblage des forces élémentaires (28 x ne*nt) puis projection harmonique.
ne = size(P.D,2);
idx = repmat(P.D,1,1,B.nt) + reshape((0:B.nt-1)*P.n,1,1,[]);
W = reshape(accumarray(idx(:),reshape(fe,[],1),[P.n*B.nt 1]),P.n,B.nt);
F = reshape(W(P.lib,:)*B.Pr.',[],1);
end
