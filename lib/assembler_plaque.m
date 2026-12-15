function [K,M] = assembler_plaque(X,T,S,type,varargin)
% type : 'mindlin' (5 ddl) ou 'tsdt' (7 ddl). Maillage régulier.
ne = size(T,1);
if strcmp(type,'tsdt'), nd = 7; [Ke,Me] = elem_tsdt(X(T(1,:),:),S);
else, nd = 5; [Ke,Me] = elem_mindlin(X(T(1,:),:),S,varargin{:}); end
m = 4*nd; I = zeros(m*m,ne); J = I;
for e = 1:ne
  d = reshape((T(e,:)-1)*nd + (1:nd)',[],1);
  I(:,e) = repmat(d,m,1); J(:,e) = kron(d,ones(m,1));
end
n = size(X,1)*nd;
K = sparse(I(:),J(:),repmat(Ke(:),ne,1),n,n);
M = sparse(I(:),J(:),repmat(Me(:),ne,1),n,n);
K = (K+K')/2; M = (M+M')/2;
end
