function P = vk_modele(a,h,n,mat,cas,zeta)
% Plaque carrée de Mindlin (MITC4) en grandes flèches (von Karman).
S = sections(h,mat); [X,T] = maillage(a,a,n,n);
[~,~,gp] = elem_mindlin(X(T(1,:),:),S,5/6,'mitc');
ne = size(T,1); D = zeros(20,ne);
for e = 1:ne, D(:,e) = reshape((T(e,:)-1)*5 + (1:5)',[],1); end
[K,M] = assembler_plaque(X,T,S,'mindlin');
lib = appuis(X,a,a,5,cas);
% vecteur de charge : pression unité sur w
F = zeros(size(K,1),1);
for e = 1:ne
  for g = 1:4, F(D(3:5:end,e)) = F(D(3:5:end,e)) + gp(g).w*gp(g).N'; end
end
pos = zeros(size(K,1),1); pos(lib) = 1:numel(lib);
P.S = S; P.gp = gp; P.D = D; P.lib = lib; P.n = size(K,1);
P.K = K(lib,lib); P.M = M(lib,lib); P.F = F(lib);
P.As = 5/6*S.G(1)*eye(2);
[~,c] = min(vecnorm(X - a/2,2,2)); P.wc = pos(5*(c-1)+3);
[om,~] = modes(K,M,lib,2); P.om = om;
if zeta > 0      % amortissement de Rayleigh calé sur les deux premières pulsations
  ab = [1/(2*om(1)) om(1)/2; 1/(2*om(2)) om(2)/2]\[zeta; zeta];
  P.C = ab(1)*P.M + ab(2)*P.K;
else
  P.C = 0*P.M;
end
end
