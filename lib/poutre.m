function [K,M] = poutre(L,EI,rA,ne,masse)
% Poutre d'Euler-Bernoulli (2 ddl/noeud : v, rotation).
% masse : 'coherente' (défaut) ou 'concentree'.
if nargin < 5, masse = 'coherente'; end
l = L/ne;
ke = EI/l^3*[12 6*l -12 6*l; 6*l 4*l^2 -6*l 2*l^2; -12 -6*l 12 -6*l; 6*l 2*l^2 -6*l 4*l^2];
if strcmp(masse,'coherente')
  me = rA*l/420*[156 22*l 54 -13*l; 22*l 4*l^2 13*l -3*l^2; 54 13*l 156 -22*l; -13*l -3*l^2 -22*l 4*l^2];
else
  me = rA*l/2*diag([1 l^2/12 1 l^2/12]);
end
K = zeros(2*ne+2); M = K;
for e = 1:ne
  d = 2*e-1:2*e+2; K(d,d) = K(d,d)+ke; M(d,d) = M(d,d)+me;
end
end
