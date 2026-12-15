function P = tsdt_vk(a,h,n,mat,zeta,cas)
% Plaque carrée TSDT (Reddy), FGM poreuse, grandes flèches (von Karman).
% Maillage n x n d'éléments à 4 noeuds et 7 ddl : u v w wx wy px py.
if nargin < 6, cas = 'SSSS'; end
S = sections(h,mat); [X,T] = maillage(a,a,n,n); ne = size(T,1);
[K,M] = assembler_plaque(X,T,S,'tsdt'); lib = appuis(X,a,a,7,cas);
D = zeros(28,ne);
for e = 1:ne, D(:,e) = reshape((T(e,:)-1)*7 + (1:7)',[],1); end
% déformations généralisées [e0;e1;e3] = L*ue, pentes [w,x;w,y] = G*ue
be = a/n; xn = [-1 1 1 -1]*be/2; yn = [-1 -1 1 1]*be/2; c1 = 4/(3*h^2);
C = zeros(12);
for i = 1:4, C(3*i-2:3*i,:) = mono(xn(i),yn(i)); end
Ci = inv(C);
[g2,w2] = gauss(2); k = 0;      % membrane non linéaire : 2x2 (évite le verrouillage)
for i = 1:2
  for j = 1:2
    x = g2(i)*be/2; y = g2(j)*be/2; sx = sign(xn); sy = sign(yn);
    N = (1+g2(i)*sx).*(1+g2(j)*sy)/4;
    Nx = sx.*(1+g2(j)*sy)/4*2/be; Ny = sy.*(1+g2(i)*sx)/4*2/be;
    m = mono(x,y); [~,d1,d2] = mono(x,y);
    Hx = m(2,:)*Ci; Hy = m(3,:)*Ci; H2 = [d1;d2]*Ci;
    L = zeros(9,28); G = zeros(2,28);
    for q = 1:4
      c = 7*(q-1); iu = c+(1:2); iw = c+(3:5); ip = c+(6:7); j3 = 3*q-2:3*q;
      Bm = [Nx(q) 0; 0 Ny(q); Ny(q) Nx(q)];
      L(1:3,iu) = Bm; L(4:6,ip) = Bm; L(7:9,ip) = -c1*Bm;
      L(7:9,iw) = -c1*H2(:,j3);
      G(:,iw) = [Hx(j3); Hy(j3)];
    end
    k = k+1; P.gp(k).L = L; P.gp(k).G = G; P.gp(k).w = w2(i)*w2(j)*be^2/4;
  end
end
Q = S.Q; P.Dm = [Q{1} Q{2} Q{4}; Q{2} Q{3} Q{5}; Q{4} Q{5} Q{7}];
% charge : pression unité sur w
[g4,w4] = gauss(4); fe = zeros(28,1);
for i = 1:4
  for j = 1:4
    m = mono(g4(i)*be/2,g4(j)*be/2); Hw = m(1,:)*Ci;
    for q = 1:4, fe(7*(q-1)+(3:5)) = fe(7*(q-1)+(3:5)) + w4(i)*w4(j)*be^2/4*Hw(3*q-2:3*q)'; end
  end
end
F = accumarray(D(:),repmat(fe,ne,1),[size(K,1) 1]);
P.Kc = K; P.Mc = M; P.D = D; P.lib = lib; P.n = size(K,1); P.K = K(lib,lib); P.M = M(lib,lib); P.F = F(lib);
pos = zeros(P.n,1); pos(lib) = 1:numel(lib);
[~,c] = min(vecnorm(X - a/2,2,2)); P.wc = pos(7*(c-1)+3); P.h = h;
om = modes(K,M,lib,3); P.om = om;
ab = [1/(2*om(1)) om(1)/2; 1/(2*om(2)) om(2)/2]\[zeta; zeta];
P.C = ab(1)*P.M + ab(2)*P.K; P.ab = ab; P.n1 = size(P.K,1);
end
function [p,d1,d2] = mono(x,y)
% lignes de p : polynôme ACM, d/dx, d/dy ; d1 = [dxx ; dyy], d2 = 2 dxy
p = [1 x y x^2 x*y y^2 x^3 x^2*y x*y^2 y^3 x^3*y x*y^3;
     0 1 0 2*x y 0 3*x^2 2*x*y y^2 0 3*x^2*y y^3;
     0 0 1 0 x 2*y 0 x^2 2*x*y 3*y^2 x^3 3*x*y^2];
if nargout > 1
  d1 = [0 0 0 2 0 0 6*x 2*y 0 0 6*x*y 0; 0 0 0 0 0 2 0 0 2*x 6*y 0 6*x*y];
  d2 = 2*[0 0 0 0 1 0 0 2*x 2*y 0 3*x^2 3*y^2];
end
end
