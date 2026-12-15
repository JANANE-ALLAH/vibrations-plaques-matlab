function [om,V] = navier(a,b,S,mm,nn,theorie,ks)
% Pulsations d'une plaque rectangulaire en appui simple (solution de Navier).
% theorie : 'CPT' (Kirchhoff), 'FSDT' (Mindlin) ou 'TSDT' (Reddy).
% Inconnues : U, V, W, Phix, Phiy (CPT : U, V, W).
if nargin < 7, ks = 5/6; end
al = mm*pi/a; be = nn*pi/b; h = S.h;
Ex = [-al 0 ; 0 0];  %#ok<NASGU>
% déformations membranaires : eps = [u,x ; v,y ; u,y+v,x]
L = @(cu,cv) [-al*cu 0; 0 -be*cv; be*cu al*cv];
e0 = [L(1,1) zeros(3,3)];                       % eps0(U,V,W,Px,Py)
Kw = [al^2; be^2; -2*al*be];                    % courbures de w : -[w,xx..] 
Kp = [-al 0; 0 -be; be al];                     % courbures de Phi
switch upper(theorie)
  case 'CPT'
    e1 = [zeros(3,2) Kw zeros(3,2)];            % z
    T = {e0, e1}; pw = [0 1];
    g = [];
  case 'FSDT'
    e1 = [zeros(3,3) Kp];
    T = {e0, e1}; pw = [0 1];
    g = [0 0 al 1 0; 0 0 be 0 1];               % gamma = grad w + Phi
  case 'TSDT'
    c1 = 4/(3*h^2);
    e1 = [zeros(3,3) Kp];
    e3 = -c1*[zeros(3,2) -Kw Kp];               % -c1 (Phi,x + w,xx)
    T = {e0, e1, e3}; pw = [0 1 3];
    g = [0 0 al 1 0; 0 0 be 0 1];
end
K = zeros(5);
for i = 1:numel(T)
  for j = 1:numel(T)
    K = K + T{i}'*S.Q{pw(i)+pw(j)+1}*T{j};
  end
end
if strcmpi(theorie,'FSDT'), K = K + ks*S.G(1)*(g'*g); end
if strcmpi(theorie,'TSDT')
    b2 = 4/h^2;
    K = K + (S.G(1) - 2*b2*S.G(3) + b2^2*S.G(5))*(g'*g);
end
% cinématique : u = U*[...] + sum z^k (vecteur)
I = S.I; M = zeros(5);
U0 = [1 0 0 0 0]; V0 = [0 1 0 0 0]; W0 = [0 0 1 0 0];
Px = [0 0 0 1 0]; Py = [0 0 0 0 1];
dwx = [0 0 al 0 0]; dwy = [0 0 be 0 0];
switch upper(theorie)
  case 'CPT'
    U = {U0, -dwx}; Vv = {V0, -dwy}; p = [0 1]; idx = 1:3;
  case 'FSDT'
    U = {U0, Px};   Vv = {V0, Py};   p = [0 1]; idx = 1:5;
  case 'TSDT'
    c1 = 4/(3*h^2);
    U = {U0, Px, -c1*(Px+dwx)}; Vv = {V0, Py, -c1*(Py+dwy)}; p = [0 1 3]; idx = 1:5;
end
for i = 1:numel(p)
  for j = 1:numel(p)
    M = M + I(p(i)+p(j)+1)*(U{i}'*U{j} + Vv{i}'*Vv{j});
  end
end
M = M + I(1)*(W0'*W0);
K = K(idx,idx); M = M(idx,idx);
[V,D] = eig((K+K')/2,(M+M')/2);
[d,i] = sort(diag(D)); om = sqrt(d); V = V(:,i);
end
