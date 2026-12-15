function [Ke,Me,gp] = elem_mindlin(xy,S,ks,schema)
% Plaque de Mindlin FGM à 4 noeuds, 5 ddl/noeud [u v w px py] (rectangle).
% schema : 'complet' (2x2 partout), 'reduit' (cisaillement 1 point), 'mitc'
if nargin < 3, ks = 5/6; end
if nargin < 4, schema = 'mitc'; end
a = xy(2,1)-xy(1,1); b = xy(4,2)-xy(1,2);
xn = [-1 1 1 -1]; yn = [-1 -1 1 1];
A = S.Q{1}; B = S.Q{2}; D = S.Q{3}; As = ks*S.G(1)*eye(2);
I0 = S.I(1); I1 = S.I(2); I2 = S.I(3);
Ke = zeros(20); Me = zeros(20); J = a*b/4;
g = [-1 1]/sqrt(3); k = 0;
gp = struct('Bm',{},'Bb',{},'G',{},'Bs',{},'w',{});
for xi = g
 for et = g
  N  = (1+xi*xn).*(1+et*yn)/4;
  Nx = xn.*(1+et*yn)/4*2/a;  Ny = yn.*(1+xi*xn)/4*2/b;
  Bm = zeros(3,20); Bb = Bm; G = zeros(2,20); Nm = zeros(3,20); Nr = zeros(2,20);
  for i = 1:4
    c = 5*(i-1);
    Bm(:,c+(1:2)) = [Nx(i) 0; 0 Ny(i); Ny(i) Nx(i)];
    Bb(:,c+(4:5)) = [Nx(i) 0; 0 Ny(i); Ny(i) Nx(i)];
    G(:,c+3) = [Nx(i); Ny(i)];
    Nm(:,c+(1:3)) = N(i)*eye(3);
    Nr(:,c+(4:5)) = N(i)*eye(2);
  end
  switch schema
    case 'complet', Bs = cisaillement(xi,et,a,b,xn,yn);
    case 'reduit',  Bs = cisaillement(0,0,a,b,xn,yn);
    case 'mitc'                      % Bathe et Dvorkin : points de rattachement
      P1 = cisaillement(0,1,a,b,xn,yn); P2 = cisaillement(0,-1,a,b,xn,yn);
      Q1 = cisaillement(1,0,a,b,xn,yn); Q2 = cisaillement(-1,0,a,b,xn,yn);
      Bs = [(1+et)/2*P1(1,:) + (1-et)/2*P2(1,:); (1+xi)/2*Q1(2,:) + (1-xi)/2*Q2(2,:)];
  end
  Ke = Ke + J*(Bm'*A*Bm + Bm'*B*Bb + Bb'*B*Bm + Bb'*D*Bb + Bs'*As*Bs);
  Uv = Nm(1:2,:);
  Me = Me + J*(I0*(Nm'*Nm) + I1*(Uv'*Nr + Nr'*Uv) + I2*(Nr'*Nr));
  k = k+1;
  gp(k).Bm = Bm; gp(k).Bb = Bb; gp(k).G = G; gp(k).Bs = Bs; gp(k).w = J; gp(k).N = N;
 end
end
end
function Bs = cisaillement(xi,et,a,b,xn,yn)
N  = (1+xi*xn).*(1+et*yn)/4;
Nx = xn.*(1+et*yn)/4*2/a;  Ny = yn.*(1+xi*xn)/4*2/b;
Bs = zeros(2,20);
for i = 1:4
  c = 5*(i-1);
  Bs(:,c+(3:5)) = [Nx(i) N(i) 0; Ny(i) 0 N(i)];
end
end
