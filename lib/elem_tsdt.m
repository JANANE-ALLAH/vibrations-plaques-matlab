function [Ke,Me] = elem_tsdt(xy,S)
% Plaque TSDT (Reddy) FGM, 4 noeuds, 7 ddl [u v w wx wy px py] (rectangle).
% w : polynôme à 12 termes (élément ACM) ; u,v,px,py : bilinéaires.
a = xy(2,1)-xy(1,1); b = xy(4,2)-xy(1,2); h = S.h; c1 = 4/(3*h^2);
xn = [-a a a -a]/2; yn = [-b -b b b]/2;
C = zeros(12);
for i = 1:4
  [p,px,py] = mono(xn(i),yn(i));
  C(3*i-2,:) = p; C(3*i-1,:) = px; C(3*i,:) = py;
end
Ci = inv(C);
Ke = zeros(28); Me = zeros(28);
b2 = 4/h^2; Gs = (S.G(1) - 2*b2*S.G(3) + b2^2*S.G(5))*eye(2);
[g4,w4] = gauss(4); [g2,w2] = gauss(2);
for passe = 1:2
  if passe == 1, g = g4; wg = w4; else, g = g2; wg = w2; end
  for i = 1:numel(g)
   for j = 1:numel(g)
    x = g(i)*a/2; y = g(j)*b/2; J = wg(i)*wg(j)*a*b/4;
    xi = g(i); et = g(j); sx = sign(xn); sy = sign(yn);
    N = (1+xi*sx).*(1+et*sy)/4;
    Nx = sx.*(1+et*sy)/4*2/a; Ny = sy.*(1+xi*sx)/4*2/b;
    [p,px,py,pxx,pyy,pxy] = mono(x,y);
    Hw = p*Ci; Hx = px*Ci; Hy = py*Ci; Hxx = pxx*Ci; Hyy = pyy*Ci; Hxy = pxy*Ci;
    e0 = zeros(3,28); e1 = e0; kw = e0; gs = zeros(2,28);
    Uo = zeros(2,28); Ph = zeros(2,28); W = zeros(1,28); dW = zeros(2,28);
    for n = 1:4
      c = 7*(n-1); iu = c+(1:2); iw = c+(3:5); ip = c+(6:7); j3 = 3*n-2:3*n;
      e0(:,iu) = [Nx(n) 0; 0 Ny(n); Ny(n) Nx(n)];
      e1(:,ip) = [Nx(n) 0; 0 Ny(n); Ny(n) Nx(n)];
      kw(:,iw) = [Hxx(j3); Hyy(j3); 2*Hxy(j3)];
      Uo(:,iu) = N(n)*eye(2); Ph(:,ip) = N(n)*eye(2);
      W(iw) = Hw(j3); dW(:,iw) = [Hx(j3); Hy(j3)];
      gs(:,ip) = N(n)*eye(2); gs(:,iw) = [Hx(j3); Hy(j3)];
    end
    e3 = -c1*(e1 + kw);
    if passe == 1
      T = {e0,e1,e3}; pw = [0 1 3];
      U = {Uo, Ph, -c1*(Ph+dW)};
      for r = 1:3
        for s = 1:3
          Ke = Ke + J*(T{r}'*S.Q{pw(r)+pw(s)+1}*T{s});
          Me = Me + J*S.I(pw(r)+pw(s)+1)*(U{r}'*U{s});
        end
      end
      Me = Me + J*S.I(1)*(W'*W);
    else
      Ke = Ke + J*(gs'*Gs*gs);        % cisaillement : intégration 2x2
    end
   end
  end
end
end
function [p,px,py,pxx,pyy,pxy] = mono(x,y)
p   = [1 x y x^2 x*y y^2 x^3 x^2*y x*y^2 y^3 x^3*y x*y^3];
px  = [0 1 0 2*x y 0 3*x^2 2*x*y y^2 0 3*x^2*y y^3];
py  = [0 0 1 0 x 2*y 0 x^2 2*x*y 3*y^2 x^3 3*x*y^2];
pxx = [0 0 0 2 0 0 6*x 2*y 0 0 6*x*y 0];
pyy = [0 0 0 0 0 2 0 0 2*x 6*y 0 6*x*y];
pxy = [0 0 0 0 1 0 0 2*x 2*y 0 3*x^2 3*y^2];
end
