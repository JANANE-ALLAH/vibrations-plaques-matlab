function [u,v,ac] = newmark(M,C,K,F,u0,v0,dt,beta,gam)
% Schéma de Newmark linéaire ; F : matrice (ddl x instants).
if nargin < 8, beta = 1/4; gam = 1/2; end
nt = size(F,2); n = size(F,1);
u = zeros(n,nt); v = u; ac = u;
u(:,1) = u0; v(:,1) = v0; ac(:,1) = M\(F(:,1)-C*v0-K*u0);
A = M + gam*dt*C + beta*dt^2*K;
dA = decomposition(A);
for i = 1:nt-1
  up = u(:,i) + dt*v(:,i) + dt^2*(0.5-beta)*ac(:,i);
  vp = v(:,i) + dt*(1-gam)*ac(:,i);
  ac(:,i+1) = dA\(F(:,i+1) - C*vp - K*up);
  u(:,i+1) = up + beta*dt^2*ac(:,i+1);
  v(:,i+1) = vp + gam*dt*ac(:,i+1);
end
end
