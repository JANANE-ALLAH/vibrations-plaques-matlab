function [A,t,wc] = tsdt_temps(P,q,w,u,v,nper,npas)
% Intégration de Newmark (1/4, 1/2) sous q*F*cos(wt), Newton à chaque pas.
% nper périodes de npas pas ; A = demi crête à crête sur la dernière période.
if nargin < 7, npas = 60; end
B0 = mhb_modele(P,0,1);                      % un seul instant : forces internes
dt = 2*pi/w/npas; nt = nper*npas; t = (0:nt)*dt; wc = zeros(1,nt+1); wc(1) = u(P.wc);
Kd = P.M*4/dt^2 + P.C*2/dt + P.K; F = q*P.F;
ac = P.M\(F - P.C*v - P.K*u - mhb_etat(P,B0,u));
for i = 1:nt
  Fe = F*cos(w*t(i+1)); ut = u + dt*v + dt^2/4*ac; vt = v + dt/2*ac; x = u;
  for it = 1:30
    if it == 1 && mod(i-1,npas) ~= 0 && exist('dA','var')
      Fn = mhb_etat(P,B0,x);
    else
      [Fn,~,KT] = mhb_etat(P,B0,x);
    end
    r = P.M*(x-ut)*4/dt^2 + P.C*(vt + 2/dt*(x-ut)) + P.K*x + Fn - Fe;
    if norm(r) < 1e-6*norm(F), break, end
    if exist('KT','var') && (it == 1 || it > 3), dA = decomposition(Kd+KT); clear KT; end
    x = x - dA\r;
    if it > 3, [~,~,KT] = mhb_etat(P,B0,x); end
  end
  acn = (x-ut)*4/dt^2; v = vt + dt/2*acn; ac = acn; u = x; wc(i+1) = u(P.wc);
end
s = wc(end-npas:end); A = (max(s)-min(s))/2;
end
