function [E,nu,rho] = matfgm(z,h,m)
% Propriétés à la cote z d'une plaque FGM (éventuellement poreuse).
% m : Ec,Em,rhoc,rhom,nu, n (exposant), loi ('P','S','E'), p (porosité), s
%     s = 0 uniforme, 1 linéaire, 2 quadratique, 3 cubique
if ~isfield(m,'loi'), m.loi = 'P'; end
if ~isfield(m,'p'),   m.p = 0;  end
if ~isfield(m,'s'),   m.s = 0;  end
x = z/h + 0.5;                      % 0 en bas (métal), 1 en haut (céramique)
switch m.loi
  case 'P'
    Vc = x.^m.n;
  case 'S'
    Vc = zeros(size(x)); b = x<=0.5;
    Vc(b)  = 0.5*(2*x(b)).^m.n;
    Vc(~b) = 1 - 0.5*(2*(1-x(~b))).^m.n;
  case 'E'
    Vc = x;                          % non utilisée pour E et rho
end
if m.loi == 'E'
    E   = m.Em*exp(log(m.Ec/m.Em)*x);
    rho = m.rhom*exp(log(m.rhoc/m.rhom)*x);
else
    E   = m.Em + (m.Ec-m.Em)*Vc;
    rho = m.rhom + (m.rhoc-m.rhom)*Vc;
end
forme = (1 - 2*abs(z)/h).^m.s;
E   = E   - m.p/2*(m.Ec+m.Em)*forme;
rho = rho - m.p/2*(m.rhoc+m.rhom)*forme;
nu  = m.nu*ones(size(z));
end
