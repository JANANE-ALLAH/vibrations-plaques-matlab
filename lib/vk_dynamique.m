function [t,wc,info] = vk_dynamique(P,Fdet,dt,nt,methode,u0,opt)
% M u'' + C u' + Fint(u) = Fdet(t), schéma de Newmark (1/4, 1/2).
% methode : 'hoia' (homotopie + série), 'newton' ou 'lineaire'.
if nargin < 7, opt = struct(); end
if ~isfield(opt,'ordre'), opt.ordre = 6;  end
if ~isfield(opt,'tol'),   opt.tol = 1e-6; end
if ~isfield(opt,'maj'),   opt.maj = 1;    end   % pas entre deux factorisations (HOIA)
be = 1/4; ga = 1/2; n = numel(P.F); u = u0; v = zeros(n,1);
ac = P.M\(Fdet(0) - vk_etat(P,u));
Kd = P.M/(be*dt^2) + P.C*ga/(be*dt); t = (0:nt)*dt; wc = zeros(1,nt+1); wc(1) = u(P.wc);
info.nfact = 0; info.ncorr = 0; ref = norm(Fdet(dt)) + norm(P.K*u0) + eps;
if strcmp(methode,'lineaire'), dl = decomposition(Kd + P.K); end
for i = 1:nt
  ut = u + dt*v + dt^2*(0.5-be)*ac; vt = v + dt*(1-ga)*ac; F = Fdet(t(i+1));
  res = @(x,Fi) Fi + P.M*(x-ut)/(be*dt^2) + P.C*(vt + ga/(be*dt)*(x-ut)) - F;
  switch methode
    case 'lineaire'
      x = dl\(F + P.M*ut/(be*dt^2) - P.C*(vt - ga/(be*dt)*ut));
    case 'newton'
      x = u;
      for it = 1:30
        [Fi,KT] = vk_etat(P,x); r = res(x,Fi);
        if norm(r) < opt.tol*ref, break, end
        x = x - (Kd+KT)\r; info.nfact = info.nfact+1;
      end
      info.ncorr = info.ncorr + it - 1;
    case 'hoia'
      if mod(i-1,opt.maj) == 0
        [~,KT] = vk_etat(P,u); Kb = Kd + KT; db = decomposition(Kb); info.nfact = info.nfact+1;
      end
      x = u;
      for it = 1:30
        [Fi,~,E0] = vk_etat(P,x); r = res(x,Fi);
        if norm(r) < opt.tol*ref, break, end
        Up = zeros(n,opt.ordre); Up(:,1) = db\(-r);
        Z = {vk_range(P,E0,Up(:,1),1,{})}; Fnl = zeros(n,1);
        for p = 2:opt.ordre
          if p > 2, Fnl = vk_terme(P,E0,Z,p-1); end
          q = Up(:,p-1);
          Kq = Kd*q + tg(P,E0,q);                 % K0*q sans assembler
          Up(:,p) = q - db\(Kq + Fnl);
          Z{p} = vk_range(P,E0,Up(:,p),p,Z);
        end
        x = x + sum(Up,2); info.ncorr = info.ncorr + 1;
      end
  end
  acn = (x-ut)/(be*dt^2); v = vt + ga*dt*acn; ac = acn; u = x; wc(i+1) = u(P.wc);
end
info.u = u;
end
function y = tg(P,E0,q)
% Produit raideur tangente par un vecteur, calculé élément par élément.
U = zeros(P.n,1); U(P.lib) = q; Ue = U(P.D); A = P.S.Q{1}; B = P.S.Q{2}; C = P.S.Q{3};
fe = zeros(20,size(P.D,2));
for g = 1:4
  p = P.gp(g); th = p.G*Ue; t0 = E0(g).th; N0 = E0(g).N; k = p.Bb*Ue;
  ep = p.Bm*Ue + [t0(1,:).*th(1,:); t0(2,:).*th(2,:); t0(1,:).*th(2,:)+t0(2,:).*th(1,:)];
  N = A*ep + B*k; Mo = B*ep + C*k;
  H = [t0(1,:).*N(1,:)+t0(2,:).*N(3,:) + th(1,:).*N0(1,:)+th(2,:).*N0(3,:); ...
       t0(2,:).*N(2,:)+t0(1,:).*N(3,:) + th(2,:).*N0(2,:)+th(1,:).*N0(3,:)];
  fe = fe + p.w*(p.Bm'*N + p.Bb'*Mo + p.G'*H + p.Bs'*(P.As*(p.Bs*Ue)));
end
F = accumarray(P.D(:),fe(:),[P.n 1]); y = F(P.lib);
end
