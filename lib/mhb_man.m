function R = mhb_man(P,B,q,wd,wf,opt)
% Courbe de réponse Z(w)U + Fnl(U) = q*F cos(wt), continuation par la MAN.
% wd, wf : pulsations de départ et de fin ; R.w, R.A (demi crête à crête de wc).
if nargin < 6, opt = struct(); end
if ~isfield(opt,'ordre'), opt.ordre = 15;   end
if ~isfield(opt,'eps'),   opt.eps = 1e-6;   end
if ~isfield(opt,'pas'),   opt.pas = 150;    end
if ~isfield(opt,'tol'),   opt.tol = 1e-6;   end
n1 = P.n1; n = n1*B.nh; Fe = zeros(n,1); Fe(n1+1:2*n1) = q*P.F; nF = norm(Fe);
Z  = @(w) B.K - w^2*B.M + w*B.C;
dZ = @(w,U) -2*w*(B.M*U) + B.C*U;
su = sqrt(B.nh)*P.h*sqrt(n1)/4; sw = 0.1*P.om(1);   % échelles de U et de w
w = wd; U = Z(w)\Fe; R.nfact = 0; R.ncorr = 0; R.w = []; R.A = []; R.U = []; R.amax = [];
for it = 1:30                                        % correction initiale
  [Fnl,~,KT] = mhb_etat(P,B,U); r = Z(w)*U + Fnl - Fe;
  if norm(r) < opt.tol*nF, break, end
  U = U - (Z(w)+KT)\r;
end
Uo = zeros(n,1); wo = 1*sign(wf-wd);
[R] = noter(P,B,R,U,w);
for pas = 1:opt.pas
  [Fnl,E,KT] = mhb_etat(P,B,U); r = Z(w)*U + Fnl - Fe;
  k = 0;
  while norm(r) > opt.tol*nF && k < 8                % correction de Newton
    A = [Z(w)+KT, sparse(dZ(w,U)); Uo'/su^2, wo/sw^2];
    d = A\[-r; 0]; U = U + d(1:n); w = w + d(end); k = k+1; R.ncorr = R.ncorr+1;
    [Fnl,E,KT] = mhb_etat(P,B,U); r = Z(w)*U + Fnl - Fe;
  end
  g = dZ(w,U); J = Z(w) + KT;
  % tangente, puis bordage par le vecteur tangent
  A = [J, sparse(g); sparse(Uo'/su^2), wo/sw^2]; x = A\[zeros(n,1); 1];
  c = 1/sqrt((x(1:n)'*x(1:n))/su^2 + x(end)^2/sw^2); x = c*x;
  A = [J, sparse(g); sparse(x(1:n)'/su^2), x(end)/sw^2];
  dA = decomposition(A,'lu'); R.nfact = R.nfact+1;
  N = opt.ordre; Up = zeros(n,N); wp = zeros(1,N); Up(:,1) = x(1:n); wp(1) = x(end);
  Se = cell(1,N); Se{1} = serie(P,B,E,Up(:,1),Se,1);
  for p = 2:N
    f = terme(P,B,E,Se,p);
    s2 = sum(wp(1:p-1).*wp(p-1:-1:1));               % (w^2)_p sans 2 w w_p
    m = s2*U;
    for s = 1:p-1
      mu = 2*w*wp(s) + sum(wp(1:s-1).*wp(s-1:-1:1));
      m = m + mu*Up(:,p-s);
    end
    f = f - B.M*m + B.C*(Up(:,p-1:-1:1)*wp(1:p-1).');
    y = dA\[-f; 0]; Up(:,p) = y(1:n); wp(p) = y(end);
    Se{p} = serie(P,B,E,Up(:,p),Se,p);
  end
  nx = @(p) sqrt(norm(Up(:,p))^2/su^2 + wp(p)^2/sw^2);
  amax = (opt.eps*nx(1)/nx(N))^(1/(N-1)); R.amax(end+1) = amax;
  for j = 1:4                                        % points dans le pas
    a = amax*j/4; pa = a.^(1:N)';
    R = noter(P,B,R,U + Up*pa, w + wp*pa);
  end
  pa = amax.^(1:N)'; U = U + Up*pa; w = w + wp*pa;
  t = (1:N)'.*amax.^(0:N-1)'; Uo = Up*t; wo = wp*t;
  c = sqrt((Uo'*Uo)/su^2 + wo^2/sw^2); Uo = Uo/c; wo = wo/c;
  if (wf > wd && w > wf) || (wf < wd && w < wf), break, end
end
R.pas = pas;
end
function R = noter(P,B,R,U,w)
tau = linspace(0,2*pi,181)'; T = ones(181,B.nh);
for k = 1:B.H, T(:,2*k) = cos(k*tau); T(:,2*k+1) = sin(k*tau); end
wc = T*U(P.wc:P.n1:end);
R.w(end+1) = w; R.A(end+1) = (max(wc)-min(wc))/2; R.U(:,end+1) = U;
end
function z = serie(P,B,E,u,Se,p)
% theta_p et N_p (parties linéaire et non linéaire) aux points de Gauss.
V = reshape(u,P.n1,B.nh)*B.T.'; W = zeros(P.n,B.nt); W(P.lib,:) = V;
Ue = reshape(W(P.D(:),:),28,[]); Dm = P.Dm;
for g = 1:4
  q = P.gp(g); th = q.G*Ue; t0 = E(g).th;
  ep = [t0(1,:).*th(1,:); t0(2,:).*th(2,:); t0(1,:).*th(2,:)+t0(2,:).*th(1,:)];
  for r = 1:p-1
    a = Se{r}.th{g}; b = Se{p-r}.th{g};
    ep = ep + [a(1,:).*b(1,:)/2; a(2,:).*b(2,:)/2; (a(1,:).*b(2,:)+a(2,:).*b(1,:))/2];
  end
  z.th{g} = th; z.N{g} = Dm(1:3,:)*(q.L*Ue) + Dm(1:3,1:3)*ep;
end
end
function F = terme(P,B,E,Se,p)
% Partie non linéaire connue des forces internes à l'ordre p (p >= 2).
Dm = P.Dm; fe = 0;
for g = 1:4
  q = P.gp(g); t0 = E(g).th; enl = 0;
  for r = 1:p-1
    a = Se{r}.th{g}; b = Se{p-r}.th{g};
    enl = enl + [a(1,:).*b(1,:)/2; a(2,:).*b(2,:)/2; (a(1,:).*b(2,:)+a(2,:).*b(1,:))/2];
  end
  N = Dm(1:3,1:3)*enl;
  H = [t0(1,:).*N(1,:) + t0(2,:).*N(3,:); t0(2,:).*N(2,:) + t0(1,:).*N(3,:)];
  for r = 1:p-1
    t = Se{r}.th{g}; n = Se{p-r}.N{g};
    H = H + [t(1,:).*n(1,:) + t(2,:).*n(3,:); t(2,:).*n(2,:) + t(1,:).*n(3,:)];
  end
  fe = fe + q.w*(q.L.'*(Dm(:,1:3)*enl) + q.G.'*H);
end
F = mhb_projeter(P,B,fe);
end
