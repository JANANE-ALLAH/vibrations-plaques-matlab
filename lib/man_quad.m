function [Xs,info] = man_quad(L0,L1,Q,X0,opt)
% MAN pour R(X) = L0 + L1*X + Q(X,X) = 0, avec numel(X) = numel(L0)+1.
% La dernière composante de X joue le rôle du paramètre de charge.
% Q : fonction bilinéaire Q(X,Y). Paramètre de chemin : pseudo-longueur d'arc.
if ~isfield(opt,'ordre'), opt.ordre = 20; end
if ~isfield(opt,'eps'),   opt.eps = 1e-8; end
if ~isfield(opt,'pas'),   opt.pas = 100;  end
if ~isfield(opt,'stop'),  opt.stop = @(X) false; end
n = numel(X0); N = opt.ordre;
X = X0; Xs = X0; tg = [zeros(n-1,1); 1]; info.res = 0; info.amax = [];
for pas = 1:opt.pas
  Jr = L1;
  for j = 1:n
    e = zeros(n,1); e(j) = 1;
    Jr(:,j) = L1(:,j) + Q(X,e) + Q(e,X);
  end
  A = [Jr; tg']; 
  Xp = zeros(n,N);
  x1 = A\[zeros(n-1,1); 1]; x1 = x1/norm(x1);
  Xp(:,1) = x1;
  A = [Jr; x1']; [Lm,U,P] = lu(A);
  for p = 2:N
    rhs = zeros(n-1,1);
    for r = 1:p-1, rhs = rhs - Q(Xp(:,r),Xp(:,p-r)); end
    Xp(:,p) = U\(Lm\(P*[rhs; 0]));
  end
  amax = (opt.eps*norm(Xp(:,1))/norm(Xp(:,N)))^(1/(N-1));
  for k = 1:6                          % points intermédiaires du pas
    a = amax*k/6;
    Xs(:,end+1) = X + Xp*(a.^(1:N)'); %#ok<AGROW>
  end
  X = Xs(:,end); tg = Xp*((1:N)'.*amax.^(0:N-1)'); tg = tg/norm(tg);
  info.amax(end+1) = amax;
  info.res(end+1) = norm(L0 + L1*X + Q(X,X));
  if opt.stop(X), break, end
end
info.pas = pas;
end
