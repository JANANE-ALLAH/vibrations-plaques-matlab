% Résonance d'une plaque FGM poreuse : effet de la durée de simulation (a = 0,2 m, h = 10 mm).
racine = fileparts(mfilename('fullpath')); addpath(fullfile(racine,'lib'));
a = 0.2; h = 0.01; q = 2e5;
cas = {'porosité uniforme',0; 'porosité linéaire',1}; coul = {[0 0.35 0.75],[0.8 0.3 0.05]};
fig = figure; hold on
for k = 1:2
  m = struct('Ec',151e9,'Em',70e9,'rhoc',3000,'rhom',2707,'nu',0.3,'n',2,'p',0.1,'s',cas{k,2});
  P = tsdt_vk(a,h,8,m,0.02);
  % amortissement de Rayleigh sur le 1er et le 2e mode symétriques (quart de plaque), zeta = 0,02
  [om1,om2] = modes_sym(P,a); P.om(1) = om1;
  ab = [1/(2*om1) om1/2; 1/(2*om2) om2/2]\[0.02;0.02]; P.ab = ab; P.C = ab(1)*P.M + ab(2)*P.K;
  B = mhb_modele(P,3); n1 = P.n1;
  tic; R = mhb_man(P,B,q,0.8*om1,1.2*om1); duree = toc;
  A1 = hypot(R.U(n1+P.wc,:),R.U(2*n1+P.wc,:))/h;        % fondamentale de w au centre, divisée par h
  [am,i] = max(A1); x = R.w/om1;
  g = linspace(min(x),max(x),20000); Ag = interp1(x,A1,g,'pchip'); [~,ip] = max(Ag);
  l = find(Ag(1:ip) < am/sqrt(2),1,'last'); r = ip-1+find(Ag(ip:end) < am/sqrt(2),1,'first');
  Q = g(ip)/(g(r)-g(l));
  fprintf('%s : f1 = %.1f Hz, f2 (symétrique) = %.1f Hz, %d pas, %.0f s\n',cas{k,1},om1/2/pi,om2/2/pi,R.pas,duree);
  fprintf('  MAN : A1max/h = %.4f à w/w1 = %.4f, Q (demi-puissance) = %.1f, monotone en w : %d\n',am,x(i),Q,all(diff(x)>0));
  plot(x,A1,'Color',coul{k},'LineWidth',1.4,'DisplayName',cas{k,1});
  % intégration temporelle depuis le repos, à la fréquence du pic
  w = R.w(i); npas = 60; Aman = R.A(i)/h; Tp = 2*pi/w;
  for np = [11 25 60]
    tic; At = tsdt_temps(P,q,w,0*P.F,0*P.F,np,npas)/h;
    fprintf('  Newmark depuis le repos, %2d périodes (%.1f ms) : A/h = %.4f  (MAN : %.4f), %.0f s\n',np,1e3*np*Tp,At,Aman,toc);
  end
end
xlim([0.8 1.2]); xlabel('\omega / \omega_1'); ylabel('A_1 / h'); legend('Location','northwest'); grid on; box on
sauver(fig,'ch20_ms',7);

function [om1,om2] = modes_sym(P,a)
% deux premières pulsations des modes de flexion symétriques en x et en y
[X,~] = maillage(a,a,round(sqrt(P.n/7))-1,round(sqrt(P.n/7))-1);
[V,D] = eig(full(P.K),full(P.M)); [d,ii] = sort(real(diag(D))); om = [];
[~,jx] = ismember(round([a-X(:,1) X(:,2)]*1e9),round(X*1e9),'rows');
[~,jy] = ismember(round([X(:,1) a-X(:,2)]*1e9),round(X*1e9),'rows');
for k = 1:40
  v = zeros(P.n,1); v(P.lib) = V(:,ii(k)); W = v(3:7:end);
  if norm(W-W(jx))+norm(W-W(jy)) < 1e-6*norm(W), om(end+1) = sqrt(d(k)); end
  if numel(om) == 2, break, end
end
om1 = om(1); om2 = om(2);
end
