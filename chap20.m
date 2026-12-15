% Résonance d'une plaque FGM poreuse : TSDT + MAN, comparée à Abaqus.
racine = fileparts(mfilename('fullpath'));
addpath(fullfile(racine,'lib'),fullfile(racine,'abaqus'));
avecAbaqus = exist('C:\SIMULIA\Abaqus\Commands\abaqus.bat','file') > 0;
travail = fullfile(racine,'abaqus','travail'); if ~exist(travail,'dir'), mkdir(travail); end
a = 1; h = 0.05;
m = struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1,'p',0.1,'s',1);

%% 1. Fréquences : Navier, éléments TSDT, coques Abaqus
fprintf('--- Fréquences de flexion (Hz), modes (1,1) et (1,2)\n');
for r = [5 10 20]
  hr = a/r; S = sections(hr,m); f = zeros(5,2);
  o = navier(a,a,S,1,1,'tsdt'); f(1,1) = o(1)/2/pi;
  o = navier(a,a,S,1,2,'tsdt'); f(1,2) = o(1)/2/pi;
  i = 2; for n = [8 16], P = tsdt_vk(a,hr,n,m,0.02);
    [om,Phi] = modes(P.Kc,P.Mc,P.lib,8);
    pli = vecnorm(Phi(3:7:end,:)) > 1e-6*vecnorm(Phi);   % modes avec flèche
    j = find(pli,2); f(i,:) = om(j)'/2/pi; i = i+1;
  end
  if avecAbaqus
    cd(travail)
    for n = [20 40]
      nom = sprintf('modes%d_%d',n,r);
      abq_inp(nom,a,hr,m,n,P.ab,1,'freq',struct('f',[1 2 2]));
      txt = abq_lancer(nom);
      t = regexp(txt,'E I G E N V A L U E    O U T P U T.*?P A R T I C','match','once');
      v = regexp(t,'\n\s+\d+\s+\S+\s+\S+\s+(\S+)','tokens');
      fa_ = cellfun(@(c) str2double(c{1}),v);
      u3 = cellfun(@(c) str2double(c{1}),regexp(txt,'THE FOLLOWING TABLE IS PRINTED FOR NODES BELONGING TO NODE SET TEMOIN.*?NOTE\s+\d+\s+(\S+)','tokens'));
      j = find(abs(u3(1:numel(fa_))) > 1e-6,2); f(i,:) = fa_(j); i = i+1;
    end
    cd(racine)
  end
  noms = {'Navier TSDT','EF TSDT 8x8','EF TSDT 16x16','Abaqus S4 20x20','Abaqus S4 40x40'};
  for k = 1:i-1, fprintf('a/h=%2d  %-16s %9.2f %9.2f\n',r,noms{k},f(k,:)); end
end

%% 1 bis. Statique en grandes flèches (a/h = 20)
fprintf('--- Statique non linéaire, w/h au centre\n');
for q = [5e6 2e7]
  for n = [8 16]
    P = tsdt_vk(a,h,n,m,0.02); B0 = mhb_modele(P,0,1); u = 0*P.F;
    for it = 1:60
      [Fn,~,KT] = mhb_etat(P,B0,u); r = P.K*u + Fn - q*P.F;
      if norm(r) < 1e-8*norm(q*P.F), break, end
      u = u - (P.K + KT)\r*(1 - 0.3*(it < 3));
    end
    ul = P.K\(q*P.F);
    fprintf('q=%.0e : TSDT %2dx%-2d %.5f (linéaire %.5f)\n',q,n,n,u(P.wc)/h,ul(P.wc)/h);
  end
  if avecAbaqus
    cd(travail)
    for n = [20 40]
      nom = sprintf('stat%d_%d',n,round(q/1e6)); abq_inp(nom,a,h,m,n,[0 0],q,'statique');
      txt = abq_lancer(nom);
      v = regexp(txt,sprintf('\n\\s+%d\\s+(\\S+)',(n/2)*(n+1)+n/2+1),'tokens');
      fprintf('q=%.0e : Abaqus S4 %2dx%-2d %.5f\n',q,n,n,str2double(v{end}{1})/h);
    end
    cd(racine)
  end
end

%% 2. Courbes de réponse par la MAN (équilibrage harmonique, H = 3)
P = tsdt_vk(a,h,8,m,0.02); B = mhb_modele(P,3); w1 = P.om(1);
charges = [1e5 3e5 6e5 1.2e6]; fig = figure; hold on
fprintf('--- MAN, maillage 8x8, %d inconnues\n',P.n1*B.nh);
for q = charges
  tic; R = mhb_man(P,B,q,0.6*w1,1.7*w1); duree = toc;
  dw = diff(R.w); rep = find(dw(1:end-1).*dw(2:end) < 0) + 1; [am,i] = max(R.A);
  fprintf('q=%.1e : %d pas, %.1f s, Amax/h=%.4f à w/w1=%.4f, points limites :',q,R.pas,duree,am/h,R.w(i)/w1);
  fprintf(' %.4f',R.w(rep)/w1); fprintf('\n');
  plot(R.w/w1,R.A/h,'LineWidth',1.2,'DisplayName',sprintf('q = %.0f kPa',q/1e3));
  if q == 6e5, R6 = R; duree6 = duree; end
end
%% 3. Convergence (q = 600 kPa) : maillage et nombre d'harmoniques
for c = [6 3; 8 3; 12 3; 8 1; 8 5]'
  Pc = tsdt_vk(a,h,c(1),m,0.02); Bc = mhb_modele(Pc,c(2));
  R = mhb_man(Pc,Bc,6e5,0.6*Pc.om(1),1.7*Pc.om(1)); [am,i] = max(R.A);
  fprintf('n=%2d H=%d : Amax/h=%.4f à w/w1=%.4f\n',c(1),c(2),am/h,R.w(i)/Pc.om(1));
end

%% 4. Vérification temporelle et Abaqus (q = 600 kPa)
q = 6e5; x = [0.9 1.0 1.1 1.2]; nper = 60; npas = 100;
res = nan(3,numel(x)); dur = nan(2,numel(x));
if avecAbaqus
  cd(travail)
  abq_inp('lin',a,h,m,20,P.ab,q,'freq',struct('f',[1 1.001 2]));
  txt = abq_lancer('lin');
  t = regexp(txt,'E I G E N V A L U E    O U T P U T.*?P A R T I C','match','once');
  v = regexp(t,'\n\s+\d+\s+\S+\s+\S+\s+(\S+)','tokens'); fa = str2double(v{1}{1});
  cd(racine)
end
for k = 1:numel(x)
  w = x(k)*w1;
  i = find((R6.w(1:end-1)-w).*(R6.w(2:end)-w) <= 0,1);
  U = R6.U(:,i);                          % affinage de Newton à la pulsation w
  for it = 1:20
    [Fn,~,KT] = mhb_etat(P,B,U);
    r = (B.K - w^2*B.M + w*B.C)*U + Fn; r(P.n1+(1:P.n1)) = r(P.n1+(1:P.n1)) - q*P.F;
    if norm(r) < 1e-8*norm(q*P.F), break, end
    U = U - (B.K - w^2*B.M + w*B.C + KT)\r;
  end
  tau = linspace(0,2*pi,721)'; T = ones(721,B.nh);
  for j = 1:B.H, T(:,2*j) = cos(j*tau); T(:,2*j+1) = sin(j*tau); end
  s = T*U(P.wc:P.n1:end); res(1,k) = (max(s)-min(s))/2/h;
  Uh = reshape(U,P.n1,B.nh);              % état initial pris sur la solution MAN
  u0 = sum(Uh(:,[1 2:2:end]),2); v0 = w*Uh(:,3:2:end)*(1:B.H)';
  tic; res(2,k) = tsdt_temps(P,q,w,u0,v0,20,npas)/h; dur(1,k) = toc;
  if avecAbaqus
    cd(travail)
    nom = sprintf('temps%d',round(100*x(k)));
    abq_inp(nom,a,h,m,20,P.ab,q,'temps',struct('w',x(k)*2*pi*fa,'nper',nper,'npas',npas));
    [txt,dur(2,k)] = abq_lancer(nom);
    v = regexp(txt,'\n\s+221\s+(\S+)','tokens'); s = cellfun(@(c) str2double(c{1}),v);
    s = s(end-5*npas:end); res(3,k) = (max(s)-min(s))/2/h;
    cd(racine)
  end
  fprintf('w/w1=%.2f : A/h MAN %.4f | Newmark TSDT %.4f | Abaqus %.4f ; durées %.0f s et %.0f s\n', ...
          x(k),res(1,k),res(2,k),res(3,k),dur(1,k),dur(2,k));
end

if avecAbaqus   % décalage en fréquence qui ramènerait la courbe MAN sur Abaqus
  xx = R6.w/w1; AA = R6.A/h;
  for k = 1:numel(x)
    i = find((AA(1:end-1)-res(3,k)).*(AA(2:end)-res(3,k)) <= 0);
    xs = xx(i) + (res(3,k)-AA(i))./(AA(i+1)-AA(i)).*(xx(i+1)-xx(i));
    [~,j] = min(abs(xs-x(k))); fprintf('w/w1=%.2f : écart %+.1f %%, décalage équivalent %+.2f %%\n', ...
      x(k),100*(res(3,k)/res(1,k)-1),100*(xs(j)-x(k)));
  end
end

%% 5. Réponse linéaire : TSDT et Abaqus (balayage direct)
xl = linspace(0.9,1.1,401); Al = zeros(size(xl));
for k = 1:numel(xl)
  w = xl(k)*w1; y = (P.K - w^2*P.M + 1i*w*P.C)\(q*P.F); Al(k) = abs(y(P.wc))/h;
end
[am,i] = max(Al); fprintf('linéaire TSDT : Amax/h=%.4f à w/w1=%.4f\n',am,xl(i));
plot(xl,Al,'k--','DisplayName','linéaire, q = 600 kPa');
if avecAbaqus
  cd(travail)
  abq_inp('frf',a,h,m,20,P.ab,q,'freq',struct('f',[0.9*fa 1.1*fa 401]));
  [txt,d] = abq_lancer('frf');
  fr = cellfun(@(c) str2double(c{1}),regexp(txt,'AT FREQUENCY \(CYCLES/TIME\) =\s+(\S+)','tokens'));
  re = cellfun(@(c) str2double(c{1}),regexp(txt,'\n\s+221\s+(?!SSD)(\S+)','tokens'));
  im = cellfun(@(c) str2double(c{1}),regexp(txt,'\n\s+221\s+SSD\s+(\S+)','tokens'));
  Aa = hypot(re,im)/h; [am,i] = max(Aa); n = numel(Aa);
  fr = fr(end-n+1:end);
  fprintf('linéaire Abaqus : Amax/h=%.4f à f/f1=%.4f (%d points, %.0f s)\n',am,fr(i)/fa,n,d);
  plot(fr(1:8:end)/fa,Aa(1:8:end),'k.','DisplayName','Abaqus linéaire');
  plot(x,res(3,:),'ks','MarkerSize',8,'DisplayName','Abaqus non linéaire, 600 kPa');
  cd(racine)
end
plot(x,res(2,:),'ko','MarkerSize',5,'MarkerFaceColor','k','DisplayName','Newmark TSDT, 600 kPa');
xlim([0.6 1.7]); xlabel('\omega / \omega_1'); ylabel('amplitude au centre A/h');
legend('Location','southoutside','NumColumns',2); grid on; box on; sauver(fig,'ch20_resonance',11);
