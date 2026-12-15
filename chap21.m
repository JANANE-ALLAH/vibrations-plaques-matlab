% Chapitre 20 : retrouver avec la bibliothèque du livre des valeurs publiées par l'auteur.
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% [A2], tableau 1 : Al/Al2O3, n = 1, a/h = 5, sans porosité ; w h sqrt(rho_m/E_m)
m = struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1);
o = navier(1,1,sections(0.2,m),1,1,'TSDT');
fprintf('[A2] tableau 1 : livre %.4f (article 0.3200)\n', o(1)*0.2*sqrt(m.rhom/m.Em));
% [A1], tableau 2 : ZrO2/Ti-6Al-4V, a = 0,2 m, h = 0,025 m, mode (1,1)
% Omega = w a^2/h sqrt(rho_m (1-nu^2)/E_m), nu moyen
m = struct('Ec',244.27e9,'Em',122.56e9,'rhoc',3000,'rhom',4429,'nu',(0.31+0.288)/2,'n',0);
a = 0.2; h = 0.025; n = [0 0.5 1 2]; art = [9.276 7.8 7.2022 6.6362];
for i = 1:numel(n)
  m.n = n(i); o = navier(a,a,sections(h,m),1,1,'TSDT');
  Om = o(1)*a^2/h*sqrt(m.rhom*(1-m.nu^2)/m.Em);
  fprintf('[A1] n = %-3g : livre %.3f (article %.3f), écart %.1f %%\n', n(i), Om, art(i), 100*abs(Om/art(i)-1));
end
