addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
bl=arrayfun(@(x0) fzero(@(x) cos(x)*cosh(x)+1,x0),[1.9 4.7 7.85 11]); fprintf('encastree-libre beta L : %.5f %.5f %.5f %.5f\n',bl);
blc=arrayfun(@(x0) fzero(@(x) cos(x)*cosh(x)-1,x0),[4.73 7.85 11]); fprintf('encastree-encastree : %.5f %.5f %.5f\n',blc);
E=210e9; rho=7800; L=1; b=0.05; h=0.01; EI=E*b*h^3/12; rA=rho*b*h;
fprintf('console acier f = %.3f %.3f %.3f Hz\n',bl(1:3).^2*sqrt(EI/(rA*L^4))/2/pi);
fprintf('corde : L=0.65 m T=70 N mu=0.4 g/m f1=%.1f Hz\n',sqrt(70/0.4e-3)/2/0.65);
fprintf('barre acier encastree-libre : c=%.1f m/s f1=%.1f Hz\n',sqrt(E/rho),sqrt(E/rho)/4/L);
x=linspace(0,1,200); fig=figure; hold on
for n=1:3, s=bl(n); sg=(cosh(s)+cos(s))/(sinh(s)+sin(s)); p=cosh(s*x)-cos(s*x)-sg*(sinh(s*x)-sin(s*x)); plot(x,p/max(abs(p)),'DisplayName',sprintf('mode %d',n)); end
xlabel('x/L'); ylabel('\phi'); legend show; grid on; sauver(fig,'ch07_modes');
% Timoshenko en appui simple
nu=0.3; G=E/2/(1+nu); ks=5/6; A=b; Lh=[100 20 10 5];
for s=Lh
  hh=L/s; A=b*hh; I=b*hh^3/12;
  for n=[1 3]
    al=n*pi/L; Km=[ks*G*A*al^2 ks*G*A*al; ks*G*A*al E*I*al^2+ks*G*A]; Mm=diag([rho*A rho*I]);
    wt=sqrt(min(eig(Km,Mm))); we=al^2*sqrt(E*I/(rho*A));
    fprintf('L/h=%3d n=%d  Timoshenko/Euler = %.4f\n',s,n,wt/we);
  end
end
