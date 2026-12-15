addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
k=1000; m=1; wn=sqrt(k/m); X=0.01; w=wn; t=linspace(0,2*pi/w,400); x=X*sin(w*t); xd=X*w*cos(w*t);
zeta=0.1; c=2*zeta*sqrt(k*m); eta=0.2; mu=1.0; % force de frottement (N)
Fv=c*xd+k*x; Fh=k*x+eta*k*X*cos(w*t); Fc=k*x+mu*sign(xd);
fprintf('energie/cycle visqueux %.5f (pi c w X^2=%.5f)\n',trapz(x,c*xd),pi*c*w*X^2);
fprintf('hysteretique %.5f (pi k eta X^2=%.5f)  Coulomb %.5f (4 F X=%.5f)\n',pi*k*eta*X^2,pi*k*eta*X^2,4*mu*X,4*mu*X);
fprintf('c equivalent Coulomb=%.4f zeta_eq=%.4f\n',4*mu/(pi*w*X),4*mu/(pi*w*X)/(2*sqrt(k*m)));
fig=figure; tiledlayout(1,3,'Padding','compact'); F={Fv,Fh,Fc}; n={'visqueux','hystérétique','Coulomb'};
for i=1:3, nexttile; plot(x*1000,F{i},'k'); title(n{i}); xlabel('x (mm)'); ylabel('force (N)'); end
sauver(fig,'ch03_boucles');
% vibration libre avec frottement de Coulomb : solution par demi-périodes
x0=0.01; Ff=0.5; dx=2*Ff/k; amp=x0; na=0;
while abs(amp)>Ff/k, amp=abs(amp)-dx; na=na+1; if na>1000,break,end, end
fprintf('perte par demi-cycle %.4f mm, demi-cycles avant arret %d, position finale %.4f mm\n',dx*1000,na,amp*1000);
tt=[]; xx=[]; a=x0; T2=pi/wn; t0=0;
for i=1:na
  s=(-1)^(i+1); off=s*Ff/k; A=s*a-off; tau=linspace(0,T2,60); y=off+A*cos(wn*tau);
  tt=[tt t0+tau]; xx=[xx y]; t0=t0+T2; a=abs(y(end)); %#ok<AGROW>
end
fig=figure; plot(tt,xx*1000,'k'); hold on; yline(Ff/k*1000,'--'); yline(-Ff/k*1000,'--'); xlabel('t (s)'); ylabel('x (mm)'); grid on; sauver(fig,'ch03_coulomb');
% solide linéaire standard (Zener)
E0=1; E1=1; tau=1; w=logspace(-2,2,400); Es=E0+E1*(1i*w*tau)./(1+1i*w*tau); et=imag(Es)./real(Es);
[em,i]=max(et); fprintf('Zener : eta max=%.4f a w tau=%.4f (theorie %.4f a %.4f)\n',em,w(i)*tau,E1/(2*sqrt(E0*(E0+E1))),sqrt(E0/(E0+E1)));
fig=figure; yyaxis left; semilogx(w,real(Es)); ylabel('E'' / E_0'); yyaxis right; semilogx(w,et); ylabel('\eta'); xlabel('\omega \tau'); sauver(fig,'ch03_zener');
% Rayleigh : zeta = a/(2w) + b w/2 ajusté à 2 % aux fréquences 5 et 50 Hz
w1=2*pi*5; w2=2*pi*50; ab=[1/(2*w1) w1/2; 1/(2*w2) w2/2]\[0.02;0.02];
f=linspace(1,80,400); zr=ab(1)./(2*2*pi*f)+ab(2)*2*pi*f/2; [zm,i]=min(zr);
fprintf('Rayleigh a=%.5f b=%.4e zeta min=%.5f a %.2f Hz ; a 1 Hz %.4f ; a 80 Hz %.4f\n',ab(1),ab(2),zm,f(i),zr(1),zr(end));
fig=figure; plot(f,100*zr,'k'); hold on; plot([5 50],[2 2],'ko'); xlabel('f (Hz)'); ylabel('\zeta (%)'); grid on; sauver(fig,'ch03_rayleigh');
