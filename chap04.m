addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
r=linspace(0,3,1500); z=[0.02 0.05 0.1 0.2 0.5];
fig=figure; tiledlayout(2,1,'Padding','compact'); nexttile; hold on
for zz=z, H=1./(1-r.^2+2i*zz*r); semilogy(r,abs(H),'DisplayName',sprintf('\\zeta=%g',zz)); end
set(gca,'YScale','log'); ylabel('|H|'); legend show; grid on
nexttile; hold on; for zz=z, H=1./(1-r.^2+2i*zz*r); plot(r,-angle(H)*180/pi); end; ylabel('phase (°)'); xlabel('r = \omega/\omega_n'); grid on
sauver(fig,'ch04_frf');
for zz=[0.02 0.1 0.2]
  rp=sqrt(1-2*zz^2); Hm=1/(2*zz*sqrt(1-zz^2));
  rr=linspace(0.2,1.8,400001); H=abs(1./(1-rr.^2+2i*zz*rr)); i=find(H>=max(H)/sqrt(2)); bw=rr(i(end))-rr(i(1));
  fprintf('zeta=%.2f r_pic=%.5f Hmax=%.4f H(1)=%.4f demi-puissance dr=%.5f zeta identifie=%.5f\n',zz,rp,Hm,1/(2*zz),bw,bw/(2*rp));
end
fig=figure; hold on
for zz=[0.05 0.1 0.2 0.5]
  T=abs((1+2i*zz*r)./(1-r.^2+2i*zz*r)); semilogy(r,T,'DisplayName',sprintf('\\zeta=%g',zz)); end
set(gca,'YScale','log'); xline(sqrt(2),'--','HandleVisibility','off'); xlabel('r'); ylabel('transmissibilité'); legend show; grid on; sauver(fig,'ch04_transmissibilite');
for zz=[0.05 0.2], T=abs((1+2i*zz*3)/(1-9+2i*zz*3)); fprintf('isolation r=3 zeta=%.2f T=%.4f\n',zz,T); end
% battement
wn=2*pi*10; w=2*pi*9; t=linspace(0,3,4000); x=(cos(w*t)-cos(wn*t))/(wn^2-w^2);
fig=figure; plot(t,x*wn^2,'k'); xlabel('t (s)'); ylabel('x k/F_0'); sauver(fig,'ch04_battement');
fprintf('battement periode %.3f s amplitude enveloppe %.3f\n',2*pi/abs(wn-w),2*wn^2/(wn^2-w^2));
