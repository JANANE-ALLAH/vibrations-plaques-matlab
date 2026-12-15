addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
wn=2*pi; T=1; % m=1, k=wn^2
tdv=linspace(0.05,4,160); R=zeros(3,numel(tdv));
for i=1:numel(tdv)
  td=tdv(i); dt=min(td/200,T/200); t=0:dt:td+3*T;
  F=[sin(pi*t/td).*(t<=td); double(t<=td); (t/td).*(t<=td)+(t>td)];
  for j=1:3, u=newmark(1,0,wn^2,F(j,:),0,0,dt); R(j,i)=max(abs(u))*wn^2; end
end
fig=figure; plot(tdv,R(1,:),'k',tdv,R(2,:),'b',tdv,R(3,:),'r'); legend('demi-sinus','rectangle','rampe'); xlabel('t_d/T_n'); ylabel('coefficient d''amplification'); grid on; sauver(fig,'ch05_spectre');
[m1,i]=max(R(1,:)); fprintf('demi-sinus max %.4f a td/T=%.3f\n',m1,tdv(i));
for td=[0.1 0.25 0.5 1]
  [~,i]=min(abs(tdv-td)); fprintf('td/T=%.3f demi-sinus %.4f rectangle %.4f (2sin(pi td/T)=%.4f) rampe %.4f\n',tdv(i),R(1,i),R(2,i),2*sin(pi*min(tdv(i),0.5)),R(3,i));
end
% balayage à travers la résonance
z=0.02; k=wn^2; c=2*z*wn; fig=figure; hold on
for alpha=[0.002 0.02 0.1]     % Hz/s
  f0=0.5; f1=1.5; Ts=(f1-f0)/alpha; dt=0.01; t=0:dt:Ts; F=sin(2*pi*(f0*t+alpha*t.^2/2));
  u=newmark(1,c,k,F,0,0,dt)*k; [um,i]=max(abs(u)); fi=f0+alpha*t(i);
  fprintf('balayage %.3f Hz/s : amplification max %.2f a f=%.4f Hz\n',alpha,um,fi);
  [pk,loc]=findpk(abs(u)); plot(f0+alpha*t(loc),pk,'DisplayName',sprintf('%g Hz/s',alpha));
end
fprintf('regime permanent : %.2f\n',1/(2*z*sqrt(1-z^2)));
xlabel('fréquence instantanée (Hz)'); ylabel('enveloppe x k/F_0'); legend show; grid on; sauver(fig,'ch05_balayage');
function [pk,loc]=findpk(a)
loc=find(a(2:end-1)>=a(1:end-2) & a(2:end-1)>a(3:end))+1; pk=a(loc);
end
