addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
wn=2*pi; x0=1; v0=0; t=linspace(0,5,1000);
z=[0 0.05 0.2 1 2]; st={'k-','k--','b-','r-','r--'}; fig=figure; hold on
for i=1:5
  s=roots([1 2*z(i)*wn wn^2]);
  if abs(s(1)-s(2))<1e-6, x=(x0+(v0+wn*x0)*t).*exp(-wn*t);
  else, C=[1 1; s(1) s(2)]\[x0;v0]; x=real(C(1)*exp(s(1)*t)+C(2)*exp(s(2)*t)); end
  plot(t,x,st{i},'DisplayName',sprintf('\\zeta = %g',z(i)));
end
xlabel('t/T_n'); ylabel('x/x_0'); legend show; grid on; sauver(fig,'ch02_amortissement');
for zz=[0.01 0.05 0.2]
  d=2*pi*zz/sqrt(1-zz^2); fprintf('zeta=%.2f delta=%.5f approx 2pi*zeta=%.5f rapport amplitudes=%.4f cycles pour diviser par 2 : %.2f wd/wn=%.5f\n',zz,d,2*pi*zz,exp(d),log(2)/d,sqrt(1-zz^2));
end
% identification : amplitude 8.0 mm puis 2.0 mm apres 5 cycles
d=log(8/2)/5; fprintf('identification delta=%.4f zeta=%.5f\n',d,d/sqrt(4*pi^2+d^2));
