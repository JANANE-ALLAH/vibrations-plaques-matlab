addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% Lame encastrée portant une masse en bout : modèle à un degré de liberté
E=210e9; rho=7800; L=0.5; b=0.03; h=0.005; mt=0.5;
I=b*h^3/12; A=b*h; k=3*E*I/L^3; mb=rho*A*L; meq=mt+33/140*mb;
wn=sqrt(k/meq); fprintf('I=%.4e k=%.1f N/m mb=%.3f kg meq=%.4f kg wn=%.3f rad/s f=%.3f Hz T=%.4f s\n',I,k,mb,meq,wn,wn/2/pi,2*pi/wn);
fprintf('sans masse de la lame : f=%.3f Hz ; avec toute la masse : f=%.3f Hz\n',sqrt(k/mt)/2/pi,sqrt(k/(mt+mb))/2/pi);
[K,M]=poutre(L,E*I,rho*A,20); M(end-1,end-1)=M(end-1,end-1)+mt; d=3:size(K,1);
f=sqrt(sort(eig(K(d,d),M(d,d))))/2/pi; fprintf('MEF 20 elements : f1=%.4f Hz f2=%.2f Hz\n',f(1),f(2));
t=linspace(0,0.6,1200); x0=0.01; x=x0*cos(wn*t);
fig=figure; plot(t,x*1000,'k'); xlabel('t (s)'); ylabel('x (mm)'); grid on; sauver(fig,'ch01_reponse');
fprintf('vmax=%.4f m/s amax=%.2f m/s2 energie=%.5f J\n',x0*wn,x0*wn^2,0.5*k*x0^2);
