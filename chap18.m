addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
E=210e9; nu=0.3; rho=7800; h=0.01; G=E/2/(1+nu); ks=5/6; A=h; I=h^3/12;
k=linspace(1,1000,500); cE=k*sqrt(E*I/(rho*A)); c1=zeros(size(k)); c2=c1;
for i=1:numel(k), Km=[ks*G*A*k(i)^2 ks*G*A*k(i); ks*G*A*k(i) E*I*k(i)^2+ks*G*A]; w=sqrt(sort(eig(Km,diag([rho*A rho*I])))); c1(i)=w(1)/k(i); c2(i)=w(2)/k(i); end
fprintf('c0=%.1f c_cisaillement=%.1f m/s\n',sqrt(E/rho),sqrt(ks*G/rho));
for kk=[10 100 500], i=find(k>=kk,1); fprintf('k h=%.2f : Euler %.1f Timoshenko %.1f m/s\n',k(i)*h,cE(i),c1(i)); end
fig=figure; plot(k*h,cE,'k--',k*h,c1,'b',k*h,c2,'r'); ylim([0 8000]); xlabel('k h'); ylabel('vitesse de phase (m/s)'); legend('Euler–Bernoulli','Timoshenko (flexion)','Timoshenko (cisaillement)','Location','northwest'); grid on; sauver(fig,'ch18_dispersion');
kh=linspace(0.01,pi,200); rc=sqrt(6*(1-cos(kh))./(2+cos(kh)))./kh; rl=2*sin(kh/2)./kh;
for n=[20 10 4 2], q=2*pi/n; fprintf('%2d elements par longueur d''onde : coherente %+.3f %% concentree %+.3f %%\n',n,100*(sqrt(6*(1-cos(q))/(2+cos(q)))/q-1),100*(2*sin(q/2)/q-1)); end
fig=figure; plot(kh/pi,rc,'b',kh/pi,rl,'r',kh/pi,ones(size(kh)),'k--'); xlabel('k l / \pi'); ylabel('c_{num}/c'); legend('cohérente','concentrée','exacte','Location','northwest'); grid on; sauver(fig,'ch18_dispersion_ef');
% choc : barre libre à gauche frappée par une vitesse imposée, extrémité droite fixe
L=1; ne=400; l=L/ne; c=sqrt(E/rho); v0=1; dt=l/c*0.999; nt=round(0.8*L/c/dt);
for cas=1:2
  if cas==2, dt=0.5*l/c; nt=round(0.8*L/c/dt); end
  u=zeros(ne+1,1); um=u; mm=rho*l*ones(ne+1,1); mm([1 end])=mm([1 end])/2;
  for i=1:nt
    f=zeros(ne+1,1); s=E*diff(u)/l; f(1:end-1)=f(1:end-1)+s; f(2:end)=f(2:end)-s;
    un=2*u-um+dt^2*f./mm; un(1)=v0*i*dt; un(end)=0; um=u; u=un;
  end
  s=E*diff(u)/l; sig(:,cas)=s; fprintf('dt c/l=%.3f : sigma plateau %.3f MPa (rho c v=%.3f), pic %.3f MPa\n',dt*c/l,-median(s(1:round(0.6*ne)))/1e6,rho*c*v0/1e6,-min(s)/1e6);
end
xm=((1:ne)-0.5)*l; fig=figure; plot(xm,-sig(:,2)/1e6,'r',xm,-sig(:,1)/1e6,'k'); xlabel('x (m)'); ylabel('contrainte de compression (MPa)'); legend('c \Delta t / l = 0,5','c \Delta t / l = 0,999'); grid on; sauver(fig,'ch18_choc');
