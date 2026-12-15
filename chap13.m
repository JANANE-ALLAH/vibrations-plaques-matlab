addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
% stabilité des différences centrées
w=2*pi; for s=[0.99 1.01]*2
  dt=s/w; u0=1; um=u0-0.5*dt^2*w^2*u0; u=[u0 um]; up=u0; for i=2:400, un=2*u(end)-up-dt^2*w^2*u(end); up=u(end); u(end+1)=un; end
  fprintf('w dt=%.2f : max |u| sur 400 pas = %.3g\n',s,max(abs(u))); end
% allongement de période de Newmark
T=1; fprintf('dt/T : allongement mesure (theorie)\n');
for r=[0.05 0.1 0.2]
  dt=r*T; th=2*atan(pi*r); Tn=2*pi*dt/th; fprintf('dt/T=%.2f allongement %.3f %%\n',r,100*(Tn/T-1));
  t=0:dt:20; u=newmark(1,0,(2*pi)^2,zeros(1,numel(t)),1,0,dt); j=find(u(1:end-1).*u(2:end)<0); tz=t(j)-u(j).*(t(j+1)-t(j))./(u(j+1)-u(j));
  fprintf('   mesure %.3f %%\n',100*(2*(tz(end)-tz(1))/(numel(tz)-1)/T-1));
end
% charge mobile sur poutre en appui simple
L=20; EI=2e9; rA=2000; P=1e4; ne=20; [K,M]=poutre(L,EI,rA,ne); d=setdiff(1:2*ne+2,[1 2*ne+1]); K=K(d,d); M=M(d,d);
w1=(pi/L)^2*sqrt(EI/rA); vcr=w1*L/pi; fprintf('w1=%.3f rad/s f1=%.3f Hz v_cr=%.2f m/s\n',w1,w1/2/pi,vcr);
wst=P*L^3/(48*EI); al=0:0.025:2; A=zeros(size(al)); l=L/ne; mil=find(d==ne+1);
for i=1:numel(al)
  if al(i)==0, A(i)=1; continue, end
  v=al(i)*vcr; dt=min(L/v/600,2*pi/w1/100); t=0:dt:L/v+2*pi/w1; F=zeros(2*ne+2,numel(t));
  for k=1:numel(t)
    x=v*t(k); if x>L, continue, end; e=min(floor(x/l)+1,ne); s=x/l-(e-1);
    F(2*e-1:2*e+2,k)=P*[1-3*s^2+2*s^3; l*(s-2*s^2+s^3); 3*s^2-2*s^3; l*(-s^2+s^3)];
  end
  u=newmark(M,0*M,K,F(d,:),zeros(numel(d),1),zeros(numel(d),1),dt); A(i)=max(abs(u(mil,:)))/wst;
end
[m,i]=max(A); fprintf('amplification max %.4f a v/vcr=%.3f ; v/vcr=0.5 : %.4f ; 1.0 : %.4f ; 2.0 : %.4f\n',m,al(i),A(al==0.5),A(al==1),A(end));
fig=figure; plot(al,A,'k'); xlabel('v / v_{cr}'); ylabel('w_{max} / w_{statique}'); grid on; sauver(fig,'ch13_charge_mobile');
% plaque FGM sous charge en échelon : facteur dynamique
m=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1); S=sections(0.02,m); [X,Te]=maillage(1,1,8,8);
[K,M]=assembler_plaque(X,Te,S,'mindlin'); lb=appuis(X,1,1,5,'SSSS'); K=K(lb,lb); M=M(lb,lb);
F=zeros(size(X,1)*5,1); [~,~,gp]=elem_mindlin(X(Te(1,:),:),S); for e=1:size(Te,1), dd=reshape((Te(e,:)-1)*5+(1:5)',[],1); for g=1:4, F(dd(3:5:end))=F(dd(3:5:end))+gp(g).w*gp(g).N'; end, end
F=F(lb)*1e5; c=find(lb==5*(41-1)+3); ws=K\F; o=sqrt(eigs(K,M,1,'smallestabs')); T1=2*pi/o; dt=T1/100; t=0:dt:6*T1;
u=newmark(M,0*M,K,repmat(F,1,numel(t)),0*F,0*F,dt); fprintf('plaque : T1=%.3f ms w_st=%.4f mm facteur dynamique %.4f\n',T1*1000,ws(c)*1000,max(u(c,:))/ws(c));
fig=figure; plot(t/T1,u(c,:)/ws(c),'k'); xlabel('t/T_1'); ylabel('w/w_{st}'); grid on; sauver(fig,'ch13_echelon');
