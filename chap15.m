addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
k=1; m=1; c=0.1; k3=1;
L1=zeros(4,5); L1(1,1)=k; L1(2,2)=k; L1(3,3)=1; L1(4,4)=1;
Q=@(X,Y) [-m*X(4)*Y(1)+c*X(5)*Y(2)+0.75*k3*X(3)*Y(1); -m*X(4)*Y(2)-c*X(5)*Y(1)+0.75*k3*X(3)*Y(2); -(X(1)*Y(1)+X(2)*Y(2)); -X(5)*Y(5)];
courbes={}; fig=figure; hold on
for F=[0.02 0.05 0.15 0.3]
  L0=[-F;0;0;0]; w=0.2; X=[F;0;F^2;w^2;w];
  for it=1:30, R=L0+L1*X+Q(X,X); J=zeros(4,5); for j=1:5, e=zeros(5,1); e(j)=1; J(:,j)=L1(:,j)+Q(X,e)+Q(e,X); end; X(1:4)=X(1:4)-J(:,1:4)\R; end
  [Xs,info]=man_quad(L0,L1,Q,X,struct('ordre',20,'eps',1e-10,'pas',300,'stop',@(X) X(5)>2.6));
  A=sqrt(Xs(1,:).^2+Xs(2,:).^2); plot(Xs(5,:),A,'DisplayName',sprintf('F = %g',F));
  dw=diff(Xs(5,:)); ret=find(dw(1:end-1).*dw(2:end)<0)+1; [am,i]=max(A);
  fprintf('F=%.2f : %d pas, residu max %.1e, amplitude max %.4f a w=%.4f ; points limites w =',F,info.pas,max(info.res),am,Xs(5,i)); fprintf(' %.4f',Xs(5,ret)); fprintf('\n');
end
am=linspace(0,2.2,200); plot(sqrt(1+0.75*am.^2),am,'k--','DisplayName','dorsale'); xlim([0.2 2.6]); xlabel('\omega'); ylabel('amplitude'); legend('Location','northwest'); grid on; sauver(fig,'ch15_frf_man');
% influence de l'ordre de troncature
F=0.15; L0=[-F;0;0;0]; w=0.2; X0=[F;0;F^2;w^2;w];
for it=1:30, R=L0+L1*X0+Q(X0,X0); J=zeros(4,5); for j=1:5, e=zeros(5,1); e(j)=1; J(:,j)=L1(:,j)+Q(X0,e)+Q(e,X0); end; X0(1:4)=X0(1:4)-J(:,1:4)\R; end
for N=[5 10 15 20 30]
  [~,info]=man_quad(L0,L1,Q,X0,struct('ordre',N,'eps',1e-10,'pas',2000,'stop',@(X) X(5)>2.6));
  fprintf('ordre %2d : %4d pas, residu max %.1e\n',N,info.pas,max(info.res));
end
% verification temporelle aux trois solutions pour w=1.3
opt=odeset('RelTol',1e-9,'AbsTol',1e-11); [Xs,~]=man_quad(L0,L1,Q,X0,struct('ordre',20,'eps',1e-10,'pas',300,'stop',@(X) X(5)>2.6));
i=find((Xs(5,1:end-1)-1.3).*(Xs(5,2:end)-1.3)<0);
for q=i
  s=(1.3-Xs(5,q))/(Xs(5,q+1)-Xs(5,q)); X=Xs(:,q)+s*(Xs(:,q+1)-Xs(:,q));
  for it=1:20, R=L0+L1*X+Q(X,X); J=zeros(4,5); for j=1:5, e=zeros(5,1); e(j)=1; J(:,j)=L1(:,j)+Q(X,e)+Q(e,X); end; X(1:4)=X(1:4)-J(:,1:4)\R; end
  f=@(t,y) [y(2); F*cos(1.3*t)-c*y(2)-y(1)-y(1)^3]; T=2*pi/1.3; y0=[X(1); X(2)*1.3];
  [~,Y]=ode45(f,linspace(0,T,2),y0,opt); [~,Y]=ode45(f,linspace(0,T,400),y0,opt);
  Phi=zeros(2); for j=1:2, d=zeros(2,1); d(j)=1e-6; [~,Z]=ode45(f,[0 T/2 T],y0+d,opt); [~,Z0]=ode45(f,[0 T/2 T],y0,opt); Phi(:,j)=(Z(end,:)-Z0(end,:))'/1e-6; end
  fprintf('w=1.3 : amplitude MAN %.4f, temporelle (1 periode) %.4f, |multiplicateurs de Floquet| %.3f %.3f\n',hypot(X(1),X(2)),max(abs(Y(:,1))),abs(eig(Phi)));
end
