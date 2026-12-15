addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
z=0.05; c=2*z; a=1; F=0.15; wv=0.4:0.02:2.4; A=zeros(2,numel(wv));
opt=odeset('RelTol',1e-7,'AbsTol',1e-9);
for sens=1:2
  y=[0;0]; if sens==1, liste=1:numel(wv); else, liste=numel(wv):-1:1; end
  for i=liste
    w=wv(i); f=@(t,y) [y(2); F*cos(w*t)-c*y(2)-y(1)-a*y(1)^3]; T=2*pi/w;
    [~,Y]=ode45(f,[0 60*T],y,opt); y=Y(end,:)'; [~,Y]=ode45(f,linspace(0,4*T,400),y,opt); A(sens,i)=max(abs(Y(:,1))); y=Y(end,:)';
  end
end
[m,i]=max(A(1,:)); fprintf('montee : max %.4f a w=%.2f ; juste apres %.4f\n',m,wv(i),A(1,i+1));
d=diff(A(2,:)); [~,j]=max(abs(d)); fprintf('descente : saut entre w=%.2f (%.4f) et w=%.2f (%.4f)\n',wv(j+1),A(2,j+1),wv(j),A(2,j));
fprintf('lineaire : max %.4f\n',F/(2*z*sqrt(1-z^2)));
am=linspace(0,2,200); fig=figure; plot(wv,A(1,:),'b.-',wv,A(2,:),'ro',sqrt(1+0.75*a*am.^2),am,'k--'); xlim([0.4 2.4]); ylim([0 2]); legend('balayage montant','balayage descendant','courbe dorsale'); xlabel('\omega'); ylabel('amplitude'); grid on; sauver(fig,'ch14_duffing');
for am=[0.5 1 2]  % periode exacte de l'oscillateur libre
  f=@(t,y) [y(2); -y(1)-y(1)^3]; ev=odeset(opt,'Events',@evt); [~,~,te]=ode45(f,[0 40],[am;0],ev); te=te(te>0.5); T=te(1);
  fprintf('A=%.1f w exact=%.5f equilibrage 1 harmonique=%.5f\n',am,2*pi/T,sqrt(1+0.75*am^2));
end
function [v,fin,dir] = evt(~,y)
v = y(2); fin = 0; dir = -1;
end
