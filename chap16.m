addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
a=1; h=0.02; m=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1,'p',0.1,'s',1);
P=vk_modele(a,h,8,m,'CCCC',0.02); q=4e6;
fprintf('inconnues %d ; f1=%.2f Hz T1=%.4f ms ; fleche lineaire w/h=%.4f\n',numel(P.F),P.om(1)/2/pi,2e3*pi/P.om(1),q*(P.K\P.F)'*(1:numel(P.F)==P.wc)'/h);
% statique : MAN et Newton par increments
tic; [um,hist,nf]=vk_statique_man(P,q,20,1e-7); tm=toc;
r=norm(vk_etat(P,um)-q*P.F)/norm(q*P.F);
tic; u=zeros(size(um)); nn=0; for i=1:10, for it=1:30, [Fi,KT]=vk_etat(P,u); R=Fi-i/10*q*P.F; if norm(R)<1e-8*norm(q*P.F), break, end, u=u-KT\R; nn=nn+1; end, end; tn=toc;
fprintf('MAN : w/h=%.5f, %d factorisations, residu %.1e, %.2f s\n',um(P.wc)/h,nf,r,tm);
fprintf('Newton 10 increments : w/h=%.5f, %d factorisations, %.2f s\n',u(P.wc)/h,nn,tn);
fig=figure; wl=(P.K\(q*P.F)); plot([0 wl(P.wc)/h],[0 1],'k--',hist(:,2)/h,hist(:,1),'b.-'); xlim([0 wl(P.wc)/h]); xlabel('w_c/h'); ylabel('\lambda'); legend('linéaire','MAN','Location','southeast'); grid on; sauver(fig,'ch16_statique');
% dynamique : charge en échelon
T1=2*pi/P.om(1); dt=T1/50; nt=200; qd=2e6; Fd=@(t) qd*P.F;
u0=zeros(numel(P.F),1);
[t,wl]=vk_dynamique(P,Fd,dt,nt,'lineaire',u0);
tic; [~,wn,in]=vk_dynamique(P,Fd,dt,nt,'newton',u0); tN=toc;
tic; [~,wh,ih]=vk_dynamique(P,Fd,dt,nt,'hoia',u0); tH=toc;
tic; [~,wh5,ih5]=vk_dynamique(P,Fd,dt,nt,'hoia',u0,struct('maj',10)); tH5=toc;
fprintf('echelon : max w/h lineaire %.4f non lineaire %.4f ; ecart HOIA/Newton %.2e\n',max(wl)/h,max(wn)/h,max(abs(wn-wh))/max(abs(wn)));
fprintf('Newton : %d factorisations, %d corrections, %.1f s\n',in.nfact,in.ncorr,tN);
fprintf('HOIA maj=1 : %d factorisations, %d series, %.1f s\n',ih.nfact,ih.ncorr,tH);
fprintf('HOIA maj=10 : %d factorisations, %d series, %.1f s ; ecart %.2e\n',ih5.nfact,ih5.ncorr,tH5,max(abs(wn-wh5))/max(abs(wn)));
fig=figure; plot(t*1000,wl/h,'k--',t*1000,wn/h,'b',t(1:5:end)*1000,wh(1:5:end)/h,'ro'); legend('linéaire','non linéaire (Newton)','HOIA'); xlabel('t (ms)'); ylabel('w_c/h'); grid on; sauver(fig,'ch16_echelon');
% courbe dorsale : vibration libre depuis le premier mode
P0=vk_modele(a,h,8,m,'CCCC',0); [V,D]=eigs(P0.K,P0.M,1,'smallestabs'); V=V/V(P0.wc);
A=[0.05 0.2 0.4 0.6 0.8 1.0]; rap=zeros(size(A));
for i=1:numel(A)
  dt=T1/80; [t,w]=vk_dynamique(P0,@(t) 0*P0.F,dt,400,'newton',A(i)*h*V);
  j=find(w(1:end-1).*w(2:end)<0); tz=t(j)-w(j).*(t(j+1)-t(j))./(w(j+1)-w(j));
  Tn=2*(tz(end)-tz(1))/(numel(tz)-1); rap(i)=2*pi/Tn/sqrt(D);
  fprintf('amplitude w/h=%.2f : w_NL/w_L = %.4f\n',A(i),rap(i));
end
fig=figure; plot(rap,A,'ko-'); xlabel('\omega_{NL}/\omega_L'); ylabel('amplitude w_0/h'); grid on; sauver(fig,'ch16_dorsale');
