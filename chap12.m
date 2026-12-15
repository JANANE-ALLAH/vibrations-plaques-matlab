addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
a=1; m=struct('Ec',210e9,'Em',210e9,'rhoc',7800,'rhom',7800,'nu',0.3,'n',0);
fprintf('verrouillage, 8x8, f1 adimensionnelle (exact CPT 19.739)\n');
for ah=[10 100 1000]
  h=a/ah; S=sections(h,m); D=210e9*h^3/(12*0.91); [X,T]=maillage(a,a,8,8); ap=appuis(X,a,a,5,'SSSS'); v=zeros(1,3); sc={'complet','reduit','mitc'};
  for j=1:3, [K,M]=assembler_plaque(X,T,S,'mindlin',5/6,sc{j}); o=modes(K,M,ap,1); v(j)=o*a^2*sqrt(7800*h/D); end
  fprintf('a/h=%4d complet %.3f reduit %.3f mitc %.3f\n',ah,v);
end
% convergence FGM poreux
m=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1,'p',0.1,'s',1);
h=0.1; S=sections(h,m); f=h*sqrt(m.rhoc/m.Ec); o=navier(a,a,S,1,1,'TSDT'); o2=navier(a,a,S,1,1,'FSDT'); o12=navier(a,a,S,1,2,'TSDT');
fprintf('Navier TSDT %.5f FSDT %.5f mode(1,2) TSDT %.5f\n',o(1)*f,o2(1)*f,o12(1)*f);
N=[4 8 16 24]; E=zeros(numel(N),2);
for i=1:numel(N)
  [X,T]=maillage(a,a,N(i),N(i));
  [K,M]=assembler_plaque(X,T,S,'mindlin'); w=modes(K,M,appuis(X,a,a,5,'SSSS'),2);
  [K2,M2]=assembler_plaque(X,T,S,'tsdt'); w2=modes(K2,M2,appuis(X,a,a,7,'SSSS'),2);
  E(i,:)=100*abs([w(1)/o2(1)-1, w2(1)/o(1)-1]);
  fprintf('n=%2d MITC4 %.5f %.5f   TSDT %.5f %.5f\n',N(i),w(1:2)*f,w2(1:2)*f);
end
fig=figure; loglog(N,E,'o-'); legend('MITC4 (réf. Navier FSDT)','TSDT 7 ddl (réf. Navier TSDT)'); xlabel('éléments par côté'); ylabel('erreur sur f_1 (%)'); grid on; sauver(fig,'ch12_convergence');
fprintf('plaque encastree 16x16 TSDT, a/h=10\n');
[X,T]=maillage(a,a,16,16); ap=appuis(X,a,a,7,'CCCC');
for n=[0 1 5]
  for p=[0 0.1 0.2]
    q=m; q.n=n; q.p=p; S=sections(h,q); [K,M]=assembler_plaque(X,T,S,'tsdt'); w=modes(K,M,ap,1); fprintf('n=%g p=%.1f %.5f\n',n,p,w*f);
  end
end
q=m; q.p=0; S=sections(h,q); [K,M]=assembler_plaque(X,T,S,'tsdt'); [w,P]=modes(K,M,ap,4);
fig=figure; tiledlayout(2,2,'Padding','compact'); xx=reshape(X(:,1),17,17); yy=reshape(X(:,2),17,17);
for i=1:4, nexttile; W=reshape(P(3:7:end,i),17,17); surf(xx,yy,W/max(abs(W(:)))); view(-35,35); title(sprintf('f = %.0f Hz',w(i)/2/pi)); axis tight; end; colormap(gray); sauver(fig,'ch12_modes');
