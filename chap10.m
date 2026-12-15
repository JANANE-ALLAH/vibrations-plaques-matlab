addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
fprintf('barre encastree-libre : erreur relative (%%) sur f1, f3\n'); 
for ne=[4 8 16 32]
  l=1/ne; K=zeros(ne+1); Mc=K; Ml=K;
  for e=1:ne, d=e:e+1; K(d,d)=K(d,d)+[1 -1;-1 1]/l; Mc(d,d)=Mc(d,d)+l/6*[2 1;1 2]; Ml(d,d)=Ml(d,d)+l/2*eye(2); end
  d=2:ne+1; ex=(2*(1:4)'-1)*pi/2;
  wc=sqrt(sort(eig(K(d,d),Mc(d,d)))); wl=sqrt(sort(eig(K(d,d),Ml(d,d))));
  fprintf('ne=%2d coherente %+.3f %+.3f   concentree %+.3f %+.3f   moyenne %+.4f\n',ne,100*(wc([1 3])./ex([1 3])-1),100*(wl([1 3])./ex([1 3])-1),100*(sqrt(min(eig(K(d,d),(Mc(d,d)+Ml(d,d))/2)))/ex(1)-1));
end
fprintf('poutre appuyee : erreur (%%) f1 f3\n'); N=[2 4 8 16]; er=zeros(numel(N),2);
for i=1:numel(N)
  ne=N(i); d=setdiff(1:2*ne+2,[1 2*ne+1]); ex=((1:3)'*pi).^2;
  [K,M]=poutre(1,1,1,ne); wc=sqrt(sort(eig(K(d,d),M(d,d))));
  [K,M]=poutre(1,1,1,ne,'concentree'); wl=sqrt(sort(real(eig(K(d,d),M(d,d)))));
  er(i,:)=100*[wc(1)/ex(1)-1, wl(1)/ex(1)-1];
  fprintf('ne=%2d coherente %+.5f %+.5f concentree %+.5f %+.5f\n',ne,100*(wc([1 3])./ex([1 3])-1),100*(wl([1 3])./ex([1 3])-1));
end
fig=figure; loglog(N,abs(er),'o-'); legend('cohérente','concentrée'); xlabel('nombre d''éléments'); ylabel('|erreur| sur f_1 (%)'); grid on; sauver(fig,'ch10_convergence');
