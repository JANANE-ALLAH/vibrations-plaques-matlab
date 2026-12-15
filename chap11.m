addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
[K,M]=poutre(1,1,1,100); d=3:size(K,1); K=sparse(K(d,d)); M=sparse(M(d,d));
% itération par sous-espaces
p=4; q=8; n=size(K,1); rng(1); V=rand(n,q); lam=zeros(q,1); R=chol(K);
for it=1:100
  W=R\(R'\(M*V)); Kr=W'*K*W; Mr=W'*M*W; [Z,D]=eig((Kr+Kr')/2,(Mr+Mr')/2); [dd,i]=sort(diag(D)); Z=Z(:,i); V=W*Z;
  if max(abs(dd(1:p)-lam(1:p))./dd(1:p))<1e-10, break, end; lam=dd;
end
ex=[1.875104 4.694091 7.854757 10.995541].^2;
fprintf('sous-espaces : %d iterations, omega = %.5f %.5f %.5f %.5f (exact %.5f %.5f %.5f %.5f)\n',it,sqrt(dd(1:4)),ex);
e2=sort(eigs(K,M,4,'smallestabs')); fprintf('eigs : %.5f %.5f %.5f %.5f\n',sqrt(e2));
% amortisseur localisé en bout : modes complexes
[K,M]=poutre(1,1,1,20); d=3:size(K,1); K=K(d,d); M=M(d,d); n=size(K,1);
for c=[0.1 1 5 50]
  C=zeros(n); C(end-1,end-1)=c; A=[zeros(n) eye(n); -M\K -M\C]; s=eig(A); s=s(imag(s)>0); [~,i]=sort(imag(s)); s=s(i);
  fprintf('c=%5.1f : mode1 w=%.4f zeta=%.4f ; mode2 w=%.4f zeta=%.4f\n',c,abs(s(1)),-real(s(1))/abs(s(1)),abs(s(2)),-real(s(2))/abs(s(2)));
end
cv=logspace(-2,2,200); z=zeros(size(cv));
for i=1:numel(cv), C=zeros(n); C(end-1,end-1)=cv(i); s=eig([zeros(n) eye(n); -M\K -M\C]); s=s(imag(s)>1e-6); [~,j]=min(imag(s)); z(i)=-real(s(j))/abs(s(j)); end
[zm,j]=max(z); fprintf('amortissement max mode 1 : %.4f pour c=%.3f\n',zm,cv(j));
fig=figure; semilogx(cv,100*z,'k'); xlabel('c (amortisseur en bout)'); ylabel('\zeta_1 (%)'); grid on; sauver(fig,'ch11_amortisseur');
