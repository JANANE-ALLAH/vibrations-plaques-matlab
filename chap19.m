addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
base=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'s',0);
rng(7); Ntr=600; Nte=300;
gen=@(N,nmin,nmax) [nmin+(nmax-nmin)*rand(N,1), 0.2*rand(N,1), 5+45*rand(N,1)];
Xtr=gen(Ntr,0,10); Xte=gen(Nte,0,10); Xex=gen(200,10,20);
tic; Ytr=calc(Xtr,base); Yte=calc(Xte,base); Yex=calc(Xex,base); tg=toc; fprintf('donnees : %d calculs en %.1f s (%.2f ms par calcul)\n',Ntr+Nte+200,tg,1000*tg/(Ntr+Nte+200));
mx=mean(Xtr); sx=std(Xtr); my=mean(Ytr); sy=std(Ytr); Z=((Xtr-mx)./sx)'; t=((Ytr-my)./sy)';
nh=10; tailles=[3 nh nh 1];
np=sum(tailles(2:end).*(tailles(1:end-1)+1)); w=0.5*randn(np,1); mu=1e-2;
[y,J]=reseau(w,Z,tailles); r=y-t;
for it=1:300
  dw=-(J'*J+mu*eye(np))\(J'*r'); [y2,J2]=reseau(w+dw,Z,tailles); r2=y2-t;
  if sum(r2.^2)<sum(r.^2), w=w+dw; J=J2; r=r2; mu=mu/3; else, mu=mu*4; end
  if mu>1e8, break, end
end
pred=@(X) reseau(w,((X-mx)./sx)',tailles)'*sy+my;
err=@(Y,P) [100*mean(abs(P-Y)./Y), 100*max(abs(P-Y)./Y)];
fprintf('reseau %d parametres, %d iterations\n',np,it);
e=err(Ytr,pred(Xtr)); fprintf('apprentissage : moyenne %.4f %% max %.3f %%\n',e);
e=err(Yte,pred(Xte)); fprintf('test : moyenne %.4f %% max %.3f %%\n',e);
e=err(Yex,pred(Xex)); fprintf('extrapolation n de 10 a 20 : moyenne %.3f %% max %.3f %%\n',e);
for deg=[3 5]
  B=@(X) polyb((X-mx)./sx,deg); cf=B(Xtr)\Ytr; e=err(Yte,B(Xte)*cf); e2=err(Yex,B(Xex)*cf);
  fprintf('polynome degre %d (%d coefficients) : test %.4f %% max %.3f %% ; extrapolation %.3f %% max %.3f %%\n',deg,numel(cf),e,e2);
end
P=pred(Xte); fig=figure; plot(Yte,P,'k.'); hold on; plot(pred(Xex),Yex,'r.'); plot(xlim,xlim,'k-'); xlabel('fréquence calculée'); ylabel('fréquence prédite'); legend('test','extrapolation','Location','northwest'); grid on; sauver(fig,'ch19_reseau');
q=base; q.n=1; S=sections(0.1,q); [Xm,T]=maillage(1,1,16,16); tic; [K,M]=assembler_plaque(Xm,T,S,'tsdt'); modes(K,M,appuis(Xm,1,1,7,'SSSS'),1); tf=toc; tic; for i=1:100, pred([1 0.1 10]); end; tp=toc/100;
fprintf('EF TSDT 16x16 : %.2f s ; reseau : %.2e s\n',tf,tp);
function Y=calc(X,base)
Y=zeros(size(X,1),1);
for i=1:size(X,1)
  q=base; q.n=X(i,1); q.p=X(i,2); h=1/X(i,3); S=sections(h,q); o=navier(1,1,S,1,1,'TSDT'); Y(i)=o(1)*sqrt(q.rhoc/q.Ec)/h;
end
end
function [y,J]=reseau(w,X,t)
N=size(X,2); nl=numel(t)-1; k=0; a={X}; W={}; 
for l=1:nl
  nw=t(l+1)*t(l); W{l}=reshape(w(k+(1:nw)),t(l+1),t(l)); b=w(k+nw+(1:t(l+1))); k=k+nw+t(l+1);
  z=W{l}*a{l}+b; if l<nl, a{l+1}=tanh(z); else, a{l+1}=z; end
end
y=a{end}; if nargout<2, return, end
J=zeros(N,numel(w)); d=ones(1,N); idx=numel(w);
for l=nl:-1:1
  nb=t(l+1); nw=t(l+1)*t(l); ib=idx-nb+(1:nb); iw=idx-nb-nw+(1:nw); idx=idx-nb-nw;
  J(:,ib)=d';
  for j=1:t(l), J(:,iw((j-1)*nb+(1:nb)))=(d.*a{l}(j,:))'; end
  if l>1, d=(W{l}'*d).*(1-a{l}.^2); end
end
end
function B=polyb(Z,deg)
B=[];
for i=0:deg, for j=0:deg-i, for k=0:deg-i-j, B(:,end+1)=Z(:,1).^i.*Z(:,2).^j.*Z(:,3).^k; end, end, end %#ok<AGROW>
end
