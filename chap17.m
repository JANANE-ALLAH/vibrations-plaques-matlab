addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
rng(3); m=1; wn=2*pi*5; z=0.02; k=m*wn^2; c=2*z*wn*m; S0=1; dt=1/500; N=2e6;
F=sqrt(2*pi*S0/dt)*randn(1,N); A=[0 1; -k/m -c/m]; Ad=expm(A*dt); Bd=A\((Ad-eye(2))*[0;1/m]);
num=[0 1 0]*0; [b,a]=deal([],[]); %#ok<ASGLU>
y=zeros(2,1); u=zeros(1,N); for i=1:N, y=Ad*y+Bd*F(i); u(i)=y(1); end
u=u(5000:end); th=pi*S0/(c*k); fprintf('variance simulee %.5e theorie %.5e ecart %.2f %%\n',var(u),th,100*(var(u)/th-1));
s=sqrt(th); fprintf('ecart-type %.4e ; fraction |u|>3 sigma %.4f %% (Gauss 0.270 %%)\n',s,100*mean(abs(u)>3*s));
fig=figure; t=(0:2999)*dt; plot(t,u(1:3000)/s,'k'); yline(3,'--'); yline(-3,'--'); xlabel('t (s)'); ylabel('u/\sigma'); sauver(fig,'ch17_signal');
fig=figure; histogram(u/s,80,'Normalization','pdf'); hold on; x=linspace(-4,4,200); plot(x,exp(-x.^2/2)/sqrt(2*pi),'k'); xlabel('u/\sigma'); ylabel('densité'); sauver(fig,'ch17_histogramme');
% plaque FGM sous pression aléatoire uniforme (bruit blanc)
mt=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1); Se=sections(0.01,mt); [X,T]=maillage(1,1,10,10);
[K,M]=assembler_plaque(X,T,Se,'mindlin'); lb=appuis(X,1,1,5,'SSSS'); [om,P]=modes(K,M,lb,30);
[~,~,gp]=elem_mindlin(X(T(1,:),:),Se); F=zeros(size(X,1)*5,1); for e=1:size(T,1), d=reshape((T(e,:)-1)*5+(1:5)',[],1); for g=1:4, F(d(3:5:end))=F(d(3:5:end))+gp(g).w*gp(g).N'; end, end
[~,ic]=min(vecnorm(X-0.5,2,2)); iw=5*(ic-1)+3; G=P'*F; zt=0.02; f=linspace(1,600,12000); w=2*pi*f;
H=zeros(size(w)); Sp=1; for j=1:30, H=H+P(iw,j)*G(j)./(om(j)^2-w.^2+2i*zt*om(j)*w); end
Sw=abs(H).^2*Sp; rms=sqrt(2*trapz(w,Sw)); H1=P(iw,1)*G(1)./(om(1)^2-w.^2+2i*zt*om(1)*w); r1=sqrt(2*trapz(w,abs(H1).^2*Sp));
fprintf('plaque : f1=%.2f Hz ; rms w centre (S_p=1 Pa^2 s/rad) = %.4e m ; 1 mode = %.4e m\n',om(1)/2/pi,rms,r1);
fig=figure; semilogy(f,Sw,'k'); xlabel('f (Hz)'); ylabel('S_w (m^2 s/rad)'); grid on; sauver(fig,'ch17_dsp');
