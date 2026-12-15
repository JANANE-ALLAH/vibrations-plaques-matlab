addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
m=1000; k=1e6; M=m*eye(3); K=k*[2 -1 0;-1 2 -1;0 -1 1];
[P,D]=eig(K,M); [w2,i]=sort(diag(D)); P=P(:,i); w=sqrt(w2);
for j=1:3, P(:,j)=P(:,j)/sqrt(P(:,j)'*M*P(:,j)); P(:,j)=P(:,j)*sign(P(end,j)); end
fprintf('f = %.4f %.4f %.4f Hz\n',w/2/pi); disp(P./P(end,:)); 
r=ones(3,1); G=P'*M*r; fprintf('participation %.3f %.3f %.3f ; masses modales effectives %.1f %.1f %.1f kg somme %.1f\n',G,G.^2,sum(G.^2));
fig=figure; tiledlayout(1,3,'Padding','compact'); for j=1:3, nexttile; plot([0;P(:,j)/max(abs(P(:,j)))],0:3,'ko-'); title(sprintf('f = %.2f Hz',w(j)/2/pi)); xlim([-1.1 1.1]); end; sauver(fig,'ch06_modes');
% superposition modale sous force échelon au sommet
F0=1000; t=0:0.002:2; F=zeros(3,numel(t)); F(3,:)=F0;
u=newmark(M,zeros(3),K,F,zeros(3,1),zeros(3,1),0.002);
for nm=1:3
  um=zeros(3,numel(t)); for j=1:nm, um=um+P(:,j)*(P(:,j)'*[0;0;F0]/w2(j))*(1-cos(w(j)*t)); end
  fprintf('%d mode(s) : max u3 = %.4f mm, deplacement statique modal %.4f mm\n',nm,max(um(3,:))*1000,sum(P(3,1:nm).^2./w2(1:nm)')*F0*1000);
end
fprintf('Newmark max u3 = %.4f mm, statique %.4f mm\n',max(u(3,:))*1000,[0 0 1]*(K\[0;0;F0])*1000);
% amortisseur accordé (Den Hartog), structure principale non amortie
mu=0.05; fo=1/(1+mu); zo=sqrt(3*mu/(8*(1+mu)^3)); r=linspace(0.6,1.4,4000);
resp=@(f,z) abs((f^2-r.^2+2i*z*f*r)./((1-r.^2).*(f^2-r.^2)-mu*f^2*r.^2+2i*z*f*r.*(1-r.^2-mu*r.^2)));
fig=figure; hold on
for z=[0.0 zo 0.4], plot(r,resp(fo,z),'DisplayName',sprintf('\\zeta_a=%.3f',z)); end
ylim([0 16]); xlabel('r'); ylabel('x_1 k_1/F_0'); legend show; grid on; sauver(fig,'ch06_accorde');
H=resp(fo,zo); fprintf('mu=%.2f f_opt=%.4f zeta_opt=%.4f max=%.3f sqrt(1+2/mu)=%.3f\n',mu,fo,zo,max(H),sqrt(1+2/mu));
