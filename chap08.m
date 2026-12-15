addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
a=1; m=struct('Ec',210e9,'Em',210e9,'rhoc',7800,'rhom',7800,'nu',0.3,'n',0);
th={'CPT','FSDT','TSDT'};
fprintf('omega*a^2*sqrt(rho h/D), mode (1,1)\n');
ah=[100 20 10 5 4]; R=zeros(numel(ah),3);
for i=1:numel(ah)
  h=a/ah(i); S=sections(h,m); D=210e9*h^3/(12*0.91);
  for j=1:3, o=navier(a,a,S,1,1,th{j}); R(i,j)=o(1)*a^2*sqrt(7800*h/D); end
  fprintf('a/h=%3d  CPT %.4f FSDT %.4f TSDT %.4f\n',ah(i),R(i,:));
end
v=linspace(3,50,80); Q=zeros(numel(v),3);
for i=1:numel(v), h=a/v(i); S=sections(h,m); D=210e9*h^3/(12*0.91); for j=1:3, o=navier(a,a,S,1,1,th{j}); Q(i,j)=o(1)*sqrt(7800*h/D); end, end
fig=figure; plot(v,Q(:,1),'k--',v,Q(:,2),'b',v,Q(:,3),'r.'); legend('CPT','FSDT','TSDT','Location','southeast'); xlabel('a/h'); ylabel('\omega a^2 \surd(\rho h/D)'); grid on; sauver(fig,'ch08_theories');
h=0.01; S=sections(h,m); D=210e9*h^3/(12*0.91);
L=[]; for p=1:4, for q=1:4, o=navier(a,a,S,p,q,'CPT'); L(end+1,:)=[p q o(1)/2/pi]; end, end %#ok<AGROW>
L=sortrows(L,3); fprintf('mode (%d,%d) f=%.2f Hz\n',L(1:6,:)');
[x,y]=meshgrid(linspace(0,1,40)); fig=figure; tiledlayout(2,2,'Padding','compact'); md=[1 1;1 2;2 2;1 3];
for i=1:4, nexttile; contourf(x,y,sin(md(i,1)*pi*x).*sin(md(i,2)*pi*y),12,'LineStyle','none'); axis equal tight off; title(sprintf('(%d,%d)',md(i,:))); end
colormap(gray); sauver(fig,'ch08_modes');
