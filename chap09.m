addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
m=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1);
z=linspace(-0.5,0.5,400)';
fig=figure; tiledlayout(1,3,'Padding','compact'); nexttile; hold on
for n=[0.2 0.5 1 2 5], m.n=n; E=matfgm(z,1,m); plot(E/1e9,z,'DisplayName',sprintf('n=%g',n)); end
title('P-FGM'); xlabel('E (GPa)'); ylabel('z/h'); legend('Location','southeast','FontSize',7)
nexttile; hold on; for n=[0.5 1 2 5], q=m; q.n=n; q.loi='S'; plot(matfgm(z,1,q)/1e9,z); end; q=m; q.loi='E'; plot(matfgm(z,1,q)/1e9,z,'k--'); title('S-FGM et E-FGM'); xlabel('E (GPa)')
nexttile; hold on; for s=0:3, q=m; q.n=1; q.p=0.2; q.s=s; plot(matfgm(z,1,q)/1e9,z,'DisplayName',sprintf('s=%d',s)); end; title('porosité p=0,2'); xlabel('E (GPa)'); legend('Location','southeast','FontSize',7)
sauver(fig,'ch09_profils');
a=1; h=0.1; f=h*sqrt(m.rhoc/m.Ec);
fprintf('table omega_bar = w h sqrt(rho_c/E_c), a/h=10, TSDT Navier\n');
for n=[0 0.5 1 2 5 10 1e6]
  q=m; q.n=n; S=sections(h,q); o=navier(a,a,S,1,1,'TSDT'); o2=navier(a,a,S,1,1,'FSDT'); o3=navier(a,a,S,1,1,'CPT');
  zn=S.Q{2}(1,1)/S.Q{1}(1,1);
  fprintf('n=%g CPT %.5f FSDT %.5f TSDT %.5f z_neutre/h=%.4f\n',n,o3(1)*f,o2(1)*f,o(1)*f,zn/h);
end
fprintf('porosite (n=1, a/h=10, TSDT)\n');
for s=0:3
  for p=[0 0.1 0.2]
    q=m; q.n=1; q.p=p; q.s=s; S=sections(h,q); o=navier(a,a,S,1,1,'TSDT'); fprintf('s=%d p=%.1f %.5f\n',s,p,o(1)*f);
  end
end
nn=[0 0.2 0.5 1 2 3 5 7 10]; fig=figure; hold on
for p=[0 0.1 0.2 0.3], y=zeros(size(nn)); for i=1:numel(nn), q=m; q.n=nn(i); q.p=p; q.s=0; S=sections(h,q); o=navier(a,a,S,1,1,'TSDT'); y(i)=o(1)*f; end; plot(nn,y,'-o','DisplayName',sprintf('p=%g',p)); fprintf('p=%.1f s=0 : n=0 %.5f n=10 %.5f\n',p,y(1),y(end)); end
xlabel('n'); ylabel('\omega h \surd(\rho_c/E_c)'); legend show; grid on; sauver(fig,'ch09_frequences');
