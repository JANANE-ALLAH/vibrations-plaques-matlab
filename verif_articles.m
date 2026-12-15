% Recalcule les valeurs des tableaux des articles [A1], [A2] et [A6] avec les
% programmes du livre (plaque carrée en appui simple, TSDT, solution de Navier).
addpath(fullfile(fileparts(mfilename('fullpath')),'lib'));
Z=struct('Ec',244.27e9,'Em',122.56e9,'rhoc',3000,'rhom',4429,'nu',(0.31+0.288)/2,'n',1);
A=struct('Ec',348.43e9,'Em',201.04e9,'rhoc',2370,'rhom',8166,'nu',(0.24+0.326)/2,'n',1);
Om=@(w,q,a,h) w*a^2/h*sqrt(q.rhom*(1-q.nu^2)/q.Em);
fprintf('A2 T1  w h sqrt(rhom/Em), a/h=5, n=1\n');
C=struct('Ec',380e9,'Em',70e9,'rhoc',3800,'rhom',2702,'nu',0.3,'n',1);
for s=[0 1], for p=[0 .1 .2], q=C; q.p=p; q.s=s; o=navier(1,1,sections(0.2,q),1,1,'TSDT'); fprintf('s=%d p=%.1f %.4f\n',s,p,o(1)*0.2*sqrt(q.rhom/q.Em)); end, end
a=.2;
fprintf('A1 T2 (a/h=8) modes 11 12 22 13\n');
for n=[0 .5 1 2 300 -1], q=Z; if n<0, q.loi='E'; else q.n=n; end; fprintf('n=%g:',n); for mn={[1 1],[1 2],[2 2],[1 3]}, fprintf(' %.3f',Om(om1(q,a,a/8,mn{1}),q,a,a/8)); end; fprintf('\n'); end
fprintf('A1 T4 E-FGM\n'); q=Z; q.loi='E'; for r=[4 8 12], fprintf('a/h=%d:',r); for mn={[1 1],[1 2],[2 2],[1 3]}, fprintf(' %.3f',Om(om1(q,a,a/r,mn{1}),q,a,a/r)); end; fprintf('\n'); end
fprintf('A6 T6/T7\n'); M={A,Z}; nom={'Si3N4','ZrO2'};
for j=1:2, for n=[.5 1 2], fprintf('%s n=%g:',nom{j},n); for r=[4 8 12], q=M{j}; q.n=n; fprintf(' %.4f',Om(om1(q,a,a/r,[1 1]),q,a,a/r)); end; fprintf('\n'); end, end
fprintf('A2 T2 (1,1) even uneven pour a/h=4 8 12\n');
for n=[.5 1 2], for p=[.1 .2 .3], fprintf('n=%g p=%.1f',n,p); for r=[4 8 12], for s=[0 1], q=Z; q.n=n; q.p=p; q.s=s; fprintf(' %.3f',Om(om1(q,a,a/r,[1 1]),q,a,a/r)); end, end, fprintf('\n'); end, end
function v=om1(q,a,h,mn), o=navier(a,a,sections(h,q),mn(1),mn(2),'TSDT'); v=o(1); end
