function abq_inp(nom,a,h,mat,n,ab,q,type,opt)
% Écrit un fichier .inp : plaque FGM en appui simple, coques S4, stratifié.
% type : 'freq' (modes + balayage harmonique linéaire), 'temps' ou 'statique'
% (les deux derniers en grands déplacements, NLGEOM).
ncouches = 20; dz = h/ncouches; z = -h/2 + dz*((1:ncouches)-0.5);
[E,nu,rho] = matfgm(z,h,mat);
f = fopen([nom '.inp'],'w'); p = @(varargin) fprintf(f,varargin{:});
p('*Heading\nplaque FGM SSSS\n*Node\n');
id = @(i,j) (j-1)*(n+1) + i;
for j = 1:n+1
  for i = 1:n+1, p('%d, %.10g, %.10g, 0.\n',id(i,j),(i-1)*a/n,(j-1)*a/n); end
end
p('*Element, type=S4, elset=TOUT\n');
for j = 1:n
  for i = 1:n, p('%d, %d, %d, %d, %d\n',(j-1)*n+i,id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1)); end
end
p('*Nset, nset=BX\n'); liste(f,[id(1,1:n+1) id(n+1,1:n+1)]);
p('*Nset, nset=BY\n'); liste(f,[id(1:n+1,1) id(1:n+1,n+1)]);
p('*Nset, nset=CENTRE\n%d\n',id(n/2+1,n/2+1));
p('*Nset, nset=TEMOIN\n%d\n',id(n/4+1,round(n/10)+1));    % point (a/4, a/10)
p('*Shell Section, elset=TOUT, composite\n');
for k = 1:ncouches, p('%.10g, 3, M%d\n',dz,k); end
for k = 1:ncouches
  p('*Material, name=M%d\n*Elastic\n%.10g, %.3g\n*Density\n%.10g\n',k,E(k),nu(k),rho(k));
  p('*Damping, alpha=%.10g, beta=%.10g\n',ab(1),ab(2));
end
p('*Boundary\nBX, 2, 4\nBY, 1, 1\nBY, 3, 3\nBY, 5, 5\n');
if strcmp(type,'statique')
  p('*Step, nlgeom=YES\n*Static\n0.1, 1.\n*Dload\nTOUT, P, %.10g\n',q);
  p('*Output, field, frequency=0\n*Node Print, nset=CENTRE, frequency=1\nU3\n*End Step\n');
elseif strcmp(type,'freq')
  p('*Step\n*Frequency, eigensolver=Lanczos\n8\n*Node Print, nset=TEMOIN\nU3\n*End Step\n');
  p('*Step, perturbation\n*Steady State Dynamics, direct, friction damping=NO, frequency scale=LINEAR\n');
  p('%.8g, %.8g, %d, 1.\n',opt.f(1),opt.f(2),opt.f(3));
  p('*Dload\nTOUT, P, %.10g\n*Node Print, nset=CENTRE\nU3\n*End Step\n',q);
else
  dt = 2*pi/opt.w/opt.npas; T = opt.nper*2*pi/opt.w;
  p('*Amplitude, name=COS, definition=PERIODIC\n1, %.10g, 0., 0.\n1., 0.\n',opt.w);
  p('*Step, nlgeom=YES, inc=100000\n*Dynamic, alpha=0., direct\n%.10g, %.10g\n',dt,T);
  p('*Dload, amplitude=COS\nTOUT, P, %.10g\n',q);
  p('*Output, field, frequency=0\n*Node Print, nset=CENTRE, frequency=1\nU3\n*End Step\n');
end
fclose(f);
end
function liste(f,v)
for k = 1:numel(v), fprintf(f,'%d,\n',v(k)); end
end
