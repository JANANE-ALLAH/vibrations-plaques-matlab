function [txt,duree] = abq_lancer(nom)
% Lance Abaqus sur nom.inp (dossier courant) et rend le fichier .dat.
% Un calcul déjà fait avec le même .inp est repris sans relancer Abaqus.
inp = fileread([nom '.inp']);
if exist([nom '.fait'],'file') && strcmp(fileread([nom '.fait']),inp)
  txt = fileread([nom '.dat']); duree = str2double(fileread([nom '.duree'])); return
end
cmd = 'C:\SIMULIA\Abaqus\Commands\abaqus.bat';
tic; [st,out] = system(sprintf('"%s" job=%s interactive ask_delete=OFF',cmd,nom)); duree = toc;
if st ~= 0 || ~contains(out,'COMPLETED'), disp(out), error('Abaqus : echec de %s',nom), end
txt = fileread([nom '.dat']);
f = fopen([nom '.duree'],'w'); fprintf(f,'%.1f',duree); fclose(f);
copyfile([nom '.inp'],[nom '.fait']);
end
