function lancer(liste)
% Exécute les scripts chapitre par chapitre et garde les sorties.
d = fileparts(mfilename('fullpath'));
if ~exist(fullfile(d,'sorties'),'dir'), mkdir(fullfile(d,'sorties')); end
for i = liste
  nom = sprintf('chap%02d',i); f = fullfile(d,'sorties',[nom '.txt']);
  if exist(f,'file'), delete(f); end
  diary(f);
  try, run_script(fullfile(d,[nom '.m'])); catch e, fprintf('ERREUR : %s\n',e.getReport('basic')); end
  diary off; close all
end
end
function run_script(f)
run(f);
end
