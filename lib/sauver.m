function sauver(fig,nom,haut)
% Enregistre la figure en PDF vectoriel (haut en cm) : dans livre/figures s'il
% existe à côté du dossier des codes, sinon dans figures/.
if nargin < 3, haut = 8; end
racine = fileparts(fileparts(mfilename('fullpath')));
d = fullfile(fileparts(racine),'livre','figures');
if ~exist(d,'dir'), d = fullfile(racine,'figures'); if ~exist(d,'dir'), mkdir(d); end, end
set(fig,'Units','centimeters','Position',[2 2 13 haut],'Color','w');
set(findall(fig,'-property','FontSize'),'FontSize',9);
for ax = findall(fig,'Type','axes')', ax.Toolbar.Visible = 'off'; end
exportgraphics(fig,fullfile(d,[nom '.pdf']),'ContentType','vector');
close(fig);
end
