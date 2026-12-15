function libres = appuis(X,a,b,nd,cas)
% cas : 'SSSS' (appui simple de Navier) ou 'CCCC' (encastrement).
n = size(X,1); fixe = false(nd,n); tol = 1e-9*max(a,b);
bx = abs(X(:,1))<tol | abs(X(:,1)-a)<tol;     % bords x = 0, a
by = abs(X(:,2))<tol | abs(X(:,2)-b)<tol;     % bords y = 0, b
if strcmp(cas,'CCCC')
  fixe(:,bx|by) = true;
elseif nd == 5            % u v w px py
  fixe([2 3 5],bx) = true;  fixe([1 3 4],by) = true;
else                      % u v w wx wy px py
  fixe([2 3 5 7],bx) = true; fixe([1 3 4 6],by) = true;
end
libres = find(~fixe(:));
end
