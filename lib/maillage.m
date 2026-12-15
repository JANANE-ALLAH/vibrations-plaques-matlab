function [X,T] = maillage(a,b,nx,ny)
% Maillage régulier de quadrangles à 4 noeuds.
[x,y] = ndgrid(linspace(0,a,nx+1),linspace(0,b,ny+1));
X = [x(:) y(:)];
id = reshape(1:(nx+1)*(ny+1),nx+1,ny+1);
n1 = id(1:nx,1:ny); n2 = id(2:nx+1,1:ny); n3 = id(2:nx+1,2:ny+1); n4 = id(1:nx,2:ny+1);
T = [n1(:) n2(:) n3(:) n4(:)];
end
