function B = mhb_modele(P,H,nt)
% Matrices de l'équilibrage harmonique (harmoniques 0 à H, nt instants).
% u(t) = u0 + somme_k [uc_k cos(k w t) + us_k sin(k w t)], rangés par blocs.
if nargin < 2, H = 3; end
if nargin < 3, nt = 4*H+4; end
tau = 2*pi*(0:nt-1)'/nt; nh = 2*H+1;
T = ones(nt,nh); H1 = zeros(nh); H2 = zeros(nh);
for k = 1:H
  c = 2*k; s = c+1; T(:,c) = cos(k*tau); T(:,s) = sin(k*tau);
  H2([c s],[c s]) = k^2*eye(2); H1(c,s) = k; H1(s,c) = -k;
end
B.T = T; B.Pr = diag([1 2*ones(1,nh-1)])*T'/nt; B.nh = nh; B.nt = nt; B.H = H;
B.K = kron(speye(nh),P.K); B.M = kron(sparse(H2),P.M); B.C = kron(sparse(H1),P.C);
end
