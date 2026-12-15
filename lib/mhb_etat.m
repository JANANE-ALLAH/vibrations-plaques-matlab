function [Fnl,E,KT] = mhb_etat(P,B,U)
% Partie non linéaire des forces internes projetée sur les harmoniques,
% état aux points de Gauss (pentes th, efforts de membrane N) et tangente.
ne = size(P.D,2); n1 = P.n1; V = reshape(U,n1,B.nh)*B.T.';
W = zeros(P.n,B.nt); W(P.lib,:) = V; Ue = reshape(W(P.D(:),:),28,[]);
fe = zeros(28,ne*B.nt); Dm = P.Dm;
for g = 1:4
  q = P.gp(g); th = q.G*Ue;
  enl = [th(1,:).^2/2; th(2,:).^2/2; th(1,:).*th(2,:)];
  el = q.L*Ue;
  N = Dm(1:3,:)*el + Dm(1:3,1:3)*enl;
  fe = fe + q.w*(q.L.'*(Dm(:,1:3)*enl) + ...
       q.G.'*[th(1,:).*N(1,:) + th(2,:).*N(3,:); th(2,:).*N(2,:) + th(1,:).*N(3,:)]);
  E(g).th = th; E(g).N = N; %#ok<AGROW>
end
Fnl = mhb_projeter(P,B,fe);
if nargout < 3, return, end
W2 = zeros(B.nt,B.nh^2);                  % poids de projection des blocs
for i = 1:B.nh
  for j = 1:B.nh, W2(:,(j-1)*B.nh+i) = B.Pr(i,:).'.*B.T(:,j); end
end
nd = 28*B.nh; V1 = zeros(nd*nd,ne); I = V1; J = V1;
loc = reshape(1:nd,28,B.nh);
for e = 1:ne
  kt = zeros(784,B.nt);
  for g = 1:4
    q = P.gp(g); L = q.L; G = q.G;
    for k = 1:B.nt
      c = (k-1)*ne + e; t = E(g).th(:,c); n = E(g).N(:,c);
      Bn = [t(1) 0; 0 t(2); t(2) t(1)]*G;
      X = L.'*(Dm(:,1:3)*Bn);
      k1 = X + X.' + Bn.'*Dm(1:3,1:3)*Bn + G.'*[n(1) n(3); n(3) n(2)]*G;
      kt(:,k) = kt(:,k) + q.w*k1(:);
    end
  end
  kb = reshape(kt*W2,28,28,B.nh,B.nh);
  ke = reshape(permute(kb,[1 3 2 4]),nd,nd);
  d = P.D(:,e);
  dd = zeros(nd,1); for i = 1:B.nh, dd(loc(:,i)) = d + (i-1)*P.n; end
  V1(:,e) = ke(:); I(:,e) = repmat(dd,nd,1); J(:,e) = kron(dd,ones(nd,1));
end
KT = sparse(I(:),J(:),V1(:),P.n*B.nh,P.n*B.nh);
lib = reshape(P.lib(:) + (0:B.nh-1)*P.n,[],1);
KT = KT(lib,lib);
end
