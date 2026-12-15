function [Fi,KT,E] = vk_etat(P,u)
% Forces internes, raideur tangente et état (N, theta) aux points de Gauss.
U = zeros(P.n,1); U(P.lib) = u; Ue = U(P.D); ne = size(P.D,2);
A = P.S.Q{1}; B = P.S.Q{2}; C = P.S.Q{3};
fe = zeros(20,ne); E = struct('th',{},'N',{});
for g = 1:4
  q = P.gp(g); th = q.G*Ue; k = q.Bb*Ue;
  ep = q.Bm*Ue + [th(1,:).^2/2; th(2,:).^2/2; th(1,:).*th(2,:)];
  N = A*ep + B*k; Mo = B*ep + C*k;
  H = [th(1,:).*N(1,:) + th(2,:).*N(3,:); th(2,:).*N(2,:) + th(1,:).*N(3,:)];
  fe = fe + q.w*(q.Bm'*N + q.Bb'*Mo + q.G'*H + q.Bs'*(P.As*(q.Bs*Ue)));
  E(g).th = th; E(g).N = N;
end
F = accumarray(P.D(:),fe(:),[P.n 1]); Fi = F(P.lib);
if nargout < 2, return, end
ke = zeros(400,ne);
for g = 1:4
  q = P.gp(g);
  for e = 1:ne
    t = E(g).th(:,e); Ath = [t(1) 0; 0 t(2); t(2) t(1)];
    Bt = q.Bm + Ath*q.G; n = E(g).N(:,e); Ns = [n(1) n(3); n(3) n(2)];
    k = q.w*(Bt'*A*Bt + Bt'*B*q.Bb + q.Bb'*B*Bt + q.Bb'*C*q.Bb + q.G'*Ns*q.G + q.Bs'*P.As*q.Bs);
    ke(:,e) = ke(:,e) + k(:);
  end
end
I = zeros(400,ne); J = I;
for e = 1:ne, d = P.D(:,e); I(:,e) = repmat(d,20,1); J(:,e) = kron(d,ones(20,1)); end
KT = sparse(I(:),J(:),ke(:),P.n,P.n); KT = KT(P.lib,P.lib); KT = (KT+KT')/2;
end
