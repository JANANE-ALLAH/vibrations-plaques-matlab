function [Fnl,Z] = vk_terme(P,E0,Z,p,up)
% Partie non linéaire Fnl_p du terme d'ordre p de la série (p >= 2).
% Z{r} garde theta_r et N_r des ordres précédents ; up = U_p n'intervient pas.
A = P.S.Q{1}; B = P.S.Q{2}; ne = size(P.D,2); fe = zeros(20,ne);
for g = 1:4
  q = P.gp(g); t0 = E0(g).th;
  enl = zeros(3,ne);
  for r = 1:p-1
    a = Z{r}.th{g}; b = Z{p-r}.th{g};
    enl = enl + [a(1,:).*b(1,:)/2; a(2,:).*b(2,:)/2; (a(1,:).*b(2,:)+a(2,:).*b(1,:))/2];
  end
  N = A*enl; Mo = B*enl;
  H = [t0(1,:).*N(1,:) + t0(2,:).*N(3,:); t0(2,:).*N(2,:) + t0(1,:).*N(3,:)];
  for r = 1:p-1
    t = Z{r}.th{g}; n = Z{p-r}.N{g};
    H = H + [t(1,:).*n(1,:) + t(2,:).*n(3,:); t(2,:).*n(2,:) + t(1,:).*n(3,:)];
  end
  fe = fe + q.w*(q.Bm'*N + q.Bb'*Mo + q.G'*H);
end
F = accumarray(P.D(:),fe(:),[P.n 1]); Fnl = F(P.lib);
end
