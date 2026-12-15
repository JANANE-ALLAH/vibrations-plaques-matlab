function z = vk_range(P,E0,u,p,Z)
% Calcule theta_p et N_p complets (partie linéaire + non linéaire) pour u = U_p.
U = zeros(P.n,1); U(P.lib) = u; Ue = U(P.D); A = P.S.Q{1}; B = P.S.Q{2};
for g = 1:4
  q = P.gp(g); th = q.G*Ue; t0 = E0(g).th;
  ep = q.Bm*Ue + [t0(1,:).*th(1,:); t0(2,:).*th(2,:); t0(1,:).*th(2,:)+t0(2,:).*th(1,:)];
  for r = 1:p-1
    a = Z{r}.th{g}; b = Z{p-r}.th{g};
    ep = ep + [a(1,:).*b(1,:)/2; a(2,:).*b(2,:)/2; (a(1,:).*b(2,:)+a(2,:).*b(1,:))/2];
  end
  z.th{g} = th; z.N{g} = A*ep + B*(q.Bb*Ue);
end
end
