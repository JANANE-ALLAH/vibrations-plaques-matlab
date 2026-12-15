function [u,hist,nfact] = vk_statique_man(P,q,ordre,eps_)
% Équilibre Fint(u) = lambda*q*F par la MAN ; lambda de 0 à 1.
F = q*P.F; u = zeros(numel(F),1); lam = 0; hist = [0 0]; nfact = 0;
s = norm(P.K\F);                              % échelle des déplacements
while lam < 1-1e-10
  [~,KT,E0] = vk_etat(P,u); d = decomposition(KT); nfact = nfact+1;
  uh = d\F; l1 = 1/sqrt(1+(uh'*uh)/s^2); u1 = l1*uh;
  Up = zeros(numel(u),ordre); L = zeros(1,ordre); Up(:,1) = u1; L(1) = l1;
  Z = {vk_range(P,E0,u1,1,{})};
  for p = 2:ordre
    [Fnl,Z] = vk_terme(P,E0,Z,p);
    unl = d\(-Fnl); L(p) = -l1*(unl'*u1)/s^2; Up(:,p) = L(p)/l1*u1 + unl;
    Z{p} = vk_range(P,E0,Up(:,p),p,Z);
  end
  amax = (eps_*norm(Up(:,1))/norm(Up(:,ordre)))^(1/(ordre-1));
  if lam + L*(amax.^(1:ordre)') > 1         % atteindre exactement lambda = 1
    amax = fzero(@(a) lam + L*(a.^(1:ordre)') - 1,[0 amax]);
  end
  for k = 1:5
    a = amax*k/5; hist(end+1,:) = [lam + L*(a.^(1:ordre)'), u(P.wc) + Up(P.wc,:)*(a.^(1:ordre)')]; %#ok<AGROW>
  end
  u = u + Up*(amax.^(1:ordre)'); lam = lam + L*(amax.^(1:ordre)');
end
end
