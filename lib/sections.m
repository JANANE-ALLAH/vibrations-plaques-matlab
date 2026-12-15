function S = sections(h,m)
% Intégrales dans l'épaisseur : Qk = int Q z^k dz, Gk (cisaillement), Ik (masse).
[x,w] = gauss(20);
z = [x-1; x+1]*h/4;  wz = [w; w]*h/4;      % deux demi-épaisseurs
[E,nu,rho] = matfgm(z,h,m);
S.Q = cell(1,7); S.G = zeros(1,5); S.I = zeros(1,7);
for k = 0:6
    s = 0*eye(3);
    for i = 1:numel(z)
        Q = E(i)/(1-nu(i)^2)*[1 nu(i) 0; nu(i) 1 0; 0 0 (1-nu(i))/2];
        s = s + wz(i)*z(i)^k*Q;
    end
    S.Q{k+1} = s;
    S.I(k+1) = sum(wz.*rho.*z.^k);
end
for k = 0:4
    S.G(k+1) = sum(wz.*E./(2*(1+nu)).*z.^k);
end
S.h = h;
end
