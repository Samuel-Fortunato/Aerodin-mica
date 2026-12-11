function ref = glauertReference(wing, a0, alpha0Deg, alphaDeg, M, tau)
% GLAUERTREFERENCE  Solução de referência da linha sustentadora LINEAR pelo
% método clássico de Glauert (séries de Fourier). Serve só para verificar o
% solver iterativo: é um método completamente independente (não usa
% diferenças finitas, relaxação nem a mudança de variável numérica).
%
%   ref = glauertReference(wing, a0, alpha0Deg, alphaDeg, M, tau)
%
% Com y = (b/2) cos(theta) (convenção dos slides) e
%   Gamma(theta) = 2 b V sum_{n=1}^{M} A_n sin(n theta)
% o ângulo induzido é alpha_i = sum n A_n sin(n theta)/sin(theta) e a
% equação da linha sustentadora com cl = a0 (alpha_eff - alpha0 + tau delta)
% fica, em M pontos de colocação theta_k:
%   sum A_n sin(n theta_k) [ 4b/(a0 c_k) + n/sin(theta_k) ]
%        = alpha + eps_k - alpha0 + tau delta_k
% Coeficientes:  CL = pi AR A_1,  CDi = pi AR sum n A_n^2,
%                Cl (balanço) = -pi AR A_2 / 4

if nargin < 6, tau = 0; end
b = wing.b; AR = b^2/wing.S;
th = (1:M).'*pi/(M+1);                 % pontos de colocação (sem as pontas)
y  = (b/2)*cos(th);
c  = wing.c(y); ep = wing.eps(y); de = wing.delta(y);
n  = 1:M;
Amat = sin(th*n).*(4*b./(a0*c) + n./sin(th));
rhs  = deg2rad(alphaDeg) + ep - deg2rad(alpha0Deg) + tau*de;
A    = Amat\rhs;
ref.A   = A;
ref.CL  = pi*AR*A(1);
ref.CDi = pi*AR*sum(n(:).*A.^2);
ref.Cl  = -pi*AR*A(2)/4;
end
