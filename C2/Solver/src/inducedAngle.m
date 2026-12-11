function alphaI = inducedAngle(Gamma, theta, b, Vinf, scheme)
% INDUCEDANGLE  Ângulo de ataque induzido nos pontos de controlo (passo 2).
%
%   alphaI = inducedAngle(Gamma, theta, b, Vinf)
%   alphaI = inducedAngle(Gamma, theta, b, Vinf, 'fd2')   (ver fdDeriv)
%
% Implementa as eqs. (5.38)-(5.42) dos slides:
%
%   alpha_i(theta0) = 1/(2 pi b Vinf) * int_0^pi g(theta) dtheta
%
%   g(theta) = [ dG/dtheta(theta) - dG/dtheta(theta0) ] / (cos theta - cos theta0)
%   g(theta0) = - d2G/dtheta2(theta0) / sin(theta0)          (L'Hôpital, 5.42)
%
% A singularidade em theta = theta0 elimina-se subtraindo dG/dtheta(theta0),
% porque o integral de Glauert int_0^pi dtheta/(cos theta - cos theta0) = 0.
%
% Procedimento numérico (slides, "Cálculo numérico da integral"):
%   1. juntam-se as duas pontas (theta = 0 e theta = pi) com Gamma = 0;
%   2. dG/dtheta e d2G/dtheta2 por diferenças finitas em todos os nós;
%   3. integrando g em todos os nós (L'Hôpital no próprio ponto de controlo);
%   4. regra dos trapézios sobre os N+2 nós.
%
% Gamma e theta: vetores coluna nos N pontos de controlo (qualquer ordem).
% Devolve alphaI [rad] na mesma ordem que Gamma.

if nargin < 5 || isempty(scheme), scheme = 'slides'; end
Gamma = Gamma(:); theta = theta(:);
N = numel(theta);

% nós ordenados por theta crescente: ponta direita (0), pontos, ponta esquerda (pi)
[thSorted, order] = sort(theta);
thNode = [0; thSorted; pi];
GNode  = [0; Gamma(order); 0];

dG  = fdDeriv(GNode, thNode, scheme);  % dGamma/dtheta nos N+2 nós
d2G = fdDeriv(dG,    thNode, scheme);  % d2Gamma/dtheta2 nos N+2 nós

cosNode = cos(thNode);
jCtrl   = (2:N+1).';                   % índice de cada ponto de controlo nos nós

% matriz do integrando: linha k = ponto de controlo k, coluna = nó
num = dG.' - dG(jCtrl);                % (N x N+2)
den = cosNode.' - cosNode(jCtrl);      % (N x N+2), zero no próprio ponto
g   = num./den;
lin = sub2ind([N, N+2], (1:N).', jCtrl);
g(lin) = -d2G(jCtrl)./sin(thNode(jCtrl));   % L'Hôpital, eq. (5.42)

% regra dos trapézios ao longo dos nós (para cada linha)
w = zeros(N+2,1);                      % pesos dos trapézios
h = diff(thNode);
w(1:end-1) = w(1:end-1) + h/2;
w(2:end)   = w(2:end)   + h/2;
I = g*w;

alphaSorted   = I/(2*pi*b*Vinf);
alphaI        = zeros(N,1);
alphaI(order) = alphaSorted;
end
