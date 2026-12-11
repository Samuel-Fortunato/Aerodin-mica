function wing = wingTrapezoid(b, cr, ct, epsTipDeg, sweepC4Deg)
% WINGTRAPEZOID  Asa trapezoidal simples (um troço por semiasa).
%
%   wing = wingTrapezoid(b, cr, ct)
%   wing = wingTrapezoid(b, cr, ct, epsTipDeg, sweepC4Deg)
%
%   b           envergadura [m]
%   cr, ct      corda na raiz e na ponta [m]
%   epsTipDeg   torção geométrica na ponta [graus] (negativa = washout).
%               Varia linearmente em |y|, nula na raiz. Por defeito 0.
%   sweepC4Deg  flecha da linha a c/4 [graus]. Por defeito 0.
%
% Devolve uma struct com funções de y (vetorizadas, y em metros):
%   wing.c(y)      corda [m]
%   wing.eps(y)    torção geométrica [rad]  ->  alpha_g(y) = alpha + eps(y)
%   wing.xc4(y)    posição x da linha a c/4 (x positivo para trás) [m]
%   wing.delta(y)  deflexão dos ailerons [rad] (0 por defeito; ver aileronDelta)
% e os escalares b, S, cr, ct, lambda, AR, cbar = S/b, xref (ponto de
% referência para o momento, por defeito 0 = c/4 da raiz).

if nargin < 4 || isempty(epsTipDeg),  epsTipDeg  = 0; end
if nargin < 5 || isempty(sweepC4Deg), sweepC4Deg = 0; end

eta = @(y) abs(y)/(b/2);                % posição adimensional na semiasa, 0..1

wing.b      = b;
wing.cr     = cr;
wing.ct     = ct;
wing.S      = b*(cr + ct)/2;            % área de um trapézio por semiasa
wing.lambda = ct/cr;
wing.AR     = b^2/wing.S;
wing.cbar   = wing.S/b;                 % corda média dos slides (eq. 5.1)
wing.xref   = 0;

wing.c     = @(y) cr - (cr - ct)*eta(y);
wing.eps   = @(y) deg2rad(epsTipDeg)*eta(y);
wing.xc4   = @(y) abs(y)*tan(deg2rad(sweepC4Deg));
wing.delta = @(y) zeros(size(y));
end
