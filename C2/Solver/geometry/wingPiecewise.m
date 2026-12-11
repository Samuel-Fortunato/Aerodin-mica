function wing = wingPiecewise(st)
% WINGPIECEWISE  Asa definida por estações ao longo da semienvergadura,
% com variação linear entre estações (serve para plantas com vários troços,
% p. ex. um troço junto à fuselagem e outro até à ponta).
%
%   wing = wingPiecewise(st)
%
% st é uma struct com vetores do mesmo tamanho, da raiz (y = 0) para a
% ponta (y = b/2), medidos por exemplo no modelo do SolidWorks:
%   st.y       posição em envergadura [m]           (st.y(1) = 0, st.y(end) = b/2)
%   st.c       corda [m]
%   st.xLE     posição x do bordo de ataque [m] (x positivo para trás)
%   st.epsDeg  torção geométrica [graus] (opcional; 0 por defeito)
%
% A asa é simétrica em geometria (a semiasa esquerda é o espelho da
% direita); só os ailerons (wing.delta) podem ser assimétricos.
% A área calcula-se a partir das próprias estações: comparar com a do TCDS.

y = st.y(:); c = st.c(:); xLE = st.xLE(:);
if isfield(st, 'epsDeg'), epsD = st.epsDeg(:); else, epsD = zeros(size(y)); end
if abs(y(1)) > 1e-12 || any(diff(y) <= 0)
    error('wingPiecewise: st.y tem de começar em 0 e ser crescente');
end

b = 2*y(end);
wing.b      = b;
wing.cr     = c(1);
wing.ct     = c(end);
wing.lambda = c(end)/c(1);
wing.S      = 2*trapz(y, c);                  % exata para c linear por troços
wing.AR     = b^2/wing.S;
wing.cbar   = wing.S/b;
yy = linspace(0, b/2, 20001).';
cc = interp1(y, c, yy);
wing.MAC    = (2/wing.S)*trapz(yy, cc.^2);    % corda média aerodinâmica

wing.c     = @(yq) interp1(y, c,    abs(yq), 'linear');
wing.eps   = @(yq) deg2rad(interp1(y, epsD, abs(yq), 'linear'));
wing.xc4   = @(yq) interp1(y, xLE + c/4, abs(yq), 'linear');
wing.delta = @(yq) zeros(size(yq));
wing.xref  = xLE(1) + c(1)/4;                 % momento em torno de c/4 da raiz
wing.stations = st;
end
