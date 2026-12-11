function sec = discretize(wing, N, spacing)
% DISCRETIZE  Divide a asa completa, de y = -b/2 a y = +b/2, em N fatias.
%
%   sec = discretize(wing, N)             fatias de largura igual, dy = b/N
%                                         (como nos slides, Figura 5.22)
%   sec = discretize(wing, N, 'cosine')   bordos das fatias em cosseno
%                                         (fatias mais estreitas nas pontas)
%
% Em cada fatia define-se um ponto de controlo sobre a linha a c/4, no
% centro da fatia. Os valores calculados num ponto de controlo supõem-se
% constantes em toda a fatia.
%
% Não se impõe simetria: a asa completa é resolvida, para poder ter
% deflexão assimétrica dos ailerons.
%
% Saída (vetores coluna, ordenados de y = -b/2 para y = +b/2):
%   sec.N              número de fatias
%   sec.y              pontos de controlo [m]
%   sec.yEdge          bordos das fatias, N+1 valores [m]
%   sec.dy             largura das fatias [m]
%   sec.theta          mudança de variável y = (b/2) cos(theta), eq. (5.35):
%                      theta = 0 na ponta direita, pi na ponta esquerda
%   sec.c, sec.eps, sec.xc4, sec.delta   geometria nos pontos de controlo

if nargin < 3 || isempty(spacing), spacing = 'uniform'; end
b = wing.b;

switch lower(spacing)
    case 'uniform'
        yEdge = linspace(-b/2, b/2, N+1).';
        y     = 0.5*(yEdge(1:end-1) + yEdge(2:end));
    case 'cosine'
        thEdge = linspace(pi, 0, N+1).';          % de -b/2 a +b/2
        yEdge  = (b/2)*cos(thEdge);
        y      = (b/2)*cos(0.5*(thEdge(1:end-1) + thEdge(2:end)));
    otherwise
        error('discretize: espaçamento desconhecido "%s"', spacing);
end

sec.N       = N;
sec.spacing = lower(spacing);
sec.y       = y;
sec.yEdge   = yEdge;
sec.dy      = diff(yEdge);
sec.theta   = acos(2*y/b);
sec.b       = b;
sec.c       = wing.c(y);
sec.eps     = wing.eps(y);
sec.xc4     = wing.xc4(y);
sec.delta   = wing.delta(y);
sec.c0      = wing.c(0);       % corda na raiz (para a circulação inicial)
sec.eps0    = wing.eps(0);     % torção na raiz
end
