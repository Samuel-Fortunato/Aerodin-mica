function af = airfoilTable(tbl, name)
% AIRFOILTABLE  Perfil definido por tabelas cl, cd, cm em função de alpha.
%
%   af = airfoilTable(tbl)
%   af = airfoilTable(tbl, name)
%
% tbl é um array de structs, um por ângulo de deflexão do aileron:
%   tbl(j).deltaDeg   deflexão [graus] (delta > 0: bordo de fuga para baixo)
%   tbl(j).alphaDeg   ângulos de ataque [graus], crescentes
%   tbl(j).cl, tbl(j).cd, tbl(j).cm   coeficientes (cm em torno de c/4)
%
% Interpolação:
%   - em alpha: pchip (preserva a forma da curva perto da perda, sem as
%     oscilações do spline);
%   - em delta: linear entre as tabelas vizinhas (para delta igual ao de
%     uma tabela, usa essa tabela diretamente).
% Fora da gama das tabelas devolve NaN (o solver deteta e pára). Não se
% extrapola nada em silêncio.
%
% Interface comum (ver airfoilLinear):
%   [cl, cd, cm] = af.eval(alpha, delta)   alpha, delta em rad
%   af.alphaStall, af.clMax   ponto de cl máximo da tabela com delta = 0

if nargin < 2, name = 'tabela'; end
[~, k]   = sort([tbl.deltaDeg]);
tbl      = tbl(k);
deltasDeg = [tbl.deltaDeg];

af.name   = name;
af.tbl    = tbl;
af.eval   = @(alpha, delta) evalTable(tbl, deltasDeg, alpha, delta);

% ponto de perda 2D (tabela com delta = 0)
j0 = find(abs(deltasDeg) < 1e-12, 1);
if isempty(j0)
    af.alphaStall = NaN; af.clMax = NaN;
else
    aFine = linspace(tbl(j0).alphaDeg(1), tbl(j0).alphaDeg(end), 4001).';
    clFine = interp1(tbl(j0).alphaDeg(:), tbl(j0).cl(:), aFine, 'pchip');
    [af.clMax, iMax] = max(clFine);
    af.alphaStall = deg2rad(aFine(iMax));
end
af.alphaRange = deg2rad([max(cellfun(@(a) a(1), {tbl.alphaDeg})), ...
                         min(cellfun(@(a) a(end), {tbl.alphaDeg}))]);
end

function [cl, cd, cm] = evalTable(tbl, deltasDeg, alpha, delta)
alphaDeg = rad2deg(alpha(:));
deltaDeg = rad2deg(delta(:));
n  = numel(alphaDeg);
nT = numel(tbl);

% coeficientes de cada tabela nos ângulos pedidos
CL = zeros(n, nT); CD = CL; CM = CL;
for j = 1:nT
    a = tbl(j).alphaDeg(:);
    CL(:,j) = interp1(a, tbl(j).cl(:), alphaDeg, 'pchip', NaN);
    CD(:,j) = interp1(a, tbl(j).cd(:), alphaDeg, 'pchip', NaN);
    CM(:,j) = interp1(a, tbl(j).cm(:), alphaDeg, 'pchip', NaN);
end

if nT == 1
    if any(abs(deltaDeg - deltasDeg) > 1e-9)
        error('airfoilTable: só há tabela para delta = %g graus', deltasDeg);
    end
    cl = CL; cd = CD; cm = CM;
    return
end

% interpolação linear em delta: pesos de cada tabela para cada secção
% (interpolar a matriz identidade dá os pesos lineares; NaN fora da gama)
W  = interp1(deltasDeg(:), eye(nT), deltaDeg, 'linear', NaN);   % n x nT
W  = reshape(W, n, nT);
cl = sum(CL.*W, 2);
cd = sum(CD.*W, 2);
cm = sum(CM.*W, 2);
end
