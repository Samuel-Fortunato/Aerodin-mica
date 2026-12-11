function sw = sweepAlpha(sec, wing, af, alphaDegList, flight, opts)
% SWEEPALPHA  Corre o solver para uma lista de ângulos de ataque.
%
%   sw = sweepAlpha(sec, wing, af, alphaDegList, flight)
%   sw = sweepAlpha(sec, wing, af, alphaDegList, flight, opts)
%
% Usa continuação: a circulação convergida a um alpha é a circulação
% inicial do alpha seguinte (converge mais depressa). Se um alpha não
% convergir, o seguinte recomeça com a distribuição elíptica.
% Nota: perto da perda a solução pode depender do ponto de partida
% (soluções múltiplas); por isso o sentido do varrimento importa.
%
% Saída: vetores com um valor por alpha
%   sw.alphaDeg, CL, CDi, CD0, CD, CM, E, Cl, converged, iter
%   sw.status        cell com o estado de cada caso
%   sw.out, sw.res   cell com os resultados completos de cada alpha
%   sw.stallMargin   max_y [alpha_eff(y) - alpha_stall_2D]   [graus]
%   sw.yStall        posição y onde essa margem é máxima     [m]

if nargin < 6, opts = struct(); end
n = numel(alphaDegList);
f = {'CL','CDi','CD0','CD','CM','E','Cl','iter','stallMargin','yStall'};
for i = 1:numel(f), sw.(f{i}) = NaN(n,1); end
sw.alphaDeg  = alphaDegList(:);
sw.converged = false(n,1);
sw.status    = cell(n,1);
sw.out       = cell(n,1);
sw.res       = cell(n,1);

Gprev = [];
for i = 1:n
    o = opts; o.Gamma0 = Gprev;
    res = solveLLT(sec, af, alphaDegList(i), flight, o);
    out = wingCoefficients(res, sec, wing, flight);

    sw.CL(i) = out.CL;  sw.CDi(i) = out.CDi; sw.CD0(i) = out.CD0;
    sw.CD(i) = out.CD;  sw.CM(i)  = out.CM;  sw.E(i)   = out.E;
    sw.Cl(i) = out.Cl;  sw.iter(i) = res.iter;
    sw.converged(i) = res.converged;
    sw.status{i}    = res.status;
    sw.out{i} = out; sw.res{i} = res;

    [mx, j] = max(rad2deg(res.alphaEff - af.alphaStall));
    sw.stallMargin(i) = mx;
    sw.yStall(i)      = sec.y(j);

    if res.converged, Gprev = res.Gamma; else, Gprev = []; end
end
end
