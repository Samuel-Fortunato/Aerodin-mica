function delta = aileronDelta(y, yai, yae, deltaADeg)
% AILERONDELTA  Deflexão assimétrica dos ailerons ao longo da envergadura.
%
%   delta = aileronDelta(y, yai, yae, deltaADeg)
%
% Convenção do enunciado: delta > 0 com o bordo de fuga para baixo.
%   semiasa direita (y > 0):  +deltaA  entre  yai <= y  <= yae
%   semiasa esquerda (y < 0): -deltaA  entre  yai <= |y| <= yae
% Devolve delta em radianos. Uso típico:
%   wing.delta = @(y) aileronDelta(y, yai, yae, 5);

dA = deg2rad(deltaADeg);
inAileron = abs(y) >= yai & abs(y) <= yae;
delta = dA*sign(y).*inAileron;
end
