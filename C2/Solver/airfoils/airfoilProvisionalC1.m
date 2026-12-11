function af = airfoilProvisionalC1()
% AIRFOILPROVISIONALC1  Curvas 2D PROVISÓRIAS para desenvolver o solver.
%
% *** NÃO USAR NOS RESULTADOS FINAIS ***
% Substituir pelas curvas 2D finais (viscosas, de cerca de -12 a 22 graus,
% com cl, cd e cm, e mais finas perto da perda).
%
% Origem:
%   alpha = 0, 5, 10, 15, 20 graus: CFD do C1 (OpenFOAM), C1/CFD/results.csv
%   alpha = -10, -5 graus: EXTRAPOLAÇÃO LINEAR de cl com o declive 0-5 graus,
%       e cd = cd(0). Só existe para o solver não sair da tabela a alpha = 0
%       (o alpha_eff fica ligeiramente negativo).
%   cm = 0 em todos os pontos: o CFD do C1 não exportou cm.

alphaDeg = [-10; -5; 0; 5; 10; 15; 20];
clCFD = [0.063832249; 0.63654529; 1.1560756; 1.3373277; 1.0492075];
cdCFD = [0.0111134;   0.014688763; 0.027457149; 0.063812329; 0.2706156];

slope = (clCFD(2) - clCFD(1))/5;                 % por grau
cl = [clCFD(1) - 10*slope; clCFD(1) - 5*slope; clCFD];
cd = [cdCFD(1); cdCFD(1); cdCFD];
cm = zeros(size(alphaDeg));

tbl = struct('deltaDeg', 0, 'alphaDeg', alphaDeg, 'cl', cl, 'cd', cd, 'cm', cm);
af = airfoilTable(tbl, 'PROVISÓRIO: CFD C1 (0-20 graus) + extrapolação linear');
end
