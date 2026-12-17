function af = airfoilCFD(csvFile, ref)
% AIRFOILCFD  Curvas 2D do perfil a partir do CFD (OpenFOAM) do C2.
%
%   af = airfoilCFD()                 lê C2/cfd/summary.csv
%   af = airfoilCFD(csvFile)
%   af = airfoilCFD(csvFile, ref)     ref define o ponto de referência do Cm
%
% Lê as colunas aoa_deg, Cl, Cd, Cm (só as linhas com status = ok) e devolve
% um perfil airfoilTable com delta = 0 (interface comum do solver).
%
% Momento: o forceCoeffs deu o Cm em torno do CofR, não de c/4. Converte-se
% para c/4 com (ver C2/cfd/momentos_c4.md; posições em fração da corda, bordo de
% ataque na origem antes de rodar; perfil rodado de alpha na malha):
%   x_c4/c = xiR + (0.25 - xiR) cos(a) - zetaR sin(a)
%   z_c4/c = zetaR - (0.25 - xiR) sin(a) - zetaR cos(a)
%   cm_c4  = Cm - (xiRef - x_c4/c) cl + (zetaRef - z_c4/c) cd
%
% Por defeito: CofR e centro de rotação no bordo de ataque (ref todos 0).
% Confirmado pelo grupo (17/12/2026): CofR e centro de rotação na origem da
% malha, onde está o bordo de ataque do perfil (main_x = main_y = 0 no
% summary.csv). Verificação: cm_c4 fica quase constante na zona linear
% (+0,016 a -0,015 entre -5 e 13 graus), como deve ser no centro aerodinâmico.
%
% ref: struct com xiRef, zetaRef (CofR) e xiR, zetaR (centro de rotação).
%
% Notas sobre os dados (summary.csv):
%   - V = 95 m/s, nu = 1,789e-5 m^2/s, corda 1 m  ->  Re = 5,3e6
%   - -10, -9, -8, 19 e 20 graus: 6000 iterações (não convergidos); os
%     coeficientes são a média das últimas amostras (coluna n_samples).

if nargin < 1 || isempty(csvFile)
    root = fileparts(fileparts(mfilename('fullpath')));      % .../C2/Solver
    csvFile = fullfile(fileparts(root), 'cfd', 'summary.csv');
end
if nargin < 2 || isempty(ref)
    ref = struct('xiRef', 0, 'zetaRef', 0, 'xiR', 0, 'zetaR', 0);
end

% leitura (texto, para funcionar em MATLAB e Octave com colunas mistas)
txt = fileread(csvFile);
lines = regexp(txt, '\r?\n', 'split');
lines = lines(~cellfun(@isempty, strtrim(lines)));
hdr = strsplit(lines{1}, ',', 'CollapseDelimiters', false);
col = @(name) find(strcmp(hdr, name), 1);
iA = col('aoa_deg'); iCl = col('Cl'); iCd = col('Cd'); iCm = col('Cm');
iSt = col('status');

n = numel(lines) - 1;
a = NaN(n,1); cl = a; cd = a; cmRef = a; ok = false(n,1);
for k = 1:n
    f = strsplit(lines{k+1}, ',', 'CollapseDelimiters', false);
    a(k)     = str2double(f{iA});
    cl(k)    = str2double(f{iCl});
    cd(k)    = str2double(f{iCd});
    cmRef(k) = str2double(f{iCm});
    ok(k)    = isempty(iSt) || strcmp(strtrim(f{iSt}), 'ok');
end
keep = ok & isfinite(a) & isfinite(cl) & isfinite(cd) & isfinite(cmRef);
[a, s] = sort(a(keep)); cl = cl(keep); cl = cl(s);
cd = cd(keep); cd = cd(s); cmRef = cmRef(keep); cmRef = cmRef(s);

% conversão do momento para c/4
ar  = deg2rad(a);
xq  = ref.xiR   + (0.25 - ref.xiR).*cos(ar) - ref.zetaR.*sin(ar);
zq  = ref.zetaR - (0.25 - ref.xiR).*sin(ar) - ref.zetaR.*cos(ar);
cm  = cmRef - (ref.xiRef - xq).*cl + (ref.zetaRef - zq).*cd;

tbl = struct('deltaDeg', 0, 'alphaDeg', a, 'cl', cl, 'cd', cd, 'cm', cm);
af = airfoilTable(tbl, 'CFD OpenFOAM C2 (Roncz/Marske-7, Re = 5,3e6)');
af.cmRef = cmRef;      % Cm original do CFD, para verificação
af.ref   = ref;
end
