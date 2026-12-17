% STUDY_WING_CURVES  Curvas aerodinâmicas da asa e parâmetros característicos
% (secção Resultados, "Curvas aerodinâmicas da asa").
%
% 1. Varrimento alpha = -10:1:20 graus (cfg.N, cfg.opts, cfg.flight).
% 2. Figuras (pontos não convergidos a vermelho, sem ligação à curva):
%      curvas_asa_CL     C_L(alpha) + c_l(alpha) 2D do perfil da raiz
%      curvas_asa_CM     C_M,c/4(alpha) + c_m,c/4(alpha) 2D
%      curvas_asa_CD     C_D, C_D0, C_Di (+ c_d 2D como referência)
%      curvas_asa_polar  C_L(C_D)
%      curvas_asa_E      E = L/D (+ c_l/c_d 2D como referência)
% 3. Parâmetros da asa e do perfil 2D (só pontos convergidos):
%      C_Lalpha (ajuste linear em [fitRange]), alpha de sustentação nula
%      (zero por interpolação linear), C_L,max e alpha, E_max com C_L e alpha.
%      C_L,max e E_max refinam-se com um varrimento de 0,25 graus à volta
%      do máximo do varrimento grosso. O perfil 2D é avaliado na mesma
%      grelha de 0,25 graus (interpolação pchip das tabelas do CFD).
%
% Saídas: figures/curvas_asa_*.pdf, results/wing_curves.csv,
%         results/parametros.csv, results/parametros.tex

%% parâmetros do estudo
alphaList = -10:1:20;     % [graus] varrimento pedido no enunciado
fitRange  = [-4 8];       % [graus] zona linear para o declive C_Lalpha
fineStep  = 0.25;         % [graus] passo do varrimento fino
fineHalf  = 2;            % [graus] meia largura do varrimento fino

root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));
cfg = config_C2();
af  = cfg.af;
sec = discretize(cfg.wing, cfg.N, cfg.spacing);

%% 1. varrimento grosso
sw = sweepAlpha(sec, cfg.wing, af, alphaList, cfg.flight, cfg.opts);
conv = sw.converged;
fprintf('\nCurvas da asa (N = %d, %s), %d de %d ângulos convergidos\n', ...
    cfg.N, cfg.spacing, nnz(conv), numel(alphaList));
for i = find(~conv).'
    fprintf('  alpha = %5.1f graus: %s\n', alphaList(i), sw.status{i});
end

% curvas 2D do perfil da raiz (delta = 0): pontos do CFD e grelha fina
t2  = af.tbl(abs([af.tbl.deltaDeg]) < 1e-12);
a2  = t2.alphaDeg(:);
aF  = (a2(1):0.05:a2(end)).';
[cl2F, cd2F, cm2F] = af.eval(deg2rad(aF), zeros(size(aF)));

%% 2. figuras
figDir = fullfile(root, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
A  = sw.alphaDeg;
cW = [0 0.447 0.741];      % asa
c2 = [0.35 0.35 0.35];     % perfil 2D
lineConv = @(v) setNaN(v, ~conv);     % quebra a linha nos não convergidos

% (a) C_L(alpha)
fig = newFig();
plot(aF, cl2F, '--', 'Color', c2, 'LineWidth', 1.1); hold on
plot(a2, t2.cl, 'o', 'Color', c2, 'MarkerSize', 3, 'HandleVisibility', 'off');
plot(A, lineConv(sw.CL), '.-', 'Color', cW, 'LineWidth', 1.3, 'MarkerSize', 10);
hNC = plot(A(~conv), sw.CL(~conv), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
xlabel('\alpha [^\circ]'); ylabel('C_L ,  c_l');
legend(withNC({'perfil 2D da raiz (CFD), c_l', 'asa, C_L'}, hNC), 'Location', 'southeast');
saveFig(fig, figDir, 'curvas_asa_CL');

% (b) C_M,c/4(alpha)
fig = newFig();
plot(aF, cm2F, '--', 'Color', c2, 'LineWidth', 1.1); hold on
plot(a2, t2.cm, 'o', 'Color', c2, 'MarkerSize', 3, 'HandleVisibility', 'off');
plot(A, lineConv(sw.CM), '.-', 'Color', cW, 'LineWidth', 1.3, 'MarkerSize', 10);
hNC = plot(A(~conv), sw.CM(~conv), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
xlabel('\alpha [^\circ]'); ylabel('C_{M,c/4} ,  c_{m,c/4}');
legend(withNC({'perfil 2D da raiz (CFD), c_{m,c/4}', 'asa, C_{M,c/4}'}, hNC), 'Location', 'best');
saveFig(fig, figDir, 'curvas_asa_CM');

% (c) C_D(alpha) com C_D0 e C_Di
fig = newFig();
plot(aF, cd2F, '--', 'Color', c2, 'LineWidth', 1.1); hold on
plot(A, lineConv(sw.CD),  '.-', 'Color', cW, 'LineWidth', 1.3, 'MarkerSize', 10);
plot(A, lineConv(sw.CD0), 's-', 'Color', [0.47 0.67 0.19], 'LineWidth', 1.0, 'MarkerSize', 3);
plot(A, lineConv(sw.CDi), '^-', 'Color', [0.49 0.18 0.56], 'LineWidth', 1.0, 'MarkerSize', 3);
hNC = plot(A(~conv), sw.CD(~conv), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
xlabel('\alpha [^\circ]'); ylabel('C_D');
legend(withNC({'perfil 2D da raiz (CFD), c_d', 'asa, C_D = C_{D_0} + C_{D_i}', ...
    'asa, C_{D_0} (perfil)', 'asa, C_{D_i} (induzida)'}, hNC), 'Location', 'northwest');
saveFig(fig, figDir, 'curvas_asa_CD');

% (d) polar C_L(C_D)
fig = newFig();
plot(lineConv(sw.CD), lineConv(sw.CL), '.-', 'Color', cW, 'LineWidth', 1.3, 'MarkerSize', 10); hold on
hNC = plot(sw.CD(~conv), sw.CL(~conv), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
xlabel('C_D'); ylabel('C_L');
legend(withNC({'asa'}, hNC), 'Location', 'southeast');
saveFig(fig, figDir, 'curvas_asa_polar');

% (e) E(alpha)
fig = newFig();
plot(aF, cl2F./cd2F, '--', 'Color', c2, 'LineWidth', 1.1); hold on
plot(A, lineConv(sw.E), '.-', 'Color', cW, 'LineWidth', 1.3, 'MarkerSize', 10);
hNC = plot(A(~conv), sw.E(~conv), 'rx', 'MarkerSize', 7, 'LineWidth', 1.2);
xlabel('\alpha [^\circ]'); ylabel('E = L/D ,  c_l/c_d');
legend(withNC({'perfil 2D da raiz (CFD), c_l/c_d', 'asa, E = C_L/C_D'}, hNC), 'Location', 'southeast');
saveFig(fig, figDir, 'curvas_asa_E');

%% 3. parâmetros característicos (só pontos convergidos)
P = struct();
% --- asa
Ac = A(conv); CLc = sw.CL(conv); Ec = sw.E(conv);
m = Ac >= fitRange(1) & Ac <= fitRange(2);
p = polyfit(Ac(m), CLc(m), 1);
P.asa.CLa_deg = p(1);
P.asa.CLa_rad = p(1)*180/pi;
P.asa.aL0     = zeroCross(Ac, CLc);

[~, iC] = max(CLc);
fC = fineSweep(sec, cfg, af, Ac(iC), fineStep, fineHalf);
[P.asa.CLmax, j] = max(setNaN(fC.CL, ~fC.converged));
P.asa.aCLmax = fC.alphaDeg(j);

[~, iE] = max(Ec);
fE = fineSweep(sec, cfg, af, Ac(iE), fineStep, fineHalf);
Ef = setNaN(fE.E, ~fE.converged);
[P.asa.Emax, j] = max(Ef);
P.asa.aEmax  = fE.alphaDeg(j);
P.asa.CLEmax = fE.CL(j);

% --- perfil 2D da raiz (tabela do CFD; pchip na mesma grelha de 0,25 graus)
m2 = a2 >= fitRange(1) & a2 <= fitRange(2);
p2 = polyfit(a2(m2), t2.cl(m2), 1);
P.p2d.CLa_deg = p2(1);
P.p2d.CLa_rad = p2(1)*180/pi;
P.p2d.aL0     = zeroCross(a2, t2.cl(:));
aG = (a2(1):fineStep:a2(end)).';
[clG, cdG] = af.eval(deg2rad(aG), zeros(size(aG)));
[P.p2d.CLmax, j] = max(clG);  P.p2d.aCLmax = aG(j);
[P.p2d.Emax,  j] = max(clG./cdG);
P.p2d.aEmax = aG(j);  P.p2d.CLEmax = clG(j);

fprintf('\n%-28s %12s %12s\n', 'Parâmetro', 'asa', 'perfil 2D');
names = {'CLa_rad', 'C_Lalpha [1/rad]'; 'CLa_deg', 'C_Lalpha [1/grau]'; ...
         'aL0', 'alpha_L0 [graus]'; 'CLmax', 'C_L,max'; 'aCLmax', 'alpha(C_L,max) [graus]'; ...
         'Emax', 'E_max'; 'CLEmax', 'C_L(E_max)'; 'aEmax', 'alpha(E_max) [graus]'};
for k = 1:size(names, 1)
    fprintf('%-28s %12.4f %12.4f\n', names{k,2}, P.asa.(names{k,1}), P.p2d.(names{k,1}));
end
fprintf('Ajuste linear em [%g, %g] graus; refinamento com passo de %g graus.\n', fitRange, fineStep);

%% 4. ficheiros de resultados
resDir = fullfile(root, 'results');
if ~exist(resDir, 'dir'), mkdir(resDir); end
[cl2A, cd2A, cm2A] = af.eval(deg2rad(A), zeros(size(A)));
T = table(A, sw.CL, sw.CDi, sw.CD0, sw.CD, sw.CM, sw.E, sw.converged, string(sw.status), sw.iter, ...
    cl2A, cd2A, cm2A, 'VariableNames', {'alpha_deg', 'CL', 'CDi', 'CD0', 'CD', 'CM_c4', 'E', ...
    'converged', 'status', 'iter', 'cl_2D', 'cd_2D', 'cm_c4_2D'});
writetable(T, fullfile(resDir, 'wing_curves.csv'));

unit = {'1/rad', '1/grau', 'grau', '-', 'grau', '-', '-', 'grau'};
TP = table(string(names(:,1)), string(names(:,2)), string(unit(:)), ...
    cellfun(@(f) P.asa.(f), names(:,1)), cellfun(@(f) P.p2d.(f), names(:,1)), ...
    'VariableNames', {'parametro', 'descricao', 'unidade', 'asa', 'perfil_2D'});
writetable(TP, fullfile(resDir, 'parametros.csv'));

% snippet LaTeX (booktabs + siunitx)
tex = {'\begin{tabular}{lcc}', '  \toprule', '  Parâmetro & Asa & Perfil 2D da raiz \\', '  \midrule'};
rows = {'$C_{L\alpha}$ [\si{\per\radian}]', 'CLa_rad', 3; ...
        '$C_{L\alpha}$ [\si{\per\degree}]', 'CLa_deg', 4; ...
        '$\alpha_{L=0}$ [\si{\degree}]', 'aL0', 2; ...
        '$C_{L,max}$', 'CLmax', 3; ...
        '$\alpha$ de $C_{L,max}$ [\si{\degree}]', 'aCLmax', 2; ...
        '$E_{max}$', 'Emax', 1; ...
        '$C_L$ de $E_{max}$', 'CLEmax', 3; ...
        '$\alpha$ de $E_{max}$ [\si{\degree}]', 'aEmax', 2};
for k = 1:size(rows, 1)
    f = sprintf('%%.%df', rows{k,3});
    tex{end+1} = sprintf(['  %s & \\num{' f '} & \\num{' f '} \\\\'], rows{k,1}, ...
        P.asa.(rows{k,2}), P.p2d.(rows{k,2})); %#ok<SAGROW>
end
tex = [tex, {'  \bottomrule', '\end{tabular}'}];
fid = fopen(fullfile(resDir, 'parametros.tex'), 'w');
fprintf(fid, '%% Gerado por studies/study_wing_curves.m (não editar à mão)\n');
fprintf(fid, '%% C_Lalpha: ajuste linear entre %g e %g graus; C_L,max e E_max com passo de %g graus\n', fitRange, fineStep);
fprintf(fid, '%s\n', tex{:});
fclose(fid);

%% funções locais
function v = setNaN(v, mask)
v(mask) = NaN;
end

function a0 = zeroCross(a, c)
% primeiro zero de c(a) por interpolação linear entre pontos consecutivos
k = find(c(1:end-1) < 0 & c(2:end) >= 0, 1);
if isempty(k), a0 = NaN; return, end
a0 = a(k) - c(k)*(a(k+1) - a(k))/(c(k+1) - c(k));
end

function f = fineSweep(sec, cfg, af, aCenter, step, half)
% varrimento fino à volta de aCenter. Começa 3 graus abaixo, para chegar ao
% máximo por continuação (como no varrimento grosso).
aStart = aCenter - half - 3;
aList  = unique([aStart:1:(aCenter - half), (aCenter - half):step:(aCenter + half)]);
s = sweepAlpha(sec, cfg.wing, af, aList, cfg.flight, cfg.opts);
keep = s.alphaDeg >= aCenter - half - 1e-9;
f.alphaDeg = s.alphaDeg(keep); f.CL = s.CL(keep); f.E = s.E(keep);
f.converged = s.converged(keep);
end

function L = withNC(L, hNC)
if ~isempty(hNC) && isgraphics(hNC) && any(isfinite(get(hNC, 'YData')) & isfinite(get(hNC, 'XData')))
    L{end+1} = 'não convergiu';
end
end

function fig = newFig()
fig = figure('Units', 'centimeters', 'Position', [2 2 12 8.5], 'Color', 'w', 'Visible', 'off');
try, theme(fig, 'light'); catch, end
axes(fig); grid on; box on; hold on
set(gca, 'FontSize', 9);
end

function saveFig(fig, figDir, name)
exportgraphics(fig, fullfile(figDir, [name '.pdf']), 'ContentType', 'vector');
% PNG com print: o exportgraphics em modo batch (sem ecrã) dá tamanhos errados
set(fig, 'PaperUnits', 'centimeters', 'PaperPositionMode', 'auto');
print(fig, fullfile(figDir, [name '.png']), '-dpng', '-r200');
end
