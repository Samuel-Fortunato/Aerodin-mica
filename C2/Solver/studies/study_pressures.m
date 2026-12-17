% STUDY_PRESSURES  Distribuição de pressões sobre a asa a alpha = 5 graus
% (secção Resultados, "Distribuição de pressões sobre a asa").
%
% 1. Resolve a asa a alpha = 5 graus (cfg, ailerons sem deflexão) e tira
%    alpha_eff(y) da solução convergida.
% 2. Para cada secção pedida corre o método dos painéis do C1
%    (C2/pressure/computeSectionPressures.m, perfil airfoil-points.txt na
%    raiz do repositório, formato Lednicer) com alpha = alpha_eff(y):
%      - C_p(x/c) na raiz (alpha_eff interpolado em y = 0), a 50 % e a 90 %
%        da semienvergadura;
%      - mapa de C_p sobre a forma em planta, extradorso e intradorso, com
%        todos os pontos de controlo da semiasa direita (+ a raiz).
%    O C_p de cada secção interpola-se para uma grelha comum de x/c e
%    mapeia-se para (x, y) com x = x_LE(y) + c(y) x/c.
% Número de painéis: N = 260, o escolhido no estudo de convergência do C1
% (C1/panel-method/AirfoilRoncz_main.m, N_final = 260).
%
% Saídas: figures/pressoes_Cp_seccoes.pdf, figures/pressoes_mapa.pdf,
%         results/pressoes_seccoes.csv, results/pressoes_mapa.csv

alphaDeg   = 5;                 % [graus]
nPanels    = 260;               % painéis do C1
etaSec     = [0 0.5 0.9];       % 2y/b das secções de C_p(x/c)
profileRel = 'airfoil-points.txt';

root = fileparts(fileparts(mfilename('fullpath')));       % .../C2/Solver
addpath(genpath(root));
addpath(fullfile(fileparts(root), 'pressure'));
cfg  = config_C2();
wing = cfg.wing; b = wing.b;
sec  = discretize(wing, cfg.N, cfg.spacing);

%% 1. solução da linha sustentadora
res = solveLLT(sec, cfg.af, alphaDeg, cfg.flight, cfg.opts);
if ~res.converged
    error('study_pressures: alpha = %g graus não convergiu (%s)', alphaDeg, res.status);
end
aEffDeg = rad2deg(res.alphaEff);
% Com delta = 0 a geometria e a solução são simétricas: basta calcular a
% semiasa direita e espelhar para a esquerda. Confirma-se a simetria:
asym = max(abs(aEffDeg - flipud(aEffDeg)));
fprintf('alpha = %g graus: %s em %d iterações; assimetria de alpha_eff = %.1e graus\n', ...
    alphaDeg, res.status, res.iter, asym);
assert(asym < 1e-6, 'study_pressures: solução não simétrica com delta = 0');

xLEf = @(y) wing.xc4(y) - wing.c(y)/4;
mkSections = @(y, a) table(y(:), wing.c(y(:)), xLEf(y(:)), a(:), ...
    repmat(string(profileRel), numel(y), 1), ...
    'VariableNames', {'y_m', 'chord_m', 'x_le_m', 'alpha_eff_deg', 'profile_file'});

%% 2. C_p(x/c) nas três secções
yS  = etaSec*b/2;
aS  = interp1(sec.y, aEffDeg, yS, 'linear');      % y = 0 fica entre dois pontos de controlo
PS  = computeSectionPressures(mkSections(yS, aS), nPanels, cfg.flight.Vinf);
PS.eta = 2*PS.y_m/b;

%% 3. todas as secções da semiasa direita (+ raiz) para o mapa
yR  = [0; sec.y(sec.y > 0)];
aR  = [interp1(sec.y, aEffDeg, 0, 'linear'); aEffDeg(sec.y > 0)];
PM  = computeSectionPressures(mkSections(yR, aR), nPanels, cfg.flight.Vinf);

% grelha comum de x/c (cosseno: mais pontos junto aos bordos) dentro da gama
% dos pontos de controlo dos painéis (não se extrapola)
xcMin = max(min(PM.x_c(PM.surface == "upper")), min(PM.x_c(PM.surface == "lower")));
xcMax = min(max(PM.x_c(PM.surface == "upper")), max(PM.x_c(PM.surface == "lower")));
xg = xcMin + (xcMax - xcMin)*(1 - cos(linspace(0, pi, 121)))/2;
nY = numel(yR);
CpU = NaN(nY, numel(xg)); CpL = CpU;
for k = 1:nY
    m = PM.y_m == yR(k);
    for sfc = ["upper" "lower"]
        q = m & PM.surface == sfc;
        [xs, o] = sort(PM.x_c(q)); cp = PM.cp(q); cp = cp(o);
        v = interp1(xs, cp, xg, 'linear');
        if sfc == "upper", CpU(k,:) = v; else, CpL(k,:) = v; end
    end
end
% espelho para a semiasa esquerda (solução simétrica, ver acima)
Yh  = [-flipud(yR(2:end)); yR];
CpU = [flipud(CpU(2:end,:)); CpU];
CpL = [flipud(CpL(2:end,:)); CpL];
[XG, YY] = meshgrid(xg, Yh);
XX = xLEf(YY) + wing.c(YY).*XG;

%% 4. figuras
figDir = fullfile(root, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

% (a) C_p(x/c) nas três secções
fig = figure('Units', 'centimeters', 'Position', [2 2 14 9], 'Color', 'w', 'Visible', 'off');
try, theme(fig, 'light'); catch, end
ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
cols = lines(numel(yS)); h = gobjects(numel(yS), 1);
for k = 1:numel(yS)
    m = abs(PS.y_m - yS(k)) < 1e-12;
    u = m & PS.surface == "upper"; l = m & PS.surface == "lower";
    h(k) = plot(ax, PS.x_c(u), PS.cp(u), '-', 'Color', cols(k,:), 'LineWidth', 1.2);
    plot(ax, PS.x_c(l), PS.cp(l), '--', 'Color', cols(k,:), 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
hU = plot(ax, NaN, NaN, 'k-'); hL = plot(ax, NaN, NaN, 'k--');
set(ax, 'YDir', 'reverse', 'FontSize', 9);
xlabel(ax, 'x/c'); ylabel(ax, 'C_p');
lab = arrayfun(@(e, a) sprintf('2y/b = %.1f  (\\alpha_{eff} = %.2f^\\circ)', e, a), etaSec, aS, ...
    'UniformOutput', false);
legend(ax, [h; hU; hL], [lab, {'extradorso', 'intradorso'}], 'Location', 'southeast', 'FontSize', 8);
saveFig(fig, figDir, 'pressoes_Cp_seccoes');

% (b) mapas de contornos sobre a forma em planta (mesma escala de cores)
lim = [min([CpU(:); CpL(:)]), max([CpU(:); CpL(:)])];
lev = linspace(lim(1), lim(2), 41);
yo  = linspace(-b/2, b/2, 201).';
xo  = [xLEf(yo); flipud(xLEf(yo) + wing.c(yo)); xLEf(yo(1))];
yo  = [yo; flipud(yo); yo(1)];
fig = figure('Units', 'centimeters', 'Position', [2 2 17 8.5], 'Color', 'w', 'Visible', 'off');
try, theme(fig, 'light'); catch, end
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ttl = {'Extradorso', 'Intradorso'}; CP = {CpU, CpL};
for k = 1:2
    ax = nexttile(tl); hold(ax, 'on'); box(ax, 'on');
    warning('off', 'MATLAB:print:ContentTypeImageSuggested');
    contourf(ax, YY, XX, CP{k}, lev, 'LineStyle', 'none');
    plot(ax, yo, xo, 'k-', 'LineWidth', 1.0);
    clim(ax, lim); colormap(ax, turbo);
    axis(ax, 'equal'); set(ax, 'YDir', 'reverse', 'FontSize', 9);
    xlim(ax, b/2*[-1.02 1.02]); ylim(ax, [min(xo) - 0.1, max(xo) + 0.1]);
    ylabel(ax, 'x [m]'); title(ax, sprintf('%s, \\alpha = %g^\\circ', ttl{k}, alphaDeg), 'FontWeight', 'normal');
end
xlabel(ax, 'y [m]');
cb = colorbar(ax); cb.Layout.Tile = 'east'; cb.Label.String = 'C_p';
saveFig(fig, figDir, 'pressoes_mapa');

%% 5. ficheiros de resultados
resDir = fullfile(root, 'results');
if ~exist(resDir, 'dir'), mkdir(resDir); end
writetable(PS, fullfile(resDir, 'pressoes_seccoes.csv'));
writetable(PM, fullfile(resDir, 'pressoes_mapa.csv'));
fprintf('alpha_eff nas secções: ');
fprintf('2y/b = %.1f -> %.3f graus;  ', [etaSec; aS]);
fprintf('\nMapa: %d secções da semiasa direita (+ raiz), C_p entre %.3f e %.3f\n', nY, lim);

function saveFig(fig, figDir, name)
exportgraphics(fig, fullfile(figDir, [name '.pdf']), 'ContentType', 'vector');
% PNG com print: o exportgraphics em modo batch (sem ecrã) dá tamanhos errados
set(fig, 'PaperPositionMode', 'auto');
print(fig, fullfile(figDir, [name '.png']), '-dpng', '-r200');
end
