% PLOT_CFD_2D  Curvas 2D do perfil obtidas por CFD (OpenFOAM), para os
% slides: c_l(alpha), c_d(alpha) e c_m,c/4(alpha), lidas só do airfoilCFD.
%
% Os pontos marcados a vermelho são os que o CFD não convergiu: chegaram ao
% limite de 6000 iterações (coluna last_time do C2/cfd/summary.csv) e os
% coeficientes são a média das últimas amostras. São -10, -9, -8, 19 e 20
% graus (ver também o cabeçalho de airfoils/airfoilCFD.m).
%
% Saída: figures/cfd_2d.pdf e figures/cfd_2d.png

alphaNC = [-10 -9 -8 19 20];      % [graus] casos do CFD não convergidos

root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));
af = airfoilCFD();
t  = af.tbl;
a  = t.alphaDeg(:);
aF = (a(1):0.05:a(end)).';
[clF, cdF, cmF] = af.eval(deg2rad(aF), zeros(size(aF)));
nc = ismember(a, alphaNC);

fig = figure('Units', 'centimeters', 'Position', [2 2 24 8.5], 'Color', 'w', 'Visible', 'off');
try, theme(fig, 'light'); catch, end
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
Y  = {t.cl, t.cd, t.cm};  YF = {clF, cdF, cmF};
lab = {'c_l', 'c_d', 'c_{m,c/4}'};
cB = [0 0.447 0.741];
for k = 1:3
    ax = nexttile(tl); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    y = Y{k}(:);
    plot(ax, aF, YF{k}, '-', 'Color', cB, 'LineWidth', 1.2);
    plot(ax, a(~nc), y(~nc), 'o', 'Color', cB, 'MarkerFaceColor', cB, 'MarkerSize', 4);
    plot(ax, a(nc), y(nc), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
    xlabel(ax, '\alpha [^\circ]'); ylabel(ax, lab{k});
    set(ax, 'FontSize', 10); xlim(ax, [-10 20]);
end
lg = legend(nexttile(tl, 2), {'interpolação pchip', 'CFD convergido', 'CFD não convergido (6000 iterações)'}, ...
    'Orientation', 'horizontal', 'FontSize', 10);
lg.Layout.Tile = 'south';

figDir = fullfile(root, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
exportgraphics(fig, fullfile(figDir, 'cfd_2d.pdf'), 'ContentType', 'vector');
set(fig, 'PaperPositionMode', 'auto');
print(fig, fullfile(figDir, 'cfd_2d.png'), '-dpng', '-r200');
fprintf('CFD 2D: %d pontos, %d não convergidos (%s graus)\n', numel(a), nnz(nc), mat2str(a(nc).'));
