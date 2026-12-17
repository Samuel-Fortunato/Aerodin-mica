% STUDY_PLANFORM  Figura da forma em planta da asa (secção Modelização).
%
% Desenha a asa completa a partir de cfg.wing: bordo de ataque, bordo de
% fuga, linha a c/4 (tracejada) e os ailerons nas duas semiasas (área entre
% a charneira e o bordo de fuga). A corda relativa do aileron varia
% linearmente de caC_i (em y_a,i) a caC_e (em y_a,e):
%   x_LE(y) = x_c4(y) - c(y)/4,   x_BF = x_LE + c,   x_h = x_BF - (c_a/c) c
% Eixos: y em envergadura (horizontal), x para trás (vertical, invertido
% para o bordo de ataque ficar em cima).
%
% Saídas: figures/planta.pdf, figures/planta.png

root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));
cfg  = config_C2();
wing = cfg.wing;
b = wing.b; a = wing.aileron;

% ---- geometria --------------------------------------------------------------
y   = linspace(-b/2, b/2, 401).';
c   = wing.c(y);
xc4 = wing.xc4(y);
xLE = xc4 - c/4;
xTE = xLE + c;

% aileron direito (o esquerdo é o espelho)
ya   = linspace(a.yai, a.yae, 101).';
caC  = a.caC_i + (a.caC_e - a.caC_i)*(ya - a.yai)/(a.yae - a.yai);
caLE = wing.xc4(ya) - wing.c(ya)/4;
caTE = caLE + wing.c(ya);
caH  = caTE - caC.*wing.c(ya);          % charneira

% ---- figura -----------------------------------------------------------------
fig = figure('Units', 'centimeters', 'Position', [2 2 17 8.5], 'Color', 'w', 'Visible', 'off');
try, theme(fig, 'light'); catch, end              % MATLAB >= R2025a usa tema escuro
ax = axes(fig); hold(ax, 'on'); box(ax, 'on');
cAil = [0.85 0.33 0.10];
for s = [1 -1]                                    % s = 1 direita, -1 esquerda
    hA = fill(ax, s*[ya; flipud(ya)], [caH; flipud(caTE)], cAil, ...
        'FaceAlpha', 0.35, 'EdgeColor', cAil, 'LineWidth', 0.8);
end
% contorno da asa (bordo de ataque, bordo de fuga e pontas)
hLE = plot(ax, y, xLE, 'k-', 'LineWidth', 1.4);
hTE = plot(ax, y, xTE, 'b-', 'LineWidth', 1.4);
plot(ax, [-b/2 -b/2], [xLE(1) xTE(1)], 'k-', 'LineWidth', 1.4);
plot(ax, [ b/2  b/2], [xLE(end) xTE(end)], 'k-', 'LineWidth', 1.4);
hC4 = plot(ax, y, xc4, 'k--', 'LineWidth', 1.0);
plot(ax, [0 0], [xLE(1) xTE(1)] + [-0.15 0.15], 'k-.', 'LineWidth', 0.6);   % plano de simetria

axis(ax, 'equal');
set(ax, 'YDir', 'reverse', 'FontSize', 9);
xlabel(ax, 'y [m]'); ylabel(ax, 'x [m]');
xlim(ax, b/2*[-1.06 1.36]);
ylim(ax, [min(xLE) - 0.85, max(xTE) + 1.0]);

% ---- cotas --------------------------------------------------------------------
cr = wing.c(0); ct = wing.c(b/2);
xTop = min(xLE) - 0.35;                              % linha de cota da envergadura
cota(ax, [-b/2 b/2], [xTop xTop], sprintf('b = %.2f m', b), 'above');
% c_r (na raiz) e c_t (na ponta direita)
cota(ax, [0.25 0.25], [xLE(201) xTE(201)], sprintf('c_r = %.3f m', cr), 'right');
cota(ax, [b/2 + 0.2, b/2 + 0.2], [xLE(end) xTE(end)], sprintf('c_t = %.3f m', ct), 'right');
% y_a,i e y_a,e (semiasa direita, medidos a partir do plano de simetria)
xA1 = max(xTE) + 0.45; xA2 = max(xTE) + 0.9;
cota(ax, [0 a.yai], [xA1 xA1], sprintf('y_{a,i} = %.2f m', a.yai), 'above');
cota(ax, [0 a.yae], [xA2 xA2], sprintf('y_{a,e} = %.2f m', a.yae), 'above');
for yy = [a.yai a.yae]
    plot(ax, [yy yy], [wing.xc4(yy) + 0.75*wing.c(yy), xA2], ':', 'Color', [0.4 0.4 0.4]);
end

legend(ax, [hLE hTE hC4 hA], {'bordo de ataque', 'bordo de fuga', 'linha a c/4', ...
    sprintf('ailerons (c_a/c = %.3f a %.3f)', a.caC_i, a.caC_e)}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'NumColumns', 2, 'FontSize', 8);

% ---- guardar -------------------------------------------------------------------
figDir = fullfile(root, 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end
exportgraphics(fig, fullfile(figDir, 'planta.pdf'), 'ContentType', 'vector');
% PNG com print: o exportgraphics em modo batch (sem ecrã) dá tamanhos errados
set(fig, 'PaperPositionMode', 'auto');
print(fig, fullfile(figDir, 'planta.png'), '-dpng', '-r300');
fprintf('Forma em planta: b = %.2f m, S = %.3f m^2, c_r = %.3f m, c_t = %.3f m, MAC = %.3f m\n', ...
    b, wing.S, cr, ct, wing.MAC);

function cota(ax, yy, xx, txt, where)
% linha de cota com setas nas pontas e texto
plot(ax, yy, xx, 'k-', 'LineWidth', 0.6, 'HandleVisibility', 'off');
plot(ax, yy, xx, 'k.', 'MarkerSize', 7, 'HandleVisibility', 'off');
ym = mean(yy); xm = mean(xx);
switch where
    case 'above', text(ax, ym, xm - 0.02, txt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    case 'below', text(ax, ym, xm + 0.03, txt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 8);
    case 'right', text(ax, yy(1) + 0.08, xm, txt, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'FontSize', 8);
end
end
