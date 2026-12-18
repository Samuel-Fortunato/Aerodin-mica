% STUDY_SPANWISE  Distribuições ao longo da envergadura e início da perda.
%
% Enunciado: "Para alpha = 0, 5, 10 graus e para um ângulo próximo da perda,
% devem representar-se ao longo da envergadura a distribuição de
% sustentação cl(y) (ou Gamma(y)) e o ângulo de ataque induzido alpha_i(y).
% Deve indicar-se em que secção da asa se inicia a perda e explicar-se
% porquê."
%
% 1. Varrimento fino em alpha (com continuação) para encontrar:
%    - o primeiro alpha em que alguma secção atinge o alpha de perda do
%      perfil 2D (alpha_eff >= alpha_stall)  ->  início da perda e onde;
%      a "margem" é max_y [alpha_eff(y) - alpha_stall] (negativa = nenhuma
%      secção em perda) e 2|y|/b é a secção onde essa margem é maior;
%    - o CL máximo da asa e o alpha a que ocorre.
% 2. Distribuições cl(y), alpha_i(y) e alpha_eff(y) para alpha = 0, 5, 10
%    graus e para o ângulo próximo da perda.
%
% Saídas:  figures/distribuicoes_envergadura.pdf, figures/CL_alpha.pdf
%          results/varrimento_alpha.csv, results/distribuicoes_envergadura.csv

if ~exist('makeFigures', 'var'), makeFigures = true; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));
cfg = config_C2();
sec = discretize(cfg.wing, cfg.N, cfg.spacing);
af  = cfg.af;

% ---- 1. varrimento em alpha -------------------------------------------------
alphaList = 0:0.25:20;
sw = sweepAlpha(sec, cfg.wing, af, alphaList, cfg.flight, cfg.opts);

fprintf('\nVarrimento em alpha (N = %d, %s)\n', cfg.N, cfg.spacing);
fprintf('%7s %9s %12s %9s %7s  %s\n', 'alpha', 'CL', 'margem [deg]', '2|y|/b', 'iter', 'estado');
for i = 1:numel(alphaList)
    if mod(alphaList(i), 1) == 0 || ~sw.converged(i)
        fprintf('%7.2f %9.4f %12.2f %9.2f %7d  %s\n', alphaList(i), sw.CL(i), ...
            sw.stallMargin(i), 2*abs(sw.yStall(i))/cfg.wing.b, sw.iter(i), sw.status{i});
    end
end

conv = sw.converged;
iOnset = find(conv & sw.stallMargin >= 0, 1);
CLm = sw.CL; CLm(~conv) = NaN;
[CLmax, iMax] = max(CLm);
fprintf('\nPerfil 2D: cl_max = %.3f a alpha = %.2f graus\n', af.clMax, rad2deg(af.alphaStall));
if ~isempty(iOnset)
    fprintf('Início da perda: alpha = %.2f graus, na secção y = %.2f m (2y/b = %.2f)\n', ...
        alphaList(iOnset), sw.yStall(iOnset), 2*abs(sw.yStall(iOnset))/cfg.wing.b);
else
    fprintf('Nenhuma secção atingiu alpha_stall do perfil na gama calculada.\n');
end
fprintf('CL_max da asa = %.4f a alpha = %.2f graus\n', CLmax, alphaList(iMax));
iFirstFail = find(~conv, 1);
if ~isempty(iFirstFail)
    fprintf('Primeiro alpha sem convergência: %.2f graus (%s)\n', ...
        alphaList(iFirstFail), sw.status{iFirstFail});
end

% ---- 2. distribuições ao longo da envergadura ------------------------------
alphaNear = alphaList(iMax);                 % ângulo próximo da perda
alphaPlot = [0 5 10 alphaNear];
D = struct('alphaDeg', {}, 'y', {}, 'cl', {}, 'alphaI', {}, 'alphaEff', {}, 'Gamma', {});
for k = 1:numel(alphaPlot)
    i = find(abs(alphaList - alphaPlot(k)) < 1e-9, 1);
    r = sw.res{i};
    D(k).alphaDeg = alphaPlot(k);
    D(k).y = sec.y; D(k).cl = r.cl; D(k).Gamma = r.Gamma;
    D(k).alphaI = rad2deg(r.alphaI); D(k).alphaEff = rad2deg(r.alphaEff);
    if ~r.converged
        warning('alpha = %g graus não convergiu (%s)', alphaPlot(k), r.status);
    end
end

% ---- ficheiros de resultados ------------------------------------------------
if ~exist(fullfile(root, 'results'), 'dir'), mkdir(fullfile(root, 'results')); end
fid = fopen(fullfile(root, 'results', 'varrimento_alpha.csv'), 'w');
fprintf(fid, 'alpha_deg,CL,CDi,CD0,CD,CM,E,converged,stall_margin_deg,y_max_margin_m\n');
for i = 1:numel(alphaList)
    fprintf(fid, '%.2f,%.6f,%.7f,%.7f,%.7f,%.6f,%.4f,%d,%.4f,%.4f\n', alphaList(i), ...
        sw.CL(i), sw.CDi(i), sw.CD0(i), sw.CD(i), sw.CM(i), sw.E(i), sw.converged(i), ...
        sw.stallMargin(i), sw.yStall(i));
end
fclose(fid);
fid = fopen(fullfile(root, 'results', 'distribuicoes_envergadura.csv'), 'w');
fprintf(fid, 'alpha_deg,y_m,cl,Gamma_m2s,alpha_i_deg,alpha_eff_deg\n');
for k = 1:numel(D)
    for j = 1:numel(D(k).y)
        fprintf(fid, '%.2f,%.5f,%.6f,%.6f,%.6f,%.6f\n', D(k).alphaDeg, D(k).y(j), ...
            D(k).cl(j), D(k).Gamma(j), D(k).alphaI(j), D(k).alphaEff(j));
    end
end
fclose(fid);

% ---- figura -----------------------------------------------------------------
if makeFigures
    b = cfg.wing.b;
    lab = arrayfun(@(a) sprintf('\\alpha = %g^\\circ', a), alphaPlot, 'UniformOutput', false);
    fig = figure('Units', 'centimeters', 'Position', [2 2 17 14], 'Color', 'w');
    tl = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');

    ax1 = nexttile(tl); hold on; grid on; box on;
    for k = 1:numel(D), plot(2*D(k).y/b, D(k).cl, 'LineWidth', 1.2); end
    plot([-1 1], af.clMax*[1 1], 'k--', 'LineWidth', 1.6);
    xlabel('2y/b'); ylabel('c_l(y)');
    lg = legend(ax1, [lab, {'c_{l,max} (2D)'}], 'NumColumns', 3);
    lg.Layout.Tile = 'south';

    nexttile(tl); hold on; grid on; box on;
    for k = 1:numel(D), plot(2*D(k).y/b, D(k).alphaI, 'LineWidth', 1.2); end
    xlabel('2y/b'); ylabel('\alpha_i(y) [^\circ]');

    if ~exist(fullfile(root, 'figures'), 'dir'), mkdir(fullfile(root, 'figures')); end
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [17 14], 'PaperPosition', [0 0 17 14]);
    print(fig, fullfile(root, 'figures', 'distribuicoes_envergadura.pdf'), '-dpdf');

    % CL(alpha) do varrimento, com os casos que não convergiram marcados
    fig2 = figure('Units', 'centimeters', 'Position', [2 2 12 8]);
    hold on; grid on; box on;
    plot(alphaList(conv), sw.CL(conv), '.-', 'LineWidth', 1.1, 'MarkerSize', 8);
    plot(alphaList(~conv), sw.CL(~conv), 'rx', 'MarkerSize', 6);
    xlabel('\alpha [^\circ]'); ylabel('C_L');
    legend('convergiu', 'não convergiu', 'Location', 'northwest');
    set(fig2, 'PaperUnits', 'centimeters', 'PaperSize', [12 8], 'PaperPosition', [0 0 12 8]);
    print(fig2, fullfile(root, 'figures', 'CL_alpha.pdf'), '-dpdf');
end
