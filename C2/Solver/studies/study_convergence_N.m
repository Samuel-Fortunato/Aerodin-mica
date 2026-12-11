% STUDY_CONVERGENCE_N  Verificação do código: estudo de convergência em N.
%
% Enunciado: "para alpha = 5 graus, deve mostrar-se a variação de CL e de
% CDi em função do número de fatias N e justificar-se o valor de N
% escolhido."
%
% Para cada N corre-se o solver a alpha = 5 graus e compara-se com o valor
% do N mais fino. Faz-se para fatias uniformes (as dos slides) e, para
% comparação, para fatias em cosseno (mais finas nas pontas, onde Gamma
% varia mais depressa; exigem D muito menor, ver recommendedD).
%
% Saídas:  figures/convergencia_N.pdf,  results/convergencia_N.csv

if ~exist('makeFigures', 'var'), makeFigures = true; end
root = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(root));
cfg = config_C2();

alphaDeg = 5;
NuList   = [10 20 40 80 120 160 240 320];     % fatias uniformes
NcList   = [10 20 40 80 120 160];             % fatias em cosseno
tolCL    = 1e-3;     % critério: |CL(N)/CL(N_max) - 1|  < 0,1 %
tolCDi   = 5e-3;     %           |CDi(N)/CDi(N_max) - 1| < 0,5 %

runs = struct('spacing', {'uniform', 'cosine'}, 'N', {NuList, NcList});
for s = 1:numel(runs)
    Ns = runs(s).N; n = numel(Ns);
    runs(s).CL = NaN(n,1); runs(s).CDi = NaN(n,1);
    runs(s).iter = NaN(n,1); runs(s).D = NaN(n,1);
    for i = 1:n
        sec  = discretize(cfg.wing, Ns(i), runs(s).spacing);
        opts = cfg.opts;                     % D = recommendedD(sec)
        res  = solveLLT(sec, cfg.af, alphaDeg, cfg.flight, opts);
        out  = wingCoefficients(res, sec, cfg.wing, cfg.flight);
        if ~res.converged
            warning('N = %d (%s): %s', Ns(i), runs(s).spacing, res.status);
        end
        runs(s).CL(i) = out.CL;  runs(s).CDi(i) = out.CDi;
        runs(s).iter(i) = res.iter; runs(s).D(i) = res.opts.D;
    end
end

% ---- tabela e escolha de N (fatias uniformes) ------------------------------
u = runs(1);
eCL  = u.CL/u.CL(end) - 1;
eCDi = u.CDi/u.CDi(end) - 1;
fprintf('\nEstudo de convergência, alpha = %g graus (fatias uniformes)\n', alphaDeg);
fprintf('%6s %8s %7s %10s %11s %10s %10s\n', 'N', 'D', 'iter', 'CL', 'CDi', 'dCL [%]', 'dCDi [%]');
for i = 1:numel(u.N)
    fprintf('%6d %8.4f %7d %10.5f %11.6f %10.3f %10.3f\n', u.N(i), u.D(i), u.iter(i), ...
        u.CL(i), u.CDi(i), 100*eCL(i), 100*eCDi(i));
end
ok = find(abs(eCL) < tolCL & abs(eCDi) < tolCDi & u.N(:) < u.N(end), 1);
if ~isempty(ok)
    fprintf('Menor N que cumpre o critério (%.1f %% em CL, %.1f %% em CDi): N = %d\n', ...
        100*tolCL, 100*tolCDi, u.N(ok));
end
c = runs(2);
fprintf('\nFatias em cosseno (comparação)\n');
for i = 1:numel(c.N)
    fprintf('%6d %8.5f %7d %10.5f %11.6f\n', c.N(i), c.D(i), c.iter(i), c.CL(i), c.CDi(i));
end

% ---- ficheiro de resultados ------------------------------------------------
if ~exist(fullfile(root, 'results'), 'dir'), mkdir(fullfile(root, 'results')); end
fid = fopen(fullfile(root, 'results', 'convergencia_N.csv'), 'w');
fprintf(fid, 'spacing,N,D,iter,CL,CDi\n');
for s = 1:numel(runs)
    for i = 1:numel(runs(s).N)
        fprintf(fid, '%s,%d,%.6g,%d,%.8f,%.8f\n', runs(s).spacing, runs(s).N(i), ...
            runs(s).D(i), runs(s).iter(i), runs(s).CL(i), runs(s).CDi(i));
    end
end
fclose(fid);

% ---- figura -----------------------------------------------------------------
if makeFigures
    fig = figure('Units', 'centimeters', 'Position', [2 2 17 6.5]);
    subplot(1,2,1);
    semilogx(u.N, u.CL, 'o-', c.N, c.CL, 's--', 'LineWidth', 1.1); grid on;
    xlabel('N'); ylabel('C_L'); title('\alpha = 5^\circ');
    legend('fatias uniformes', 'fatias em cosseno', 'Location', 'southeast');
    subplot(1,2,2);
    semilogx(u.N, u.CDi, 'o-', c.N, c.CDi, 's--', 'LineWidth', 1.1); grid on;
    xlabel('N'); ylabel('C_{D_i}'); title('\alpha = 5^\circ');
    if ~exist(fullfile(root, 'figures'), 'dir'), mkdir(fullfile(root, 'figures')); end
    set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [17 6.5], 'PaperPosition', [0 0 17 6.5]);
    print(fig, fullfile(root, 'figures', 'convergencia_N.pdf'), '-dpdf');
end
