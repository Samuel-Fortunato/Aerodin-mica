% RUN_ALL  Corre tudo de uma vez: testes, exemplo e todos os estudos.
% Gera todas as figuras em figures/ (PDF/PNG) e os dados em results/ (CSV).
%
%   MATLAB (nvim/tmux):  matlab -batch "run_all"
%   ou, com o matlab.nvim, abrir este ficheiro e <Leader>mr
%
% Cada script corre dentro da função local runStudy, com o seu próprio
% workspace: vários estudos fazem "clear", que de outro modo apagaria as
% variáveis deste script. A ordem importa: study_airfoil_ailerons gera o
% modelo 2D dos ailerons que o study_ailerons lê.
%
% As figuras são criadas invisíveis (DefaultFigureVisible = off): assim o
% gestor de janelas não as redimensiona antes de serem exportadas.

root = fileparts(mfilename('fullpath'));
addpath(genpath(root));

scripts = {
    fullfile(root, 'run_tests.m')
    fullfile(root, 'exemplo.m')
    fullfile(root, 'studies', 'study_convergence_N.m')
    fullfile(root, 'studies', 'study_spanwise.m')
    fullfile(root, 'studies', 'study_planform.m')
    fullfile(root, 'studies', 'study_wing_curves.m')
    fullfile(root, 'studies', 'plot_cfd_2d.m')
    fullfile(root, 'studies', 'study_airfoil_ailerons.m')
    fullfile(root, 'studies', 'study_ailerons.m')
    fullfile(root, 'studies', 'study_aspect_ratio.m')
    fullfile(root, 'studies', 'study_pressures.m')
    fullfile(root, 'export_latex_results.m')
    };

visOld = get(groot, 'DefaultFigureVisible');
set(groot, 'DefaultFigureVisible', 'off');
% tema claro em todas as figuras: com o tema "auto" o MATLAB >= R2025a segue
% o tema escuro do sistema e as figuras saem com fundo preto.
% TemporaryValue só vale nesta sessão do MATLAB.
try
    s = settings;
    s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light';
catch
end
tAll = tic;
for i = 1:numel(scripts)
    [~, name] = fileparts(scripts{i});
    fprintf('\n==================== %s ====================\n', name);
    t = tic;
    runStudy(scripts{i});
    close all
    fprintf('-- %s terminado em %.1f s\n', name, toc(t));
end
set(groot, 'DefaultFigureVisible', visOld);

fprintf('\nTudo corrido em %.1f s. Figuras em %s:\n', toc(tAll), fullfile(root, 'figures'));
d = dir(fullfile(root, 'figures', '**', '*.pdf'));
for i = 1:numel(d)
    fprintf('  %s\n', erase(fullfile(d(i).folder, d(i).name), [fullfile(root, 'figures') filesep]));
end

function runStudy(f)
% corre o script f num workspace próprio (o desta função)
run(f);
end
