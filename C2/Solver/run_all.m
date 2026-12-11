% RUN_ALL  Corre tudo de uma vez: testes, exemplo e os dois estudos.
% Gera todas as figuras em figures/ (PDF) e os dados em results/ (CSV).
%
%   MATLAB (nvim/tmux):  matlab -batch "run_all"
%   ou, com o matlab.nvim, abrir este ficheiro e <Leader>mr

root = fileparts(mfilename('fullpath'));
addpath(genpath(root));

run_tests
exemplo
run(fullfile(root, 'studies', 'study_convergence_N.m'))
run(fullfile(root, 'studies', 'study_spanwise.m'))

fprintf('\nFiguras em %s\n', fullfile(root, 'figures'));
d = dir(fullfile(root, 'figures', '*.pdf'));
fprintf('  %s\n', d.name);
