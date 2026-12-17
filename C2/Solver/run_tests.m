% RUN_TESTS  Corre todos os testes de verificação do solver.
%   MATLAB:  matlab -batch "run_tests"
%   Octave:  octave --no-gui --eval "run_tests"
% Termina com erro se algum teste falhar (útil para o Claude Code).

root = fileparts(mfilename('fullpath'));
addpath(genpath(root));

tests = {'test_slides_C212', 'test_elliptic', 'test_glauert', ...
         'test_symmetry', 'test_antisymmetric', 'test_airfoilTable_delta'};
nFail = 0;
for i = 1:numel(tests)
    try
        feval(tests{i});
        fprintf('PASS  %s\n', tests{i});
    catch err
        nFail = nFail + 1;
        fprintf('FAIL  %s\n      %s\n', tests{i}, strrep(err.message, sprintf('\n'), sprintf('\n      ')));
    end
end
fprintf('\n%d/%d testes passaram\n', numel(tests) - nFail, numel(tests));
if nFail > 0
    error('run_tests: %d teste(s) falharam', nFail);
end
