% EXEMPLO  Uma corrida do solver a alpha = 5 graus, com resumo no ecrã.
% Ponto de partida para perceber o código: segue os passos do diagrama
% de blocos (discretização -> solver -> pós-processamento).

root = fileparts(mfilename('fullpath'));
addpath(genpath(root));
cfg = config_C2();

% discretização da envergadura
sec = discretize(cfg.wing, cfg.N, cfg.spacing);

% solver iterativo (passos 1-6)
res = solveLLT(sec, cfg.af, 5, cfg.flight, cfg.opts);

% pós-processamento (eqs. 5.48-5.50)
out = wingCoefficients(res, sec, cfg.wing, cfg.flight);

fprintf('Perfil: %s\n', cfg.af.name);
fprintf('Asa: b = %.2f m, S = %.2f m^2, AR = %.2f, lambda = %.2f\n', ...
    cfg.wing.b, cfg.wing.S, cfg.wing.AR, cfg.wing.lambda);
fprintf('N = %d fatias (%s), D = %.3f, tol = %.0e\n', sec.N, sec.spacing, res.opts.D, res.opts.tol);
fprintf('Estado: %s em %d iterações\n\n', res.status, res.iter);
fprintf('CL  = %.4f\nCDi = %.5f\nCD0 = %.5f\nCD  = %.5f\nCM  = %.4f\nE   = %.2f\n', ...
    out.CL, out.CDi, out.CD0, out.CD, out.CM, out.E);
