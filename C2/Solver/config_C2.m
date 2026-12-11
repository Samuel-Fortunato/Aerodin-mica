function cfg = config_C2()
% CONFIG_C2  Dados de entrada comuns a todos os estudos do C2.
% É o ÚNICO sítio onde se mudam geometria, perfis e condições de voo:
% todos os scripts em studies/ começam por chamar config_C2.
%
% *** PROVISÓRIO ***  Trocar quando houver:
%   - geometria final da asa          -> geometry/wingSR22.m
%   - curvas 2D finais (cl, cd, cm)    -> substituir airfoilProvisionalC1
%   - condições de cruzeiro (altitude, densidade, Re)

cfg.wing = wingSR22();
cfg.af   = airfoilProvisionalC1();

% condições de voo de referência
% PROVISÓRIO: V do C1 (340 km/h) e densidade ao nível do mar (ISA).
% Substituir pela densidade à altitude de cruzeiro.
cfg.flight.Vinf = 340/3.6;     % [m/s]
cfg.flight.rho  = 1.225;       % [kg/m^3]

% discretização escolhida (fixar depois do estudo de convergência)
cfg.N       = 80;
cfg.spacing = 'uniform';

% opções do solver
cfg.opts.tol     = 1e-8;
cfg.opts.maxIter = 50000;
end
