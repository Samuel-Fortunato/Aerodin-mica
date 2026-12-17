function cfg = config_C2()
% CONFIG_C2  Dados de entrada comuns a todos os estudos do C2.
% É o ÚNICO sítio onde se mudam geometria, perfis e condições de voo:
% todos os scripts em studies/ começam por chamar config_C2.
%
%   geometria:  CAD do grupo (geometry/wingSR22.m)
%   curvas 2D:  CFD OpenFOAM do C2, -10 a 20 graus de 1 em 1 grau,
%               cm convertido para c/4 (airfoils/airfoilCFD.m)
%
% Os coeficientes (CL, CD, CM, Cl, E) não dependem de V nem de rho; só as
% grandezas dimensionais (L, D, l(y), d(y)) dependem.

cfg.wing = wingSR22();
cfg.af   = airfoilCFD();

% condições de voo de referência = as do CFD:
%   V = 95 m/s e nu = 1,789e-5 m^2/s. Na atmosfera ISA, nu = 1,789e-5
%   corresponde a h ~ 2500 m: T = 271,9 K, mu = 1,710e-5 Pa s,
%   rho = 0,957 kg/m^3  (nu = mu/rho = 1,787e-5).
cfg.flight.Vinf = 95;          % [m/s]
cfg.flight.rho  = 0.957;       % [kg/m^3]  ISA, h = 2500 m

% discretização escolhida (estudo de convergência: N = 80)
cfg.N       = 80;
cfg.spacing = 'uniform';

% opções do solver
cfg.opts.tol     = 1e-8;
cfg.opts.maxIter = 50000;
end
