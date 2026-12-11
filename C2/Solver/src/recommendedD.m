function D = recommendedD(sec)
% RECOMMENDEDD  Fator de relaxação seguro para a discretização usada.
%
%   D = recommendedD(sec)
%
% A iteração de ponto fixo (eq. 5.46) só converge se
%       D < 2 / (1 + lambda_max),
% onde lambda_max é o maior valor próprio do problema linearizado
% (Gamma -> alpha_i -> cl -> Gamma_calc). lambda_max é dominado pelas
% fatias junto às pontas, onde theta é pequeno:
%   - fatias uniformes em y:  lambda_max cresce ~ N    ->  D ~ 1/N
%   - fatias em cosseno:      lambda_max cresce ~ N^2  ->  D ~ 1/N^2
% As constantes abaixo foram verificadas numericamente para a asa do SR22
% (cl_alpha ~ 2 pi). Com D = 0.1 (valor dos slides) a iteração com fatias
% uniformes é estável até N ~ 160 e diverge com N = 320.

switch sec.spacing
    case 'uniform', D = min(0.1, 10/sec.N);
    case 'cosine',  D = min(0.1, 30/sec.N^2);
    otherwise,      D = 0.1;
end
end
