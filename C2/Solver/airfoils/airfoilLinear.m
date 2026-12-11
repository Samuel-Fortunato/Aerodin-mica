function af = airfoilLinear(a0, alpha0Deg, cd0, cm0, tau)
% AIRFOILLINEAR  Perfil com curva de sustentação linear (sem perda).
%
%   af = airfoilLinear(a0, alpha0Deg)
%   af = airfoilLinear(a0, alpha0Deg, cd0, cm0, tau)
%
%   cl = a0 (alpha - alpha0 + tau*delta)    (a0 em 1/rad)
%   cd = cd0 (constante),  cm = cm0 (constante)
%
% tau é a eficácia do aileron da teoria dos perfis delgados:
%   Delta alpha0 = -tau*delta,  tau = 1 - (theta_h - sin theta_h)/pi.
%
% Serve para os testes de verificação (asa elíptica, Glauert, simetria)
% e para desenvolver o código antes de haver curvas reais.
%
% Interface comum a todos os perfis (ver também airfoilTable):
%   [cl, cd, cm] = af.eval(alpha, delta)   alpha, delta em rad (vetores)
%   af.alphaStall, af.clMax                ponto de perda do perfil 2D
%                                          (sem aileron)

if nargin < 3 || isempty(cd0), cd0 = 0; end
if nargin < 4 || isempty(cm0), cm0 = 0; end
if nargin < 5 || isempty(tau), tau = 0; end

p.a0 = a0; p.alpha0 = deg2rad(alpha0Deg); p.cd0 = cd0; p.cm0 = cm0; p.tau = tau;

af.name       = sprintf('linear (a0 = %.3f/rad, alpha0 = %.2f deg)', a0, alpha0Deg);
af.eval       = @(alpha, delta) evalLinear(p, alpha, delta);
af.alphaStall = Inf;
af.clMax      = Inf;
af.alphaRange = [-Inf, Inf];
af.p          = p;
end

function [cl, cd, cm] = evalLinear(p, alpha, delta)
alpha = alpha(:); delta = delta(:);
cl = p.a0*(alpha - p.alpha0 + p.tau*delta);
cd = p.cd0*ones(size(alpha));
cm = p.cm0*ones(size(alpha));
end
