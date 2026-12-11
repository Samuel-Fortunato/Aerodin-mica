function [wing, af, flight] = wingC212()
% WINGC212  Caso do exemplo dos slides (Tópico 5, secção 5): asa do
% CASA C-212 Aviocar ao nível do mar, V = 300 km/h.
%
% Troço central retangular (c = 2,50 m até y = 3,10 m) e troços exteriores
% trapezoidais até c_t = 1,25 m na ponta; b = 20,28 m, S = 41,90 m^2,
% sem torção.
%
% O perfil NACA 65(3)-218 entra através de uma reta ajustada aos valores
% que os slides dão no exemplo: cl(2 graus) = 0,361 e
% cl(alpha_eff = 1,358 / 1,375 / 1,415 graus) = 0,2878 / 0,2898 / 0,2943,
% o que dá dcl/dalpha = 0,1140 por grau e alpha_0 = -1,167 graus.
% Na gama de ângulos do exemplo (1,3 a 2 graus) a curva experimental é,
% na prática, uma reta.

b = 20.28;
wing.b    = b;
wing.S    = 41.90;
wing.xref = 0;
wing.c     = @(y) (abs(y) <= 3.10)*2.5 + ...
                  (abs(y) > 3.10).*(2.5 - 1.25*(abs(y) - 3.10)/(b/2 - 3.10));
wing.eps   = @(y) zeros(size(y));
wing.xc4   = @(y) zeros(size(y));
wing.delta = @(y) zeros(size(y));

slopeDeg = 0.1140;
af = airfoilLinear(slopeDeg*180/pi, 2 - 0.361/slopeDeg);

flight.Vinf = 83.33;
flight.rho  = 1.225;
end
