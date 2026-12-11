function test_elliptic()
% TEST_ELLIPTIC  Asa elíptica sem torção com curva linear: a teoria dá
% solução exata,
%   alpha_i = CL/(pi AR) constante,
%   CL  = a0 (alpha - alpha0) / (1 + a0/(pi AR)),
%   CDi = CL^2/(pi AR).

b = 11.67; S = 13.46; c0 = 4*S/(pi*b);
wing.b = b; wing.S = S; wing.xref = 0;
wing.c     = @(y) c0*sqrt(max(1 - (2*y/b).^2, 0));
wing.eps   = @(y) zeros(size(y));
wing.xc4   = @(y) zeros(size(y));
wing.delta = @(y) zeros(size(y));

a0 = 2*pi; alpha0 = -2; alpha = 5;
af = airfoilLinear(a0, alpha0);
flight.Vinf = 94; flight.rho = 1.225;
AR = b^2/S;
CLex  = a0*deg2rad(alpha - alpha0)/(1 + a0/(pi*AR));
CDiex = CLex^2/(pi*AR);

sec = discretize(wing, 80);
r = solveLLT(sec, af, alpha, flight, struct('tol', 1e-9));
assert(r.converged, 'nao convergiu');
o = wingCoefficients(r, sec, wing, flight);

eCL  = o.CL/CLex - 1;
eCDi = o.CDi/CDiex - 1;
assert(abs(eCL)  < 2e-3, sprintf('CL: erro relativo %.2e', eCL));
assert(abs(eCDi) < 2e-3, sprintf('CDi: erro relativo %.2e', eCDi));

% alpha_i constante longe das pontas (|y| < 0.8 b/2)
in = abs(sec.y) < 0.8*b/2;
aiEx = CLex/(pi*AR);
eAi = max(abs(r.alphaI(in)/aiEx - 1));
assert(eAi < 5e-3, sprintf('alpha_i nao constante: erro max %.2e', eAi));
end
