function test_glauert()
% TEST_GLAUERT  Asa trapezoidal (geometria do SR22) com curva linear:
% o solver iterativo tem de concordar com a solução de Glauert (séries de
% Fourier), que é um método independente.

wing = wingSR22();
a0 = 2*pi; alpha0 = -2; alpha = 5;
af = airfoilLinear(a0, alpha0);
flight.Vinf = 94; flight.rho = 1.225;

ref = glauertReference(wing, a0, alpha0, alpha, 160);
sec = discretize(wing, 80);
r = solveLLT(sec, af, alpha, flight, struct('tol', 1e-9));
assert(r.converged, 'nao convergiu');
o = wingCoefficients(r, sec, wing, flight);

eCL  = o.CL/ref.CL - 1;
eCDi = o.CDi/ref.CDi - 1;
assert(abs(eCL)  < 3e-3, sprintf('CL: erro relativo %.2e vs Glauert', eCL));
assert(abs(eCDi) < 1e-2, sprintf('CDi: erro relativo %.2e vs Glauert', eCDi));
end
