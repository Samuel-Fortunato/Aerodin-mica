function test_symmetry()
% TEST_SYMMETRY  Sem ailerons deflectidos o problema é simétrico: o solver
% (que NÃO impõe simetria) tem de dar Gamma(y) = Gamma(-y) e Cl = 0.
% Usa as curvas provisórias (não lineares) para testar também a interpolação.

wing = wingSR22();
af = airfoilProvisionalC1();
flight.Vinf = 94; flight.rho = 1.225;

sec = discretize(wing, 40);
r = solveLLT(sec, af, 5, flight, struct('tol', 1e-9));
assert(r.converged, 'nao convergiu');
o = wingCoefficients(r, sec, wing, flight);

asym = max(abs(r.Gamma - flipud(r.Gamma)))/max(abs(r.Gamma));
assert(asym < 1e-10, sprintf('Gamma nao simetrica: %.2e', asym));
assert(abs(o.Cl) < 1e-10, sprintf('Cl = %.2e (devia ser 0)', o.Cl));
end
