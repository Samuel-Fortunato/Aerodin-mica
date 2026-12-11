function test_antisymmetric()
% TEST_ANTISYMMETRIC  Deflexão assimétrica dos ailerons com curva LINEAR.
%
% O problema linear separa-se numa parte simétrica (alpha) e noutra
% antissimétrica (ailerons). A parte antissimétrica dá Gamma ímpar em y, que
% não contribui para L. Por isso, com curvas lineares:
%   - CL não muda com delta_a (a menos do erro numérico);
%   - CDi aumenta (é quadrático em Gamma);
%   - com +delta_a à direita, a semiasa direita sustenta mais -> Cl < 0;
%   - Cl concorda com a solução de Glauert.

wing = wingSR22();
b = wing.b;
yai = 0.60*b/2; yae = 0.95*b/2;              % ailerons de teste
tau = 0.5;                                    % eficácia de teste
af = airfoilLinear(2*pi, -2, 0, 0, tau);
flight.Vinf = 94; flight.rho = 1.225;

sec0 = discretize(wing, 80);
r0 = solveLLT(sec0, af, 5, flight, struct('tol', 1e-10));
o0 = wingCoefficients(r0, sec0, wing, flight);

wingA = wing;
wingA.delta = @(y) aileronDelta(y, yai, yae, 5);
secA = discretize(wingA, 80);
rA = solveLLT(secA, af, 5, flight, struct('tol', 1e-10));
assert(rA.converged, 'nao convergiu');
oA = wingCoefficients(rA, secA, wingA, flight);

assert(abs(oA.CL/o0.CL - 1) < 1e-6, sprintf('CL mudou: %.3e', oA.CL/o0.CL - 1));
assert(oA.CDi > o0.CDi, 'CDi devia aumentar com a deflexao');
assert(oA.Cl < 0, 'Cl devia ser negativo (+delta_a a direita)');

ref = glauertReference(wingA, 2*pi, -2, 5, 160, tau);
eCl = oA.Cl/ref.Cl - 1;
assert(abs(eCl) < 2e-2, sprintf('Cl: erro relativo %.2e vs Glauert', eCl));
end
