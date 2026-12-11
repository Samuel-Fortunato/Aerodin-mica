function test_slides_C212()
% TEST_SLIDES_C212  O solver reproduz o exemplo dos slides (C-212, N = 8,
% alpha = 2 graus, D = 0,1, tolerância 1e-3).
% Valores de referência: slides, Tópico 5, pp. 19-24 (semiasa direita,
% da raiz para a ponta).

[wing, af, flight] = wingC212();
sec = discretize(wing, 8);
R = 5:8;                                   % semiasa direita, raiz -> ponta

% primeira iteração (passos 1 a 6 com a circulação elíptica)
r1 = solveLLT(sec, af, 2, flight, struct('maxIter', 1, 'D', 0.1));
check(rad2deg(r1.alphaI(R)), [0.642 0.642 0.625 0.585], 0.0015, 'alpha_i (1.a iteracao) [graus]');
check(r1.GammaCalc(R),       [30.0 28.5 23.2 18.1],     0.06,   'Gamma_calc (1.a iteracao) [m^2/s]');
check(r1.Gamma(R(1)),        36.6,                      0.06,   'Gamma relaxada na raiz [m^2/s]');

% solução convergida
r = solveLLT(sec, af, 2, flight, struct('tol', 1e-3, 'D', 0.1));
assert(r.converged, 'nao convergiu');
assert(abs(r.iter - 44) <= 1, sprintf('iteracoes: %d (slides: 44)', r.iter));
check(r.Gamma(R), [31.3 29.8 24.2 17.9], 0.06, 'Gamma convergida [m^2/s]');

o = wingCoefficients(r, sec, wing, flight);
check(o.L/1e3,  51.1,   0.06,   'L [kN]');
check(o.Di/1e3, 0.48,   0.006,  'Di [kN]');
check(o.CL,     0.287,  6e-4,   'CL');
check(o.CDi,    0.0027, 6e-5,   'CDi');
end

function check(val, ref, tol, what)
err = max(abs(val(:) - ref(:)));
assert(err <= tol, sprintf('%s: erro %.4g > %.4g\n  obtido: %s\n  slides: %s', ...
    what, err, tol, mat2str(val(:).', 4), mat2str(ref(:).', 4)));
end
