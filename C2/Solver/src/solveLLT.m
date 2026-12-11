function res = solveLLT(sec, af, alphaDeg, flight, opts)
% SOLVELLT  Teoria da linha sustentadora não linear, resolvida de forma
% iterativa (slides, Figura 5.20 e eqs. 5.36-5.47).
%
%   res = solveLLT(sec, af, alphaDeg, flight)
%   res = solveLLT(sec, af, alphaDeg, flight, opts)
%
% Entradas
%   sec       discretização da asa (ver discretize)
%   af        perfil(s): [cl,cd,cm] = af.eval(alpha_eff, delta) (rad)
%   alphaDeg  ângulo de ataque da asa [graus]
%   flight    struct com Vinf [m/s] e rho [kg/m^3]
%   opts      (opcional) struct com:
%     .D        fator de relaxação, eq. (5.46)  (recommendedD(sec), que
%               dá 0.1 para fatias uniformes com N <= 100, como nos slides)
%     .tol      tolerância do critério de paragem (5.47)  (1e-6)
%     .maxIter  número máximo de iterações                (20000)
%     .Gamma0   circulação inicial [m^2/s]; vazio -> elíptica (5.36)-(5.37)
%     .scheme   diferenças finitas: 'slides' ou 'fd2'     ('slides')
%     .stallWindow  iterações sem melhoria do erro até se declarar
%                   estagnação (não convergência)         (1000)
%
% Saída (struct res), tudo nos pontos de controlo:
%   Gamma, alphaI, alphaEff, cl, cd, cm   (ângulos em rad)
%   GammaCalc  última Gamma_calc (antes da relaxação)
%   converged  true/false
%   status     'converged'
%              'diverged'   instabilidade NUMÉRICA: a circulação cresce sem
%                           limite porque D é grande demais para este N
%                           (ver recommendedD). Baixar D.
%              'stagnated'  o erro deixou de diminuir: não convergência
%                           FÍSICA, típica perto da perda (slides, p. 23)
%              'alphaEff fora da tabela'  alguma secção saiu da gama das
%                           curvas 2D (em geral também perto da perda)
%              'maxIter'    esgotou as iterações ainda a diminuir o erro
%   iter, errHist   número de iterações e histórico do erro (5.47)
%
% Passos (os mesmos do diagrama de blocos):
%   1. circulação inicial elíptica
%   2. ângulo induzido alpha_i(y)                  -> inducedAngle
%   3. ângulo efetivo alpha_eff = alpha + eps - alpha_i
%   4. coeficientes do perfil 2D em alpha_eff      -> af.eval
%   5. nova circulação Gamma_calc = 1/2 V c cl
%   6. erro; se > tol, relaxar e voltar ao passo 2

if nargin < 5, opts = struct(); end
opts = setDefault(opts, 'D', recommendedD(sec));
opts = setDefault(opts, 'tol', 1e-6);
opts = setDefault(opts, 'maxIter', 20000);
opts = setDefault(opts, 'Gamma0', []);
opts = setDefault(opts, 'scheme', 'slides');
opts = setDefault(opts, 'stallWindow', 1000);

V     = flight.Vinf;
alpha = deg2rad(alphaDeg);
b     = sec.b;
N     = sec.N;

% ---- Passo 1: distribuição inicial de circulação --------------------------
if isempty(opts.Gamma0)
    % elíptica, com Gamma_0 da raiz sem ângulo induzido, eqs. (5.36)-(5.37)
    clRoot = af.eval(alpha + sec.eps0, 0);
    if ~isfinite(clRoot)
        error('solveLLT: alpha = %.2f graus fora da tabela do perfil', alphaDeg);
    end
    Gamma0 = 0.5*V*sec.c0*clRoot;
    G = Gamma0*sqrt(1 - (2*sec.y/b).^2);
else
    G = opts.Gamma0(:);
end

errHist = NaN(opts.maxIter, 1);
Gcalc   = NaN(N, 1);
aI = NaN(N,1); aEff = aI; cl = aI; cd = aI; cm = aI;
status  = 'maxIter';
bestErr = Inf; iterBest = 0;
Gscale  = 1e-12*V*mean(sec.c);      % evita dividir por zero se Gamma = 0
Gcap    = 0.5*V*max(sec.c)*10;      % circulação impossível (cl = 10): divergência

for k = 1:opts.maxIter
    % divergência numérica (D demasiado grande para este N): a circulação
    % cresce sem limite. NÃO confundir com a não convergência perto da perda.
    if any(~isfinite(G)) || max(abs(G)) > Gcap
        status = 'diverged';
        break
    end

    % ---- Passo 2: ângulo de ataque induzido, eq. (5.41) -------------------
    aI = inducedAngle(G, sec.theta, b, V, opts.scheme);

    % ---- Passo 3: ângulo de ataque efetivo, eq. (5.33) --------------------
    aEff = alpha + sec.eps - aI;

    % ---- Passo 4: coeficientes do perfil 2D, eq. (5.43) -------------------
    [cl, cd, cm] = af.eval(aEff, sec.delta);
    if any(~isfinite(cl))
        status = 'alphaEff fora da tabela';
        break
    end

    % ---- Passo 5: nova circulação, eq. (5.45) -----------------------------
    Gcalc = 0.5*V*sec.c.*cl;

    % ---- Passo 6: critério de paragem, eq. (5.47) -------------------------
    err = max(abs(Gcalc - G))/max(max(abs(G)), Gscale);
    errHist(k) = err;
    if err < opts.tol
        status = 'converged';
        break
    end
    % deteção de estagnação: o erro deixou de diminuir (perto da perda)
    if err < bestErr*(1 - 1e-3)
        bestErr = err; iterBest = k;
    elseif k - iterBest > opts.stallWindow
        status = 'stagnated';
        break
    end

    % relaxação, eq. (5.46)
    G = (1 - opts.D)*G + opts.D*Gcalc;
end

res.alphaDeg  = alphaDeg;
res.Gamma     = G;
res.GammaCalc = Gcalc;      % última circulação calculada (eq. 5.45)
res.alphaI    = aI;
res.alphaEff  = aEff;
res.cl        = cl;
res.cd        = cd;
res.cm        = cm;
res.converged = strcmp(status, 'converged');
res.status    = status;
res.iter      = k;
res.errHist   = errHist(1:k);
res.opts      = opts;
end

function s = setDefault(s, field, value)
if ~isfield(s, field) || (isempty(s.(field)) && ~strcmp(field, 'Gamma0'))
    s.(field) = value;
end
end
