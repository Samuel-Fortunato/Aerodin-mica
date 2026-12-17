# C2 — Linha sustentadora não linear (Aerodinâmica, UA)

Solver da teoria da linha sustentadora de Prandtl, versão não linear e
iterativa, para a asa do Cirrus SR22. MATLAB, compatível com Octave.
O método segue **exatamente** os slides do Tópico 5 (eqs. 5.35–5.50);
os números das equações estão nos comentários do código.

## Comandos

- Tudo de uma vez (testes + exemplo + estudos + figuras): `matlab -batch "run_all"`
- Testes: `matlab -batch "run_tests"`  ou  `octave --no-gui --eval "run_tests"`
- Exemplo: `matlab -batch "exemplo"`
- Estudos (geram figuras em `figures/` e CSV em `results/`): `studies/study_*.m`
  (ordem e dependências em `run_all.m`; o que cada um cumpre em `REQUISITOS.md`)

Correr `run_tests` depois de QUALQUER alteração em `src/`, `airfoils/` ou
`geometry/`. Os 6 testes têm de passar.

## Estrutura

- `config_C2.m` — único sítio com geometria, perfis, condições de voo, N.
- `geometry/` — `wingSR22` (geometria do CAD), `wingPiecewise`, `wingTrapezoid`,
  `aileronDelta`.
- `airfoils/` — interface comum `[cl,cd,cm] = af.eval(alpha, delta)`;
  `airfoilCFD` (curvas 2D do CFD do C2, `C2/cfd/summary.csv`, cm convertido
  para c/4 — é o perfil usado nos resultados), `airfoilTable` (tabelas),
  `airfoilLinear` (testes), `airfoilProvisionalC1` (antigo, só para testes).
- Condições de voo: V = 95 m/s, rho = 0,957 kg/m^3 (ISA 2500 m, a mesma
  viscosidade cinemática do CFD).
- `src/` — `discretize`, `inducedAngle` (5.38–5.42), `fdDeriv`,
  `solveLLT` (passos 1–6, 5.36–5.47), `wingCoefficients` (5.48–5.50),
  `sweepAlpha`, `recommendedD`.
- `tests/` — C-212 dos slides, asa elíptica, Glauert, simetria, antissimetria,
  interpolação em delta das tabelas dos ailerons.

## Convenções (não mudar sem perguntar)

- Ângulos em **radianos** dentro do código; graus só em entradas
  `alphaDeg`, tabelas de perfis e figuras.
- SI em tudo. `y > 0` = semiasa direita; `y = (b/2) cos(theta)`
  (theta = 0 na ponta direita, como nos slides).
- `delta > 0` = bordo de fuga para baixo; ailerons: +delta_a à direita,
  −delta_a à esquerda. `x` positivo para trás.
- Vetores coluna, ordenados de y = −b/2 para y = +b/2.
- Asa completa, sem impor simetria.
- Não extrapolar curvas 2D em silêncio: fora da tabela → NaN → o solver
  pára com `status = 'alphaEff fora da tabela'`.

## Interfaces partilhadas com o grupo

- Geometria: struct `wing` com `b, S, cbar, xref` e funções de y
  `c(y), eps(y), xc4(y), delta(y)` (ver `wingTrapezoid`).
- Perfis: struct `af` com `eval(alpha, delta)`, `alphaStall`, `clMax`.
  Ailerons: `airfoilTable` com uma tabela por delta (−5, −2, 0, 2, 5 graus).
- Solver: `res = solveLLT(sec, af, alphaDeg, flight, opts)` e
  `out = wingCoefficients(res, sec, wing, flight)`.

## Notas numéricas

- Relaxação: `D = recommendedD(sec)`. Fatias uniformes: 0.1 até N ≈ 100,
  depois 10/N. Fatias em cosseno precisam de D ≈ 30/N².
- `status = 'diverged'` é instabilidade numérica (D grande demais);
  `'stagnated'` / `'alphaEff fora da tabela'` acontecem perto da perda
  (não convergência física, slides p. 23).

## Regras de uso de IA (enunciado do C2)

- Permitido (declarar): geometria, discretização, interpolação, figuras,
  correção/otimização de código, desde que o estudante perceba e valide.
- **Proibido**: análise de resultados e explicações físicas. Não escrever
  texto de interpretação para o relatório.
- Registar cada intervenção em `AI_USAGE.md`.
