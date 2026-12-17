# Requisitos do C2 → ficheiros que os cumprem

Cruzamento entre o template do relatório (`C2/relatorio/secoes/*.tex`), a grelha
(`C2/criterios_avaliacao.docx`) e o que o código gera. Tudo é gerado por
`matlab -batch "run_all"` (em `C2/Solver`). Figuras em `figures/`, dados em `results/`.

Estado: ✅ gerado e no relatório · 🟡 gerado, mas ainda não está no relatório · ❌ falta

## Introdução

| Requisito | Ficheiro | Estado |
|---|---|---|
| Aeronave e condições de voo de referência (V, altitude, ρ, Re) | `config_C2.m` (V = 95 m/s, ρ = 0,957 kg/m³, ISA 2500 m, ν = 1,789e-5 m²/s, Re = 5,3e6 com c = 1 m) | ❌ texto por escrever em `02_introducao.tex`; a fonte da altitude está por confirmar |

## Modelização

| Requisito | Ficheiro | Estado |
|---|---|---|
| Tabela de parâmetros geométricos com fontes | `geometry/wingSR22.m` → Tabela `tab:asa_sr22` | ✅ valores preenchidos (ailerons medidos no CAD, onde são corpos separados); ❌ atualizar o parágrafo das fontes |
| Forma em planta com c/4, c(y) e ailerons | `figures/planta.pdf` (`study_planform.m`) | ✅ |
| Perfis e torção ao longo da envergadura | `wingSR22.m` (torção 0, mesmo perfil) | ✅ torção na tabela; ❌ texto sobre o perfil |
| Curvas 2D do perfil (CFD) | `airfoils/airfoilCFD.m`, `C2/cfd/summary.csv` | 🟡 aparecem sobrepostas em `curvas_asa_*.pdf`; ❌ falta dizer de onde vêm e a hipótese do CofR |
| Procedimento para os ailerons deflectidos | `study_airfoil_ailerons.m` | ❌ texto |
| c_l(α) para δ = −5, −2, 0, 2, 5° | `figures/airfoil_ailerons/aileron_CL_2D.pdf` (+ `aileron_CD_CM_2D.pdf`) | 🟡 |

## Procedimento

| Requisito | Ficheiro | Estado |
|---|---|---|
| Diagrama de blocos com entradas e saídas | — | ❌ |
| Parâmetros numéricos (N, pontos de controlo, tol, maxIter, D) e critério de não convergência | `config_C2.m`, `src/solveLLT.m` | ❌ texto |
| Convergência de C_L e C_Di com N a 5° | `figures/convergencia_N.pdf`, `results/convergencia_N.csv` | 🟡 |

## Resultados

| Requisito | Ficheiro | Estado |
|---|---|---|
| C_L(α) com c_l 2D da raiz, −10 a 20° | `figures/curvas_asa_CL.pdf` | ✅ |
| C_M,c/4(α) com c_m,c/4 2D | `figures/curvas_asa_CM.pdf` | ✅ |
| C_D(α) com C_D0 e C_Di | `figures/curvas_asa_CD.pdf` | ✅ |
| Polar C_L(C_D) | `figures/curvas_asa_polar.pdf` | ✅ |
| E(α) | `figures/curvas_asa_E.pdf` | ✅ |
| Dados das curvas | `results/wing_curves.csv` | ✅ |
| C_Lα, α_L0, C_L,max, E_max da asa e do perfil 2D | `results/parametros.csv`, `results/parametros.tex` (Tabela `tab:parametros`) | ✅ tabela; ❌ explicação física dos efeitos 3D |
| c_l(y) e α_i(y) a 0, 5, 10° e perto da perda | `figures/distribuicoes_envergadura.pdf` (`study_spanwise.m`) | 🟡 |
| Secção onde começa a perda e α a partir do qual não converge | `results/varrimento_alpha.csv`, saída de `study_spanwise.m`, `figures/CL_alpha.pdf` | 🟡 números; ❌ explicação |
| C_p(x/c) em 3 secções a 5° | `figures/pressoes_Cp_seccoes.pdf`, `results/pressoes_seccoes.csv` | ✅ figura; ❌ análise |
| Mapa de C_p no extradorso e no intradorso | `figures/pressoes_mapa.pdf`, `results/pressoes_mapa.csv` | ✅ figura; ❌ análise |
| Polares e E(α) para vários Λ | `figures/aspect_ratio/AR_polar.pdf`, `AR_efficiency.pdf` | 🟡 |
| E_max(Λ) | `figures/aspect_ratio/AR_efficiency_max.pdf`, `results/aspect_ratio/efficiency_max_AR.csv` | 🟡 |
| Ailerons: c_l(y) e d(y) para δa = 0, 2, 5° | `figures/ailerons/aileron_lift_span.pdf`, `aileron_drag_span.pdf` | 🟡 |
| Ailerons: C_L, C_D, C_Di, C_l | `results/ailerons/asymmetric_coefficients.csv`, `rolling_moment.csv` | 🟡 |

## Resto da grelha

| Requisito | Estado |
|---|---|
| Resumo (≤ 250 palavras, com C_Lα, C_L,max, E_max, alongamento, ailerons) | ❌ |
| Conclusões | ❌ |
| Referências além das notas da UC | ❌ `easa_tcds`, `blueprint_sr22` e `poh_sr22` são citadas mas não existem em `07_referencias.tex` |
| ≤ 15 páginas, todas as figuras explicadas no texto | ❌ verificar no fim; há `\tbd{análise: ...}` em cada figura nova |
| Declaração do uso de IA | `AI_USAGE.md` (registo); ❌ falta a frase no relatório |

## Por decidir ou confirmar

- ~~CofR do CFD~~ ✅ confirmado (17/12/2026): CofR e centro de rotação na origem da malha, que é
  o bordo de ataque. É a hipótese por defeito do `airfoilCFD`.
- **Altitude de cruzeiro.** O relatório do C1 só dá V = 340 km/h (94 m/s) e não indica altitude
  nem densidade. Os CFD do C1 e do C2 usam V = 95 m/s e ν = 1,789e-5 m²/s, o que corresponde à ISA
  a 2500 m. Falta decidir se 2500 m entra no relatório como hipótese e acertar 94 ou 95 m/s.
- **Pontos do CFD não convergidos.** A −10, −9, −8, 19 e 20° o CFD chegou às 6000 iterações e está
  marcado `ok` no `summary.csv`. Entram nas curvas 2D. Nenhum dos parâmetros 2D da tabela depende
  deles.
- **Posição dos ailerons.** y_a,i, y_a,e e c_a/c foram medidos no modelo CAD (`wingSR22.m`). Não se
  sabe de onde vieram as cotas usadas para modelar os ailerons no CAD.
