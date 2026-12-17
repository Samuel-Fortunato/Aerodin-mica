# Registo de uso de IA — C2 (parte do solver)

O enunciado exige indicar claramente onde foi usada IA. Uma linha por
intervenção: data, ferramenta, o que fez, como foi validado.

| Data | Ferramenta | O que foi feito | Validação |
|---|---|---|---|
| 2026-12-08 | Claude (chat) | Primeira versão do solver em MATLAB (discretização, ângulo induzido eqs. 5.38–5.42, iteração com relaxação 5.46–5.47, pós-processamento 5.48–5.50), testes e scripts dos estudos | Reproduz o exemplo do C-212 dos slides (alpha_i, Gamma, 44 iterações, CL = 0,287, CDi = 0,0027); concorda com a asa elíptica e com Glauert (< 0,3 % em CL) |
| 2026-12-17 | Claude (chat) | `airfoilCFD.m` (leitura do summary.csv e conversão do Cm para c/4), `config_C2.m` com o CFD e ISA 2500 m, correção da interpolação em delta no `airfoilTable` (+ teste), correção do caminho em `study_aspect_ratio` | 6/6 testes; `run_all` e estudos de ailerons/alongamento corridos com o CFD; cm_c4 quase constante na zona linear |
|  |  |  |  |
