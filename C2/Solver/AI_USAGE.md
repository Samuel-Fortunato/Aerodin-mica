# Registo de uso de IA — C2 (parte do solver)

O enunciado exige indicar claramente onde foi usada IA. Uma linha por
intervenção: data, ferramenta, o que fez, como foi validado.

| Data | Ferramenta | O que foi feito | Validação |
|---|---|---|---|
| 2026-12-08 | Claude (chat) | Primeira versão do solver em MATLAB (discretização, ângulo induzido eqs. 5.38–5.42, iteração com relaxação 5.46–5.47, pós-processamento 5.48–5.50), testes e scripts dos estudos | Reproduz o exemplo do C-212 dos slides (alpha_i, Gamma, 44 iterações, CL = 0,287, CDi = 0,0027); concorda com a asa elíptica e com Glauert (< 0,3 % em CL) |
| 2026-12-17 | Claude (chat) | `airfoilCFD.m` (leitura do summary.csv e conversão do Cm para c/4), `config_C2.m` com o CFD e ISA 2500 m, correção da interpolação em delta no `airfoilTable` (+ teste), correção do caminho em `study_aspect_ratio` | 6/6 testes; `run_all` e estudos de ailerons/alongamento corridos com o CFD; cm_c4 quase constante na zona linear |
| 2026-12-17 | Claude Code | `studies/study_planform.m`: figura da forma em planta (bordos de ataque e de fuga, linha a c/4, ailerons entre a charneira e o bordo de fuga com c_a/c linear, cotas de b, c_r, c_t, y_a,i, y_a,e) | Cotas impressas pelo script iguais às do `wingSR22` (b = 11,67 m, c_r = 1,596 m, c_t = 0,711 m, MAC = 1,210 m); charneira verificada à mão em y_a,i e y_a,e; 6/6 testes |
| 2026-12-17 | Claude Code | `studies/study_wing_curves.m`: varrimento -10 a 20 graus, figuras C_L, C_M,c/4, C_D (C_D0 e C_Di), polar e E com as curvas 2D do CFD sobrepostas e os pontos não convergidos a vermelho; cálculo de C_Lalpha (ajuste linear -4 a 8 graus), alpha_L0, C_L,max e E_max (refinamento com passo 0,25 graus); CSV e tabela LaTeX. Figuras criadas invisíveis para o gestor de janelas não as redimensionar | Valores do CSV conferidos com `exemplo.m` a 5 graus; declive e zero do perfil 2D conferidos à mão na tabela do CFD; 6/6 testes. Sem texto de análise |
| 2026-12-17 | Claude Code | `studies/study_pressures.m`: alpha_eff(y) da solução convergida a 5 graus, C_p(x/c) na raiz, a 50 % e a 90 % da semienvergadura com os painéis do C1 (N = 260), mapas de C_p no extradorso e intradorso sobre a forma em planta (semiasa direita espelhada, interpolação para uma grelha comum de x/c) | `computeSectionPressures` a 5 graus dá c_l = 0,6403, igual ao `convergence.csv` do C1 com N = 260; simetria de alpha_eff verificada no script (2,7e-15 graus); 6/6 testes. Sem texto de análise |
|  |  |  |  |
