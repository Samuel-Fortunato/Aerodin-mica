# Distribuição de pressões (P4)

Interface provisória, a acordar com os responsáveis pela geometria e pelo solver.

`computeSectionPressures(sections,N,V_inf)` utiliza a função `resolver_paineis_C1`, copiada do C1, e as funções auxiliares originais do C1, sem menus interativos.

| Coluna de entrada | Unidade / formato |
| --- | --- |
| `y_m` | m, posição na envergadura |
| `chord_m` | m, corda local |
| `x_le_m` | m, posição do bordo de ataque |
| `alpha_eff_deg` | graus, solução convergida |
| `profile_file` | caminho Lednicer relativo à raiz do repositório |

A saída contém uma linha por painel, incluindo `surface`, `x_c`, `z_c`, `x_m`, `y_m`, `alpha_eff_deg`, `panel_index` e `cp`.

Uso de IA: apoio à extração da função existente, estruturação da interface e verificação de regressão contra os resultados guardados do C1. Os estudantes devem compreender e validar o procedimento. Não foi feita análise ou interpretação física por IA.
