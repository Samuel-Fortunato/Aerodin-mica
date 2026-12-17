# Conversão do coeficiente de momento para c/4 (CFD 2D)

O solver da linha sustentadora e o template do C2 precisam do momento de cada perfil **em torno de c/4**:
$c_{m,c/4}$. Os $c_l$ e $c_d$ não dependem do ponto de referência, por isso **não é preciso
refazer as simulações**: basta mudar o momento de ponto.

## Convenções

- Eixos da malha: $x$ no sentido do escoamento (para trás), $z$ para cima.
- Momento positivo = **levanta o nariz**.
- Todas as posições em **fração da corda**, com o bordo de ataque na origem antes de rodar o perfil:
  - $\xi_{ref} = x_{ref}/c$, $\zeta_{ref} = z_{ref}/c$ — ponto de referência do momento (CofR do `forceCoeffs`);
  - $\xi_R = x_R/c$, $\zeta_R = z_R/c$ — centro em torno do qual o perfil foi rodado para impor $\alpha$.
- $c_l$ e $c_d$ nos eixos do vento (como o `forceCoeffs` os dá com `liftDir`/`dragDir` fixos).

## Fórmula geral (perfil rodado na malha, escoamento horizontal)

Posição do c/4 depois de rodar o perfil de $\alpha$ (nariz para cima, bordo de fuga desce):

$$
\frac{x_{c/4}}{c} = \xi_R + (0{,}25 - \xi_R)\cos\alpha - \zeta_R\sin\alpha
$$

$$
\frac{z_{c/4}}{c} = \zeta_R - (0{,}25 - \xi_R)\sin\alpha - \zeta_R\cos\alpha
$$

Mudança de ponto do momento (o momento de uma força muda com o braço, $M_P = M_{ref} + (\vec r_{ref} - \vec r_P)\times\vec F$):

$$
c_{m,c/4} = c_{m,ref} - \left(\xi_{ref} - \frac{x_{c/4}}{c}\right)c_l + \left(\zeta_{ref} - \frac{z_{c/4}}{c}\right)c_d
$$

Leitura física do 2.º termo: se a sustentação atua **atrás** do ponto onde se mede o momento, puxa o nariz para
baixo — daí o sinal negativo.

## Casos mais prováveis

| Rotação em torno de | CofR em | $c_{m,c/4}$ |
|---|---|---|
| bordo de ataque | bordo de ataque | $c_{m,ref} + 0{,}25\,(c_l\cos\alpha + c_d\sin\alpha)$ |
| bordo de ataque | c/4 do perfil **por rodar**, $(0{,}25c,\ 0)$ fixo | $c_{m,ref} - 0{,}25(1-\cos\alpha)\,c_l - 0{,}25\sin\alpha\,c_d$ |
| c/4 | qualquer $(\xi_{ref}, \zeta_{ref})$ | $c_{m,ref} - (\xi_{ref} - 0{,}25)\,c_l + \zeta_{ref}\,c_d$ |
| c/4 | c/4 | $c_{m,ref}$ (já está certo) |

- A 1.ª linha é o resultado clássico $c_{m,BA} = c_{m,c/4} - \tfrac14 c_n$, com
  $c_n = c_l\cos\alpha + c_d\sin\alpha$ a força normal — serve de confirmação.
- A 2.ª linha é o erro mais fácil de cometer: CofR no c/4 do perfil por rodar. A $\alpha = 0$ está certo,
  mas o c/4 sai do sítio quando o perfil roda e o erro cresce com $\alpha$.

## Se em vez disso se rodou a velocidade de entrada (geometria fixa)

O c/4 não se move, mas as forças têm de ser decompostas nos eixos do perfil:

$$
c_n = c_l\cos\alpha + c_d\sin\alpha, \qquad c_a = c_d\cos\alpha - c_l\sin\alpha
$$

$$
c_{m,c/4} = c_{m,ref} - (\xi_{ref} - 0{,}25)\,c_n + \zeta_{ref}\,c_a
$$

(É o mesmo momento escrito noutros eixos; dá o mesmo resultado.)

## MATLAB

```matlab
function cm_c4 = cmToC4(cm_ref, cl, cd, alphaDeg, xiRef, zetaRef, xiR, zetaR)
% Converte o coeficiente de momento do forceCoeffs para c/4.
% Posições em fração da corda (bordo de ataque na origem antes de rodar):
%   xiRef, zetaRef  CofR do forceCoeffs
%   xiR,   zetaR    centro de rotação do perfil
a  = deg2rad(alphaDeg(:));
xq = xiR   + (0.25 - xiR).*cos(a) - zetaR.*sin(a);   % x_{c/4}/c
zq = zetaR - (0.25 - xiR).*sin(a) - zetaR.*cos(a);   % z_{c/4}/c
cm_c4 = cm_ref(:) - (xiRef - xq).*cl(:) + (zetaRef - zq).*cd(:);
end
```

## O que é preciso saber de cada simulação

1. **Em torno de que ponto se rodou o perfil** ($\xi_R$, $\zeta_R$).
2. **Onde está o CofR** do `forceCoeffs` ($\xi_{ref}$, $\zeta_{ref}$), nas mesmas unidades da malha divididas pela corda.
3. **Sinal do $c_m$ do OpenFOAM**: depende do `pitchAxis`. Se o positivo não corresponder a levantar o nariz,
   trocar o sinal de `cm_ref` antes de converter.

## Verificação

- Na zona linear (cerca de −10° a 10°), $c_{m,c/4}$ tem de ficar **quase constante**: c/4 é o centro
  aerodinâmico (teoria dos perfis delgados). Se variar linearmente com $\alpha$, o braço ou o centro de
  rotação estão errados.
- A 0° e 5°, o sinal e a ordem de grandeza têm de bater com o $c_m$ do método dos painéis do C1.
