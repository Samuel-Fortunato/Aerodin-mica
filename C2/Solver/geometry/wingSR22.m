function wing = wingSR22()
% WINGSR22  Geometria da asa do Cirrus SR22 usada no C2.
%
% Estações tiradas do modelo CAD do grupo (Wing.SLDPRT, configuração
% Torsao_0), exportado para STL e cortado ao longo da envergadura
% (11/12/2026). O modelo é um trapézio por semiasa:
%   - bordo de ataque e de fuga retos (resíduo do ajuste linear < 1e-7 m);
%   - b = 11,67 m;  c_r = 1,596 m;  c_t = 0,711 m;  lambda = 0,4455;
%   - S = 13,461 m^2   (TCDS EASA: 13,46 m^2)
%   - MAC = 1,210 m    (POH SR22: 1,21 m)
%   - linha a c/4 sem flecha (o bordo de ataque recua 2,17 graus e o
%     bordo de fuga avança 6,49 graus);
%   - sem torção nem diedro no modelo (configuração Torsao_0).
%
% Ailerons (corpos separados no modelo, semiasa direita; espelho à esquerda):
%   y_a,i = 3,72 m   y_a,e = 5,20 m   (2y/b = 0,638 a 0,891)
%   c_a/c = 0,267 em y_a,i  e  0,217 em y_a,e   (média ~0,24)

st.y      = [0       11.67/2];      % [m]
st.c      = [1.5960  0.7110 ];      % [m]
st.xLE    = [0       0.2212 ];      % [m]  (x positivo para trás)
st.epsDeg = [0       0      ];      % [deg]
wing = wingPiecewise(st);

wing.aileron.yai    = 3.72;          % [m]
wing.aileron.yae    = 5.20;          % [m]
wing.aileron.caC_i  = 0.267;         % c_a/c no início do aileron
wing.aileron.caC_e  = 0.217;         % c_a/c no fim do aileron
end
