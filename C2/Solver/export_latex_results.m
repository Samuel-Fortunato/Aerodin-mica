% EXPORT_LATEX_RESULTS  Exporta os resultados CSV para macros LaTeX.
% Correr isoladamente (matlab -batch "export_latex_results") ou via run_all.
% Não recalcula o escoamento. Os CSV são a fonte dos dados; a formatação
% decimal fica a cargo do siunitx no relatório e na apresentação.
root = fileparts(mfilename('fullpath'));
res = fullfile(root, 'results');
P = readtable(fullfile(res, 'parametros.csv'), 'TextType', 'string');
W = readtable(fullfile(res, 'varrimento_alpha.csv'));
CP = readtable(fullfile(res, 'pressoes_seccoes.csv'));
D = readtable(fullfile(res, 'distribuicoes_envergadura.csv'));
AR = readtable(fullfile(res, 'aspect_ratio', 'efficiency_max_AR.csv'));
G = readtable(fullfile(res, 'aspect_ratio', 'geometry_AR.csv'));
A = readtable(fullfile(res, 'ailerons', 'asymmetric_coefficients.csv'));
AG = readtable(fullfile(res, 'airfoil_ailerons', 'aileron_geometry.csv'));
names = {};
values = [];
% Parâmetros característicos, com a precisão original dos CSV.
keys = {'CLa_rad','aL0','CLmax','aCLmax','Emax','CLEmax','aEmax'};
suffix = {'CLa','AlphaZero','CLmax','AlphaCLmax','Emax','CLEmax','AlphaEmax'};
for k = 1:numel(keys)
    i = uniqueRow(P.parametro == keys{k});
    names = [names, {['ResAsa' suffix{k}], ['ResPerfil' suffix{k}]}]; %#ok<AGROW>
    values = [values, P.asa(i), P.perfil_2D(i)]; %#ok<AGROW>
end
% Início da perda e primeiro ponto não convergido do varrimento fino.
i = find(W.converged & W.stall_margin_deg >= 0, 1);
j = find(~W.converged, 1);
assert(~isempty(i) && ~isempty(j), 'Varrimento sem início de perda ou falha identificável.');
% Recuperar a envergadura de referência a partir de y e eta = 2y/b.
m = abs(CP.eta - 0.5) < 1e-8;
b = 2*CP.y_m(find(m,1))/0.5;
g = uniqueRow(abs(G.b_m-b) < 1e-6);
names = [names, {'ResStallAlpha','ResStallY','ResStallEta','ResFailAlpha','ResARRef','ResAileronTau'}];
values = [values, W.alpha_deg(i), abs(W.y_max_margin_m(i)), ...
    2*abs(W.y_max_margin_m(i))/b, W.alpha_deg(j), G.AR(g), AG.tau(1)];
% Resultados a 5 graus e ângulo do máximo no varrimento de envergadura.
i5 = uniqueRow(W.alpha_deg == 5 & W.converged);
d5 = D(D.alpha_deg == 5, :);
[clmax, im] = max(d5.cl);
[~, ir] = min(abs(d5.y_m));
[~, it] = max(abs(d5.y_m));
wconv = W(W.converged ~= 0, :);
[~, iw] = max(wconv.CL);
a0 = P.perfil_2D(uniqueRow(P.parametro == "CLa_rad"));
aw = P.asa(uniqueRow(P.parametro == "CLa_rad"));
names = [names, {'ResSpanAlphaMax','ResSpanCLRoot','ResSpanCLmax','ResSpanEtaMax', ...
    'ResSpanAlphaTip','ResSpanAlphaAtMax','ResWingCDiFive','ResWingCDiShare', ...
    'ResWingSpanEfficiency','ResSlopeReduction','ResEllipticSlope'}];
values = [values, wconv.alpha_deg(iw), d5.cl(ir), clmax, 2*abs(d5.y_m(im))/b, ...
    d5.alpha_i_deg(it), d5.alpha_i_deg(im), W.CDi(i5), ...
    100*W.CDi(i5)/W.CD(i5), W.CL(i5)^2/(pi*G.AR(g)*W.CDi(i5)), ...
    100*(1-aw/a0), a0/(1+a0/(pi*G.AR(g)))];
% Ângulos efetivos usados nas três secções de pressão.
etas = [0 0.5 0.9];
sec = {'Root','Mid','Outer'};
for k = 1:numel(etas)
    v = unique(CP.alpha_eff_deg(abs(CP.eta-etas(k)) < 1e-8));
    assert(isscalar(v), 'Ângulo efetivo não unívoco.');
    names{end+1} = ['ResCpAlpha' sec{k}]; %#ok<SAGROW>
    values(end+1) = v; %#ok<SAGROW>
end
% Eficiência máxima de cada alongamento (ref. usa o varrimento P3,
% não o máximo do varrimento fino do estudo de curvas da asa).
arCases = [4 6 8 G.AR(g) 12 16 20];
arNames = {'Four','Six','Eight','Ref','Twelve','Sixteen','Twenty'};
for k = 1:numel(arCases)
    i = uniqueRow(abs(AR.AR-arCases(k)) < 1e-8);
    names{end+1} = ['ResAREmax' arNames{k}]; %#ok<SAGROW>
    values(end+1) = AR.Emax(i); %#ok<SAGROW>
end
% Coeficientes dos três casos de deflexão.
cases = [0 2 5];
caseNames = {'Zero','Two','Five'};
fields = {'CL','CD','CDi','CD0','Cl_roll','CM','E'};
fieldNames = {'CL','CD','CDi','CDzero','Roll','CM','E'};
for k = 1:numel(cases)
    i = uniqueRow(A.deltaA_deg == cases(k));
    for f = 1:numel(fields)
        names{end+1} = ['ResAileron' caseNames{k} fieldNames{f}]; %#ok<SAGROW>
        values(end+1) = A.(fields{f})(i); %#ok<SAGROW>
    end
end
assert(all(isfinite(values)), 'Há resultados não finitos; verificar os CSV.');
assert(numel(unique(names)) == numel(names), 'Macros duplicadas.');
% Evitar zero negativo residual devido à precisão numérica.
values(abs(values) < 1e-14) = 0;
lines = {'% Gerado por export_latex_results.m; não editar à mão.', ...
    '% ResNum e ResQty recebem número de casas decimais e macro do resultado.', ...
    '\newcommand{\ResNum}[2]{\num[round-mode=places,round-precision=#1]{#2}}', ...
    '\newcommand{\ResQty}[3]{\SI[round-mode=places,round-precision=#1]{#2}{#3}}'};
for k = 1:numel(names)
    lines{end+1} = sprintf('\\newcommand{\\%s}{%.15g}', names{k}, values(k)); %#ok<SAGROW>
end
out = fullfile(res, 'resultados_macros.tex');
fid = fopen(out, 'w', 'n', 'UTF-8');
assert(fid ~= -1, 'Não foi possível escrever %s.', out);
fprintf(fid, '%s\n', lines{:});
fclose(fid);
fprintf('Exportadas %d macros de resultados para %s\n', numel(names), out);

function i = uniqueRow(mask)
i = find(mask);
assert(isscalar(i), 'Esperava exatamente uma linha no CSV.');
end
