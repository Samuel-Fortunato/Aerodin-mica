
%% STUDY_AIRFOIL_AILERONS
% Modelização aerodinâmica dos ailerons.
% Caso de estudo C2 - Aerodinâmica
% P3 - Ailerons e alongamento

clc;
clear;
close all;

%% 1. Configuração inicial

scriptPath = fileparts(mfilename('fullpath'));

root = scriptPath;

while ~isfile(fullfile(root,'config_C2.m'))

    parent = fileparts(root);

    if strcmp(parent,root)
        error('Não foi possível localizar a pasta Solver.');
    end

    root = parent;

end

addpath(genpath(root));

cfg = config_C2();

%% 2. Geometria dos ailerons

% Posição ao longo da envergadura
yai = cfg.wing.aileron.yai;
yae = cfg.wing.aileron.yae;

% Comprimento do aileron
ba = yae-yai;

% Cordas relativas
caC_i = cfg.wing.aileron.caC_i;
caC_e = cfg.wing.aileron.caC_e;

% Corda relativa média
caC_mean = (caC_i+caC_e)/2;

%% 3. Posição da charneira

xhC = 1-caC_mean;

%% 4. Teoria dos perfis delgados

% Coordenada angular da charneira
theta_h = acos(1-2*xhC);

% Eficácia teórica do aileron
tau = 1-(theta_h-sin(theta_h))/pi;

%% 5. Ângulos de deflexão

delta_list = [-5 -2 0 2 5];

% Variação angular equivalente
delta_alpha = tau*delta_list;

% Variação do ângulo de sustentação nula
delta_alpha0 = -tau*delta_list;

%% 6. Apresentação dos parâmetros

fprintf('\nGeometria do aileron SR22:\n');

fprintf('yai = %.4f m\n',yai);
fprintf('yae = %.4f m\n',yae);
fprintf('ba = %.4f m\n',ba);

fprintf('ca/c inicial = %.4f\n',caC_i);
fprintf('ca/c final = %.4f\n',caC_e);
fprintf('ca/c médio = %.4f\n',caC_mean);

fprintf('\nParâmetros da teoria dos perfis delgados:\n');

fprintf('xh/c = %.6f\n',xhC);
fprintf('theta_h = %.6f rad\n',theta_h);
fprintf('theta_h = %.6f graus\n',rad2deg(theta_h));
fprintf('tau = %.8f\n',tau);

%% 7. Tabela das deflexões

deflectionTable = table( ...
    delta_list(:), ...
    delta_alpha(:), ...
    delta_alpha0(:), ...
    'VariableNames',{ ...
    'delta_deg', ...
    'Delta_alpha_eq_deg', ...
    'Delta_alpha0_deg'});

disp('Parâmetros das deflexões:');
disp(deflectionTable);

%% 8. Verificação dos parâmetros

assert(xhC > 0 && xhC < 1, ...
    'Posição inválida da charneira.');

assert(tau > 0 && tau < 1, ...
    'Eficácia inválida do aileron.');

assert(all(abs(delta_alpha + delta_alpha0) < 1e-10), ...
    'Erro no cálculo das deflexões.');

disp('Verificação concluída com sucesso.');

%% 9. Curvas aerodinâmicas do perfil de referência

% Perfil sem deflexão
af_base = cfg.af;

% Identificação da tabela com delta = 0
idx0 = find(abs([af_base.tbl.deltaDeg]) < 1e-10,1);

assert(~isempty(idx0), ...
    'Não existe tabela para delta = 0.');

% Dados aerodinâmicos originais
baseTable = af_base.tbl(idx0);

alpha_base = baseTable.alphaDeg(:);
cl_base = baseTable.cl(:);
cd_base = baseTable.cd(:);
cm_base = baseTable.cm(:);

fprintf('\nPerfil de referência:\n%s\n', ...
    af_base.name);

fprintf('Intervalo original: %.2f a %.2f graus\n', ...
    min(alpha_base),max(alpha_base));

% Apresentação dos dados originais
baseData = table( ...
    alpha_base, ...
    cl_base, ...
    cd_base, ...
    cm_base, ...
    'VariableNames',{'alpha_deg','cl','cd','cm'});

disp(baseData);

%% 10. Geração das curvas com deflexão

nDelta = numel(delta_list);

% Inicialização das estruturas
tbl = repmat(struct( ...
    'deltaDeg',0, ...
    'alphaDeg',[], ...
    'cl',[], ...
    'cd',[], ...
    'cm',[]),nDelta,1);

for k = 1:nDelta

    delta = delta_list(k);

    % Deslocamento angular equivalente
    shift = tau*delta;

    % Construção da tabela aerodinâmica
    tbl(k).deltaDeg = delta;

    tbl(k).alphaDeg = alpha_base-shift;

    tbl(k).cl = cl_base;
    tbl(k).cd = cd_base;
    tbl(k).cm = cm_base;

    fprintf(['delta = %+5.1f | ' ...
        'Deslocamento = %+8.4f graus\n'], ...
        delta,shift);

end

% Modelo compatível com o solver LLT
af_aileron = airfoilTable(tbl, ...
    ['Ailerons - modelo de deslocamento angular: ', ...
    af_base.name]);

disp('Modelo aerodinâmico dos ailerons criado.');

%% 11. Avaliação das curvas aerodinâmicas

% Intervalo comum de validade
alphaRange = rad2deg(af_aileron.alphaRange);

alpha_min = alphaRange(1);
alpha_max = alphaRange(2);

fprintf('\nIntervalo comum das curvas:\n');

fprintf('alpha_min = %.6f graus\n',alpha_min);
fprintf('alpha_max = %.6f graus\n',alpha_max);

% Discretização angular para representação gráfica
% Pequena margem para evitar erros nos extremos
margin = 1e-8;

alpha_plot = linspace( ...
    alpha_min+margin, ...
    alpha_max-margin,241).';

nAlpha = numel(alpha_plot);

% Inicialização
cl_curves = NaN(nAlpha,nDelta);
cd_curves = NaN(nAlpha,nDelta);
cm_curves = NaN(nAlpha,nDelta);

for k = 1:nDelta

    delta_vector = delta_list(k)*ones(nAlpha,1);

    [cl_curves(:,k), ...
        cd_curves(:,k), ...
        cm_curves(:,k)] = af_aileron.eval( ...
        deg2rad(alpha_plot), ...
        deg2rad(delta_vector));

end

% Verificação dos resultados
assert(all(isfinite(cl_curves(:))), ...
    'Existem valores inválidos de cl.');

assert(all(isfinite(cd_curves(:))), ...
    'Existem valores inválidos de cd.');

assert(all(isfinite(cm_curves(:))), ...
    'Existem valores inválidos de cm.');

assert(all(cd_curves(:)>=0), ...
    'Existem valores negativos de cd.');

disp('Curvas aerodinâmicas calculadas com sucesso.');

%% 12. Curvas de sustentação 2D

% Cores associadas às deflexões
colors = [ ...
    0.000 0.447 0.741;
    0.301 0.745 0.933;
    0.000 0.000 0.000;
    0.850 0.325 0.098;
    0.635 0.078 0.184];

legendLabels = arrayfun( ...
    @(d) sprintf('$\\delta = %+g^{\\circ}$',d), ...
    delta_list,'UniformOutput',false);

figCL = figure( ...
    'Color','w', ...
    'Name','Curvas 2D dos ailerons');

hold on;
grid on;
box on;

for k = 1:nDelta

    if delta_list(k)==0
        lw = 2.5;
    else
        lw = 1.5;
    end

    plot(alpha_plot,cl_curves(:,k), ...
        'Color',colors(k,:), ...
        'LineWidth',lw);

end

xlabel('$\alpha$ [$^{\circ}$]', ...
    'Interpreter','latex');

ylabel('$c_l$','Interpreter','latex');

title('Curvas de sustentação para diferentes deflexões');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

set(gca,'FontSize',11);

hold off;

%% 13. Curvas de resistência e momento

figCDCM = figure( ...
    'Color','w', ...
    'Name','Resistência e momento 2D');

tiledlayout(1,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% Resistência

nexttile;

hold on;
grid on;
box on;

for k = 1:nDelta

    plot(alpha_plot,cd_curves(:,k), ...
        'Color',colors(k,:), ...
        'LineWidth',1.5);

end

xlabel('$\alpha$ [$^{\circ}$]', ...
    'Interpreter','latex');

ylabel('$c_d$','Interpreter','latex');

title('Coeficiente de resistência');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

hold off;

%% Momento

nexttile;

hold on;
grid on;
box on;

for k = 1:nDelta

    plot(alpha_plot,cm_curves(:,k), ...
        'Color',colors(k,:), ...
        'LineWidth',1.5);

end

xlabel('$\alpha$ [$^{\circ}$]', ...
    'Interpreter','latex');

ylabel('$c_{m,c/4}$','Interpreter','latex');

title('Coeficiente de momento');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

hold off;


%% 14. Verificação do modelo sem deflexão

zeroDelta = zeros(size(alpha_plot));

% Avaliação do perfil original
[cl_ref,cd_ref,cm_ref] = af_base.eval( ...
    deg2rad(alpha_plot),zeroDelta);

% Avaliação do novo modelo
[cl_test,cd_test,cm_test] = af_aileron.eval( ...
    deg2rad(alpha_plot),zeroDelta);

% Diferenças máximas absolutas
error_cl = max(abs(cl_ref-cl_test));
error_cd = max(abs(cd_ref-cd_test));
error_cm = max(abs(cm_ref-cm_test));

fprintf('\nVerificação para delta = 0:\n');

fprintf('Erro máximo cl = %.4e\n',error_cl);
fprintf('Erro máximo cd = %.4e\n',error_cd);
fprintf('Erro máximo cm = %.4e\n',error_cm);

tol_model = 1e-10;

assert(error_cl < tol_model, ...
    'Erro na curva de sustentação.');

assert(error_cd < tol_model, ...
    'Erro na curva de resistência.');

assert(error_cm < tol_model, ...
    'Erro na curva de momento.');

disp('Modelo sem deflexão verificado com sucesso.');

%% 15. Comparação dos coeficientes a alpha = 5 graus

alpha_test = 5;

alpha_vector = alpha_test*ones(nDelta,1);

[cl5,cd5,cm5] = af_aileron.eval( ...
    deg2rad(alpha_vector), ...
    deg2rad(delta_list(:)));

alpha_equiv = alpha_test+tau*delta_list(:);

aileronTable = table( ...
    delta_list(:), ...
    alpha_vector, ...
    alpha_equiv, ...
    cl5(:), ...
    cd5(:), ...
    cm5(:), ...
    'VariableNames',{ ...
    'delta_deg', ...
    'alpha_deg', ...
    'alpha_equiv_deg', ...
    'cl', ...
    'cd', ...
    'cm'});

disp('Coeficientes aerodinâmicos a alpha = 5 graus:');
disp(aileronTable);


fprintf('\nVerificação para delta = 0:\n');

fprintf('Erro máximo cl = %.4e\n',error_cl);
fprintf('Erro máximo cd = %.4e\n',error_cd);
fprintf('Erro máximo cm = %.4e\n',error_cm);

tol_model = 1e-10;

assert(error_cl < tol_model, ...
    'Erro na curva de sustentação.');

assert(error_cd < tol_model, ...
    'Erro na curva de resistência.');

assert(error_cm < tol_model, ...
    'Erro na curva de momento.');

disp('Modelo sem deflexão verificado com sucesso.');

%% 16. Exportação das tabelas

resultsDir = fullfile(root,'results','airfoil_ailerons');
figuresDir = fullfile(root,'figures','airfoil_ailerons');

if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end

if ~exist(figuresDir,'dir')
    mkdir(figuresDir);
end

% Parâmetros geométricos
aileronGeometryTable = table( ...
    yai,yae,ba,caC_i,caC_e,caC_mean,xhC,theta_h,tau, ...
    'VariableNames',{ ...
    'yai_m','yae_m','ba_m', ...
    'caC_i','caC_e','caC_mean', ...
    'xhC','theta_h_rad','tau'});

writetable(aileronGeometryTable, ...
    fullfile(resultsDir,'aileron_geometry.csv'));

% Parâmetros das deflexões
writetable(deflectionTable, ...
    fullfile(resultsDir,'aileron_deflections.csv'));

% Dados do perfil original
writetable(baseData, ...
    fullfile(resultsDir,'airfoil_base.csv'));

% Coeficientes para alpha = 5 graus
writetable(aileronTable, ...
    fullfile(resultsDir,'aileron_alpha5.csv'));

% Curvas aerodinâmicas completas
[alphaGrid,deltaGrid] = ndgrid( ...
    alpha_plot,delta_list);

curvesTable = table( ...
    alphaGrid(:), ...
    deltaGrid(:), ...
    cl_curves(:), ...
    cd_curves(:), ...
    cm_curves(:), ...
    'VariableNames',{ ...
    'alpha_deg','delta_deg','cl','cd','cm'});

writetable(curvesTable, ...
    fullfile(resultsDir,'aileron_curves_2D.csv'));

disp('Tabelas exportadas com sucesso.');

%% 17. Exportação das figuras

figHandles = [figCL figCDCM];

fileNames = { ...
    'aileron_CL_2D', ...
    'aileron_CD_CM_2D'};

for i = 1:numel(figHandles)

    % PDF vetorial
    exportgraphics(figHandles(i), ...
        fullfile(figuresDir,[fileNames{i},'.pdf']), ...
        'ContentType','vector', ...
        'BackgroundColor','white');

    % PNG de alta resolução
    exportgraphics(figHandles(i), ...
        fullfile(figuresDir,[fileNames{i},'.png']), ...
        'Resolution',300, ...
        'BackgroundColor','white');

    % Figura editável em MATLAB
    savefig(figHandles(i), ...
        fullfile(figuresDir,[fileNames{i},'.fig']));

end

disp('Figuras exportadas com sucesso.');

%% 18. Armazenamento do modelo aerodinâmico

save(fullfile(resultsDir,'aileron_model_2D.mat'), ...
    'tbl', ...
    'af_base', ...
    'alpha_plot', ...
    'delta_list', ...
    'cl_curves', ...
    'cd_curves', ...
    'cm_curves', ...
    'tau', ...
    'xhC', ...
    'theta_h', ...
    'caC_mean', ...
    'aileronGeometryTable', ...
    'deflectionTable', ...
    'aileronTable', ...
    'curvesTable', ...
    'error_cl', ...
    'error_cd', ...
    'error_cm');

fprintf('\n====================================\n');
fprintf('MODELO 2D DOS AILERONS CONCLUÍDO\n');
fprintf('====================================\n');

fprintf('Eficácia: tau = %.8f\n',tau);
fprintf('Número de curvas: %d\n',nDelta);
fprintf('Perfil: %s\n',af_base.name);

disp('Todos os resultados foram exportados.');
