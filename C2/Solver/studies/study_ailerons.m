
%% STUDY_AILERONS
% Estudo da deflexão assimétrica dos ailerons.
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

% Geometria original da asa
wing = cfg.wing;

% Condições de voo
flight = cfg.flight;

% Ângulo de ataque da asa
alpha_test = 5;

% Deflexões assimétricas
deltaA_list = [0 2 5];

nCases = numel(deltaA_list);

%% 2. Carregamento do modelo aerodinâmico 2D

modelPath = fullfile(root, ...
    'results','airfoil_ailerons', ...
    'aileron_model_2D.mat');

assert(isfile(modelPath), ...
    'Execute primeiro study_airfoil_ailerons.m.');

model = load(modelPath);

% Verificação dos dados de referência
assert(isequaln(model.af_base.tbl,cfg.af.tbl), ...
    ['O perfil de referência foi alterado. ' ...
    'Atualize primeiro o modelo 2D dos ailerons.']);

% Reconstrução do modelo aerodinâmico
af_aileron = airfoilTable(model.tbl, ...
    'SR22 - Ailerons');

fprintf('\nModelo aerodinâmico carregado.\n');

fprintf('Eficácia do aileron: %.8f\n', ...
    model.tau);

fprintf('Intervalo comum de alpha:\n');

disp(rad2deg(af_aileron.alphaRange));

%% 3. Geometria e discretização

yai = wing.aileron.yai;
yae = wing.aileron.yae;

% Verificação da geometria usada no modelo 2D
caC_mean = (wing.aileron.caC_i + ...
    wing.aileron.caC_e)/2;

assert(abs(caC_mean-model.caC_mean)<1e-10, ...
    'A geometria do aileron foi alterada.');

N = cfg.N;

% Discretização da asa completa
sec_base = discretize( ...
    wing,N,cfg.spacing);

y = sec_base.y;

% Identificação das secções com aileron
maskRight = y >= yai & y <= yae;

maskLeft = y <= -yai & y >= -yae;

fprintf('\nDiscretização da asa:\n');

fprintf('N = %d\n',N);

fprintf('Secções do aileron direito: %d\n', ...
    nnz(maskRight));

fprintf('Secções do aileron esquerdo: %d\n', ...
    nnz(maskLeft));

assert(nnz(maskRight)>0, ...
    'Aileron direito não discretizado.');

assert(nnz(maskRight)==nnz(maskLeft), ...
    'Discretização assimétrica dos ailerons.');

%% 4. Distribuição das deflexões

delta_span = zeros(N,nCases);

for k = 1:nCases

    deltaA = deltaA_list(k);

    % Deflexão assimétrica [rad]
    delta_span(:,k) = aileronDelta( ...
        y,yai,yae,deltaA);

    % Verificação do sinal das deflexões
    assert(all(abs(delta_span(maskRight,k) ...
        - deg2rad(deltaA))<1e-12));

    assert(all(abs(delta_span(maskLeft,k) ...
        + deg2rad(deltaA))<1e-12));

    % Verificação das secções sem aileron
    maskOutside = ~(maskRight | maskLeft);

    assert(all(abs(delta_span(maskOutside,k)) ...
        <1e-12));

end

disp('Distribuições das deflexões verificadas.');

%% 5. Representação das deflexões

figure('Color','w', ...
    'Name','Distribuição das deflexões');

hold on;
grid on;
box on;

colors = [ ...
    0.000 0.000 0.000;
    0.000 0.447 0.741;
    0.850 0.325 0.098];

legendLabels = arrayfun( ...
    @(d) sprintf('$\\delta_a = %g^{\\circ}$',d), ...
    deltaA_list,'UniformOutput',false);

for k = 1:nCases

    stairs(sec_base.yEdge, ...
        rad2deg([delta_span(:,k); ...
        delta_span(end,k)]), ...
        'Color',colors(k,:), ...
        'LineWidth',1.8);

end

% Limites geométricos dos ailerons
xline(-yae,'--k','HandleVisibility','off');
xline(-yai,'--k','HandleVisibility','off');
xline( yai,'--k','HandleVisibility','off');
xline( yae,'--k','HandleVisibility','off');

xlabel('$y$ [m]','Interpreter','latex');

ylabel('$\delta$ [$^{\circ}$]', ...
    'Interpreter','latex');

title('Distribuição assimétrica das deflexões');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

xlim([-wing.b/2 wing.b/2]);

ylim([-6 6]);

set(gca,'FontSize',11);

hold off;

%% 6. Resolução aerodinâmica dos casos

% Inicialização dos coeficientes globais
CL_cases = NaN(nCases,1);
CD_cases = NaN(nCases,1);
CDi_cases = NaN(nCases,1);
CD0_cases = NaN(nCases,1);
CM_cases = NaN(nCases,1);
Cl_roll = NaN(nCases,1);
E_cases = NaN(nCases,1);

% Distribuições ao longo da envergadura
cl_span = NaN(N,nCases);
l_span = NaN(N,nCases);
d_span = NaN(N,nCases);
di_span = NaN(N,nCases);
d0_span = NaN(N,nCases);

Gamma_span = NaN(N,nCases);
alphaI_span = NaN(N,nCases);
alphaEff_span = NaN(N,nCases);

% Estado de convergência
conv_cases = false(nCases,1);
iter_cases = NaN(nCases,1);
D_cases = NaN(nCases,1);
residual_cases = NaN(nCases,1);

status_cases = cell(nCases,1);

% Armazenamento dos resultados completos
res_cases = cell(nCases,1);
out_cases = cell(nCases,1);

for k = 1:nCases

    fprintf('\nA calcular delta_a = %.1f graus\n', ...
        deltaA_list(k));

    % Cópia da discretização original
    sec_case = sec_base;

    % Aplicação das deflexões em radianos
    sec_case.delta = delta_span(:,k);

    % Resolução da linha sustentadora
    res = solveLLT( ...
        sec_case, ...
        af_aileron, ...
        alpha_test, ...
        flight, ...
        cfg.opts);

    % Armazenamento do resultado
    res_cases{k} = res;

    conv_cases(k) = res.converged;
    status_cases{k} = res.status;
    iter_cases(k) = res.iter;
    D_cases(k) = res.opts.D;
    residual_cases(k) = res.errHist(end);

    fprintf('Estado = %s\n',res.status);
    fprintf('Iterações = %d\n',res.iter);
    fprintf('D = %.6f\n',res.opts.D);
    fprintf('Resíduo final = %.4e\n', ...
        residual_cases(k));

    if ~res.converged

        warning('Caso não convergido: delta_a = %.1f', ...
            deltaA_list(k));

        continue;

    end

    % Cálculo das forças e dos coeficientes
    out = wingCoefficients( ...
        res,sec_case,wing,flight);

    out_cases{k} = out;

    % Coeficientes globais
    CL_cases(k) = out.CL;
    CD_cases(k) = out.CD;
    CDi_cases(k) = out.CDi;
    CD0_cases(k) = out.CD0;
    CM_cases(k) = out.CM;
    Cl_roll(k) = out.Cl;
    E_cases(k) = out.E;

    % Distribuições locais
    cl_span(:,k) = out.cl;
    l_span(:,k) = out.l;
    d_span(:,k) = out.d;
    di_span(:,k) = out.di;
    d0_span(:,k) = out.d0;

    Gamma_span(:,k) = res.Gamma;

    alphaI_span(:,k) = rad2deg(res.alphaI);
    alphaEff_span(:,k) = rad2deg(res.alphaEff);

end

disp('Cálculo aerodinâmico concluído.');

%% 7. Coeficientes aerodinâmicos globais

asymmetricTable = table( ...
    deltaA_list(:), ...
    -deltaA_list(:), ...
    deltaA_list(:), ...
    CL_cases, ...
    CD_cases, ...
    CDi_cases, ...
    CD0_cases, ...
    Cl_roll, ...
    CM_cases, ...
    E_cases, ...
    'VariableNames',{ ...
    'deltaA_deg', ...
    'deltaLeft_deg', ...
    'deltaRight_deg', ...
    'CL', ...
    'CD', ...
    'CDi', ...
    'CD0', ...
    'Cl_roll', ...
    'CM', ...
    'E'});

disp('Coeficientes aerodinâmicos da asa:');
disp(asymmetricTable);

%% Estado de convergência

solverTable = table( ...
    deltaA_list(:), ...
    D_cases, ...
    iter_cases, ...
    residual_cases, ...
    conv_cases, ...
    status_cases, ...
    'VariableNames',{ ...
    'deltaA_deg', ...
    'D', ...
    'Iterations', ...
    'Residual', ...
    'Converged', ...
    'Status'});

disp('Estado de convergência dos casos:');
disp(solverTable);

%% 8. Verificação do caso de referência

assert(all(conv_cases), ...
    'Existem casos aerodinâmicos não convergidos.');

idx0 = find(deltaA_list==0,1);

% Resolução com o perfil original
res_ref = solveLLT( ...
    sec_base, ...
    cfg.af, ...
    alpha_test, ...
    flight, ...
    cfg.opts);

assert(res_ref.converged, ...
    'O caso de referência não convergiu.');

out_ref = wingCoefficients( ...
    res_ref,sec_base,wing,flight);

% Comparação dos coeficientes
referenceTable = table( ...
    [out_ref.CL; out_ref.CD; ...
     out_ref.CDi; out_ref.CD0; ...
     out_ref.Cl; out_ref.CM; out_ref.E], ...
    [CL_cases(idx0); CD_cases(idx0); ...
     CDi_cases(idx0); CD0_cases(idx0); ...
     Cl_roll(idx0); CM_cases(idx0); E_cases(idx0)], ...
    'VariableNames',{'Original','Aileron_0deg'}, ...
    'RowNames',{'CL','CD','CDi','CD0', ...
                'Cl_roll','CM','E'});

referenceTable.Error_abs = abs( ...
    referenceTable.Original - ...
    referenceTable.Aileron_0deg);

disp('Verificação do caso sem deflexão:');
disp(referenceTable);

% Tolerância de comparação
tol_check = 1e-6;

assert(all(referenceTable.Error_abs<tol_check), ...
    'O modelo não reproduz o caso original.');

% Verificação da simetria da sustentação
error_sym = max(abs( ...
    cl_span(:,idx0) - ...
    flipud(cl_span(:,idx0))));

fprintf('\nErro de simetria = %.6e\n',error_sym);

assert(error_sym<tol_check, ...
    'A distribuição de sustentação não é simétrica.');

% Momento de balanço sem deflexão
assert(abs(Cl_roll(idx0))<tol_check, ...
    'Momento de balanço não nulo para delta = 0.');

disp('Caso de referência verificado com sucesso.');

%% 9. Verificação do momento de balanço

% Pressão dinâmica
q = 0.5*flight.rho*flight.Vinf^2;

% Coordenadas incluindo as pontas da asa
y_int = [-wing.b/2; y(:); wing.b/2];

Cl_integral = NaN(nCases,1);
Lroll_Nm = NaN(nCases,1);

for k = 1:nCases

    % Sustentação com valor nulo nas pontas
    l_int = [0; l_span(:,k); 0];

    % Momento de balanço [N.m]
    Lroll_Nm(k) = -trapz( ...
        y_int,l_int.*y_int);

    % Coeficiente de momento de balanço
    Cl_integral(k) = Lroll_Nm(k)/ ...
        (q*wing.S*wing.b);

end

% Comparação com wingCoefficients
error_Cl = abs(Cl_integral-Cl_roll);

rollTable = table( ...
    deltaA_list(:), ...
    Lroll_Nm, ...
    Cl_roll, ...
    Cl_integral, ...
    error_Cl, ...
    'VariableNames',{ ...
    'deltaA_deg', ...
    'Lroll_Nm', ...
    'Cl_solver', ...
    'Cl_integral', ...
    'Error_abs'});

disp('Verificação do momento de balanço:');
disp(rollTable);

assert(all(error_Cl<1e-10), ...
    'Erro no cálculo do momento de balanço.');

disp('Momento de balanço verificado com sucesso.');

%% 10. Distribuição de sustentação

figLift = figure( ...
    'Color','w', ...
    'Name','Distribuição de sustentação');

hold on;
grid on;
box on;

for k = 1:nCases

    plot(y,cl_span(:,k), ...
        'Color',colors(k,:), ...
        'LineWidth',1.8);

end

% Limites geométricos dos ailerons
xline(-yae,'--k','HandleVisibility','off');
xline(-yai,'--k','HandleVisibility','off');
xline( yai,'--k','HandleVisibility','off');
xline( yae,'--k','HandleVisibility','off');

xlabel('$y$ [m]','Interpreter','latex');

ylabel('$c_l (y)$','Interpreter','latex');

title('Distribuição de sustentação ao longo da envergadura');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

xlim([-wing.b/2 wing.b/2]);

set(gca,'FontSize',11);

hold off;

%% 11. Distribuição de resistência

figDrag = figure( ...
    'Color','w', ...
    'Name','Distribuição de resistência');

hold on;
grid on;
box on;

for k = 1:nCases

    plot(y,d_span(:,k), ...
        'Color',colors(k,:), ...
        'LineWidth',1.8);

end

% Limites geométricos dos ailerons
xline(-yae,'--k','HandleVisibility','off');
xline(-yai,'--k','HandleVisibility','off');
xline( yai,'--k','HandleVisibility','off');
xline( yae,'--k','HandleVisibility','off');

xlabel('$y$ [m]','Interpreter','latex');

ylabel('$d(y)$ [N/m]', ...
    'Interpreter','latex');

title('Distribuição de resistência ao longo da envergadura');

legend(legendLabels, ...
    'Interpreter','latex', ...
    'Location','best');

xlim([-wing.b/2 wing.b/2]);

set(gca,'FontSize',11);

hold off;

%% 12. Estudo de sensibilidade à discretização

N_sens = [40 80 120 160 240];

delta_sens = [2 5];

nN = numel(N_sens);
nDelta_sens = numel(delta_sens);

% Inicialização dos resultados
CL_sens = NaN(nN,nDelta_sens);
CD_sens = NaN(nN,nDelta_sens);
CDi_sens = NaN(nN,nDelta_sens);
Cl_sens = NaN(nN,nDelta_sens);

D_sens = NaN(nN,nDelta_sens);
iter_sens = NaN(nN,nDelta_sens);

conv_sens = false(nN,nDelta_sens);

% Discretização dos ailerons
nAileron_sens = NaN(nN,1);
ba_sens = NaN(nN,1);

% Distribuições locais
y_sens = cell(nN,1);
cl_sens = cell(nN,nDelta_sens);
d_sens = cell(nN,nDelta_sens);

for i = 1:nN

    N_test = N_sens(i);

    % Discretização da asa
    sec_test = discretize( ...
        wing,N_test,cfg.spacing);

    y_test = sec_test.y(:);

    y_sens{i} = y_test;

    % Secções do aileron direito
    mask_test = y_test >= yai & ...
                y_test <= yae;

    nAileron_sens(i) = nnz(mask_test);

    % Comprimento discretizado do aileron
    dy_test = diff(sec_test.yEdge(:));

    ba_sens(i) = sum(dy_test(mask_test));

    for j = 1:nDelta_sens

        delta_test = delta_sens(j);

        % Aplicação das deflexões
        sec_test.delta = aileronDelta( ...
            y_test,yai,yae,delta_test);

        % Opções originais
        opts_test = cfg.opts;

        % Resolução aerodinâmica
        res_test = solveLLT( ...
            sec_test, ...
            af_aileron, ...
            alpha_test, ...
            flight, ...
            opts_test);

        % Fatores de relaxação alternativos
        if ~res_test.converged

            for D_test = [0.03 0.02 0.01 0.005]

                opts_test.D = D_test;

                res_test = solveLLT( ...
                    sec_test, ...
                    af_aileron, ...
                    alpha_test, ...
                    flight, ...
                    opts_test);

                if res_test.converged
                    break;
                end

            end

        end

        % Estado de convergência
        conv_sens(i,j) = res_test.converged;

        D_sens(i,j) = res_test.opts.D;
        iter_sens(i,j) = res_test.iter;

        if res_test.converged

            out_test = wingCoefficients( ...
                res_test,sec_test,wing,flight);

            CL_sens(i,j) = out_test.CL;
            CD_sens(i,j) = out_test.CD;
            CDi_sens(i,j) = out_test.CDi;
            Cl_sens(i,j) = out_test.Cl;

            cl_sens{i,j} = out_test.cl(:);
            d_sens{i,j} = out_test.d(:);

        end

        fprintf(['N = %d | delta = %.1f | ' ...
                 'Cl_roll = %.8f | D = %.5f | ' ...
                 'Converged = %d\n'], ...
                 N_test,delta_test, ...
                 Cl_sens(i,j), ...
                 D_sens(i,j), ...
                 conv_sens(i,j));

    end

end

disp('Estudo de sensibilidade concluído.');

%% 13. Erros relativos da discretização

idxRef = find(N_sens==240,1);

err_CL_sens = NaN(nN,nDelta_sens);
err_CDi_sens = NaN(nN,nDelta_sens);
err_Cl_sens = NaN(nN,nDelta_sens);

for j = 1:nDelta_sens

    if ~conv_sens(idxRef,j)

        warning(['Referência não convergida ' ...
            'para delta = %.1f graus.'], ...
            delta_sens(j));

        continue;

    end

    err_CL_sens(:,j) = 100*abs( ...
        (CL_sens(:,j)-CL_sens(idxRef,j)) ...
        ./CL_sens(idxRef,j));

    err_CDi_sens(:,j) = 100*abs( ...
        (CDi_sens(:,j)-CDi_sens(idxRef,j)) ...
        ./CDi_sens(idxRef,j));

    err_Cl_sens(:,j) = 100*abs( ...
        (Cl_sens(:,j)-Cl_sens(idxRef,j)) ...
        ./Cl_sens(idxRef,j));

end

%% Tabelas de sensibilidade

sensitivityTables = cell(nDelta_sens,1);

for j = 1:nDelta_sens

    sensitivityTables{j} = table( ...
        N_sens(:), ...
        nAileron_sens, ...
        ba_sens, ...
        CL_sens(:,j), ...
        CDi_sens(:,j), ...
        Cl_sens(:,j), ...
        err_CL_sens(:,j), ...
        err_CDi_sens(:,j), ...
        err_Cl_sens(:,j), ...
        D_sens(:,j), ...
        conv_sens(:,j), ...
        'VariableNames',{ ...
        'N', ...
        'N_aileron', ...
        'ba_discretizado_m', ...
        'CL', ...
        'CDi', ...
        'Cl_roll', ...
        'Error_CL_pct', ...
        'Error_CDi_pct', ...
        'Error_Cl_pct', ...
        'D', ...
        'Converged'});

    fprintf('\nSensibilidade para delta = %.1f graus\n', ...
        delta_sens(j));

    disp(sensitivityTables{j});

end

%% 14. Verificação da discretização N = 80

tol_mesh = 0.5; % Percentagem

idx80 = find(N_sens==80,1);

accepted = ...
    conv_sens(idx80,:) & ...
    conv_sens(idxRef,:) & ...
    err_CL_sens(idx80,:) <= tol_mesh & ...
    err_CDi_sens(idx80,:) <= tol_mesh & ...
    err_Cl_sens(idx80,:) <= tol_mesh;

meshAileronTable = table( ...
    delta_sens(:), ...
    err_CL_sens(idx80,:).', ...
    err_CDi_sens(idx80,:).', ...
    err_Cl_sens(idx80,:).', ...
    accepted(:), ...
    'VariableNames',{ ...
    'deltaA_deg', ...
    'Error_CL_pct', ...
    'Error_CDi_pct', ...
    'Error_Cl_pct', ...
    'Accepted_N80'});

disp('Verificação da discretização N = 80:');
disp(meshAileronTable);

%% 15. Sensibilidade das distribuições locais

idxDelta = find(delta_sens==5,1);

figSensitivity = figure( ...
    'Color','w', ...
    'Name','Sensibilidade da distribuição de sustentação');

hold on;
grid on;
box on;

colorsN = lines(nN);

for i = 1:nN

    if conv_sens(i,idxDelta)

        plot(y_sens{i}, ...
            cl_sens{i,idxDelta}, ...
            'Color',colorsN(i,:), ...
            'LineWidth',1.4, ...
            'DisplayName',sprintf('N = %d',N_sens(i)));

    end

end

% Limites geométricos dos ailerons
xline(-yae,'--k','HandleVisibility','off');
xline(-yai,'--k','HandleVisibility','off');
xline( yai,'--k','HandleVisibility','off');
xline( yae,'--k','HandleVisibility','off');

xlabel('$y$ [m]','Interpreter','latex');

ylabel('$c_l(y)$','Interpreter','latex');

title('Sensibilidade da sustentação - deflexão de 5 graus');

legend('show','Location','best');

xlim([-wing.b/2 wing.b/2]);

set(gca,'FontSize',11);

hold off;

%% 16. Preparação das pastas de exportação

resultsDir = fullfile(root,'results','ailerons');
figuresDir = fullfile(root,'figures','ailerons');

if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end

if ~exist(figuresDir,'dir')
    mkdir(figuresDir);
end

fprintf('\nPasta de resultados:\n%s\n',resultsDir);
fprintf('\nPasta de figuras:\n%s\n',figuresDir);


%% 17. Exportação das tabelas principais

% Coeficientes aerodinâmicos globais
writetable(asymmetricTable, ...
    fullfile(resultsDir,'asymmetric_coefficients.csv'));

% Convergência do solver
writetable(solverTable, ...
    fullfile(resultsDir,'solver_convergence.csv'));

% Verificação do caso de referência
writetable(referenceTable, ...
    fullfile(resultsDir,'reference_verification.csv'), ...
    'WriteRowNames',true);

% Verificação do momento de balanço
writetable(rollTable, ...
    fullfile(resultsDir,'rolling_moment.csv'));

% Verificação da discretização
writetable(meshAileronTable, ...
    fullfile(resultsDir,'mesh_verification.csv'));

%% Sensibilidade numérica

sensitivityFullTable = table();

for j = 1:nDelta_sens

    T = sensitivityTables{j};

    T.deltaA_deg = repmat( ...
        delta_sens(j),height(T),1);

    T = movevars(T,'deltaA_deg','Before','N');

    sensitivityFullTable = [sensitivityFullTable; T];

end

writetable(sensitivityFullTable, ...
    fullfile(resultsDir,'mesh_sensitivity.csv'));

%% Verificação geométrica dos ailerons

ba_real = yae-yai;

error_ba = 100*abs( ...
    (ba_sens-ba_real)/ba_real);

aileronMeshGeometry = table( ...
    N_sens(:), ...
    nAileron_sens(:), ...
    ba_sens(:), ...
    error_ba(:), ...
    'VariableNames',{ ...
    'N', ...
    'N_aileron', ...
    'ba_discretizado_m', ...
    'Error_ba_pct'});

writetable(aileronMeshGeometry, ...
    fullfile(resultsDir,'mesh_geometry.csv'));

disp('Tabelas principais exportadas com sucesso.');

%% 18. Exportação das distribuições locais

[yGrid,deltaGrid] = ndgrid( ...
    y(:),deltaA_list(:));

spanwiseTable = table( ...
    yGrid(:), ...
    deltaGrid(:), ...
    rad2deg(delta_span(:)), ...
    cl_span(:), ...
    l_span(:), ...
    d_span(:), ...
    di_span(:), ...
    d0_span(:), ...
    Gamma_span(:), ...
    alphaI_span(:), ...
    alphaEff_span(:), ...
    'VariableNames',{ ...
    'y_m', ...
    'deltaA_deg', ...
    'delta_local_deg', ...
    'cl', ...
    'Lift_N_m', ...
    'Drag_N_m', ...
    'InducedDrag_N_m', ...
    'ProfileDrag_N_m', ...
    'Gamma_m2_s', ...
    'alphaI_deg', ...
    'alphaEff_deg'});

writetable(spanwiseTable, ...
    fullfile(resultsDir,'spanwise_distributions.csv'));

fprintf('\nNúmero de resultados locais: %d\n', ...
    height(spanwiseTable));

disp('Distribuições locais exportadas.');

%% 19. Exportação das figuras

figureNames = { ...
    'Distribuição das deflexões', ...
    'Distribuição de sustentação', ...
    'Distribuição de resistência', ...
    'Sensibilidade da distribuição de sustentação'};

fileNames = { ...
    'aileron_deflection_span', ...
    'aileron_lift_span', ...
    'aileron_drag_span', ...
    'aileron_mesh_sensitivity'};

nExported = 0;

for i = 1:numel(figureNames)

    fig = findall(groot, ...
        'Type','figure', ...
        'Name',figureNames{i});

    if isempty(fig)

        warning('Figura não encontrada: %s', ...
            figureNames{i});

        continue;

    end

    fig = fig(1);

    % PDF vetorial para LaTeX
    exportgraphics(fig, ...
        fullfile(figuresDir,[fileNames{i},'.pdf']), ...
        'ContentType','vector', ...
        'BackgroundColor','white');

    % PNG de alta resolução
    exportgraphics(fig, ...
        fullfile(figuresDir,[fileNames{i},'.png']), ...
        'Resolution',300, ...
        'BackgroundColor','white');

    % Figura editável em MATLAB
    savefig(fig, ...
        fullfile(figuresDir,[fileNames{i},'.fig']));

    nExported = nExported+1;

end

fprintf('Figuras exportadas: %d/%d\n', ...
    nExported,numel(figureNames));

assert(nExported==numel(figureNames), ...
    'Existem figuras por exportar.');

%% 20. Armazenamento dos resultados MATLAB

save(fullfile(resultsDir,'ailerons_results.mat'), ...
    'cfg', ...
    'model', ...
    'N', ...
    'y', ...
    'alpha_test', ...
    'deltaA_list', ...
    'delta_span', ...
    'CL_cases','CD_cases', ...
    'CDi_cases','CD0_cases', ...
    'CM_cases','Cl_roll','E_cases', ...
    'cl_span','l_span','d_span', ...
    'di_span','d0_span', ...
    'Gamma_span', ...
    'alphaI_span','alphaEff_span', ...
    'conv_cases','status_cases', ...
    'iter_cases','D_cases','residual_cases', ...
    'res_cases','out_cases', ...
    'asymmetricTable', ...
    'solverTable', ...
    'referenceTable', ...
    'rollTable', ...
    'meshAileronTable', ...
    'sensitivityFullTable', ...
    'aileronMeshGeometry', ...
    'spanwiseTable', ...
    'N_sens','delta_sens', ...
    'CL_sens','CD_sens', ...
    'CDi_sens','Cl_sens', ...
    'conv_sens','D_sens','iter_sens', ...
    'err_CL_sens','err_CDi_sens','err_Cl_sens', ...
    'y_sens','cl_sens','d_sens');

fprintf('\n====================================\n');
fprintf('ESTUDO DOS AILERONS CONCLUÍDO\n');
fprintf('====================================\n');

fprintf('Número de secções: %d\n',N);

fprintf('Casos convergidos: %d/%d\n', ...
    nnz(conv_cases),nCases);

fprintf('Perfil de referência: %s\n',cfg.af.name);

disp('Todos os resultados foram exportados.');
