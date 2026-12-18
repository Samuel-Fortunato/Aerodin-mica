%% STUDY_ASPECT_RATIO
clc;
clear;
close all;

%% 1. Configuração inicial

% Localização do script
scriptPath = mfilename('fullpath');

assert(~isempty(scriptPath), ...
    'Execute o script completo a partir do ficheiro.');

% Localização da pasta Solver
root = fileparts(fileparts(scriptPath));

assert(isfile(fullfile(root,'config_C2.m')), ...
    'Não foi possível localizar a pasta Solver.');

% Adicionar as funções ao MATLAB Path
addpath(genpath(root),'-begin');

% Verificar a configuração utilizada
assert(strcmpi(which('config_C2'), ...
    fullfile(root,'config_C2.m')), ...
    'Está a ser utilizada outra versão de config_C2.');

cfg = config_C2();

fprintf('Pasta Solver: %s\n',root);
fprintf('Perfil aerodinâmico: %s\n',cfg.af.name);
%% 2. Parâmetros geométricos constantes

S = cfg.wing.S;
lambda = cfg.wing.lambda;
AR_real = cfg.wing.AR;

%% 3 Valores de longamento

AR_list = [4, 6, 8, AR_real, 12, 16, 20];

nAR = numel(AR_list);

%% 4. Inicialização dos vetores

b_list = zeros(nAR,1);
cr_list = zeros(nAR,1);
ct_list = zeros(nAR,1);

S_check = zeros(nAR,1);
lambda_check = zeros(nAR,1);
AR_check = zeros(nAR,1);


%% Geração das geometrias

for k = 1:nAR
    AR = AR_list(k);

    % Evergadura
    b= sqrt(AR*S);

    % Corda na raíz
    cr = 2*S/(b*(1+lambda));

    % Corda na ponta
    ct = lambda*cr;

    % Armazenamento dos parâmetros

    b_list(k) = b;
    cr_list(k) = cr;
    ct_list(k) = ct;

    % Geração da asa trapezoidal
    wings(k) = wingTrapezoid(b,cr,ct,0,0);

    S_check(k) = wings(k).S;
    lambda_check(k) = wings(k).lambda;
    AR_check(k) = wings(k).AR;
end

%% 6. Tabela resultados

geometryTable = table( ...
    AR_list(:), ...
    b_list, ...
    cr_list, ...
    ct_list(:), ...
    S_check, ...
    lambda_check, ...
    AR_check, ...
    'VariableNames',{ ...
    'AR', ...
    'b_m' ...
    'cr_m' ...
    'ct_m', ...
    'S_m2', ...
    'lambda', ...
    'AR_check'});

disp('Parmâmetros geométricos das asas:');
disp(geometryTable);

%% 7. Verificação das restrições

assert(all(abs(S_check-S) < 1e-10), ...
    'A superície alar não é constante.');
assert(all(abs(lambda_check - lambda) < 1e-10), ...
    'O estreitamento não é constante.');
assert(all(abs(AR_check - AR_list(:)) < 1e-10), ...
    'Erro no cálculo do alongamento.');

disp('Verificação geométrica concluída com sucesso.');

%% 8. Cálculo aerodinâmico para cada alongamento

% Intervalo de ângulos de ataque [graus]
alpha_list = -10:1:20;

% Número de àngulos de ataque
nAlpha = numel(alpha_list);

% Inicialização das matrizes de resultados
CL = NaN(nAlpha,nAR);
CD = NaN(nAlpha,nAR);
CDi = NaN(nAlpha,nAR);
CD0 = NaN(nAlpha,nAR);
E = NaN(nAlpha,nAR);

% Estudo de convergência
converged = false(nAlpha,nAR);

% Resultados completos de cada asa

results = cell(nAR,1);

for k = 1:nAR
    fprintf('\nA calcular AR = %.4f.... \n', AR_list(k));

    % Discretização da asa
    
    sec = discretize(wings(k),cfg.N,cfg.spacing);

    % Varrimeento dos ângulos de ataque
   
    sw = sweepAlpha( ...
        sec, ...
        wings(k), ...
        cfg.af, ...
        alpha_list, ...
        cfg.flight, ...
        cfg.opts);

    % Armazenameno dos resulados
    
    results{k} = sw;
    CL(:,k) = sw.CL(:);
    CD(:,k) = sw.CD(:);
    CDi(:,k) = sw.CDi(:);
    CD0(:,k) = sw.CD0(:);
    E(:,k) = sw.E(:);

    
    converged(:,k) = sw.converged(:);
    fprintf('Casos convergidos: %d/%d\n', ...
        sum(converged(:,k)),nAlpha);
end
disp('Cálculo aerodinâmico concluído.');



%% 8.1. Recuperação dos casos não convergidos

% Estado inicial da convergência
converged_initial = converged;

% Fatores de relaxação alternativos
D_retry = [0.03 0.02 0.01 0.005];

% Fator utilizado nos casos recuperados
D_recovered = NaN(nAlpha,nAR);

% Estado final dos casos repetidos
status_retry = cell(nAlpha,nAR);

fprintf('\nRecuperação dos casos não convergidos\n');

for k = 1:nAR

    % Discretização da asa
    sec_retry = discretize( ...
        wings(k),cfg.N,cfg.spacing);

    % Identificação dos casos não convergidos
    failedIdx = find(~converged(:,k));

    for j = 1:numel(failedIdx)

        i = failedIdx(j);

        alpha_retry = alpha_list(i);

        fprintf('\nAR = %.4f | alpha = %.2f\n', ...
            AR_list(k),alpha_retry);

        for r = 1:numel(D_retry)

            % Opções numéricas alternativas
            opts_retry = cfg.opts;
            opts_retry.D = D_retry(r);

            % Resolução direta
            res_retry = solveLLT( ...
                sec_retry, ...
                cfg.af, ...
                alpha_retry, ...
                cfg.flight, ...
                opts_retry);

            status_retry{i,k} = res_retry.status;

            fprintf('D = %.4f | Estado = %s\n', ...
                D_retry(r),res_retry.status);

            if res_retry.converged

                % Cálculo dos coeficientes
                out_retry = wingCoefficients( ...
                    res_retry, ...
                    sec_retry, ...
                    wings(k), ...
                    cfg.flight);

                % Verificação dos resultados
                coeff = [out_retry.CL, ...
                         out_retry.CD, ...
                         out_retry.CDi, ...
                         out_retry.CD0, ...
                         out_retry.E];

                if all(isfinite(coeff)) && ...
                        out_retry.CD > 0

                    % Atualização das matrizes
                    CL(i,k) = out_retry.CL;
                    CD(i,k) = out_retry.CD;
                    CDi(i,k) = out_retry.CDi;
                    CD0(i,k) = out_retry.CD0;
                    E(i,k) = out_retry.E;

                    converged(i,k) = true;

                    D_recovered(i,k) = D_retry(r);

                    disp('Caso recuperado.');

                    % Passar ao próximo ângulo
                    break;

                end

            end

        end

    end

end

%% Resumo da recuperação

nRecovered = nnz(converged & ~converged_initial);

fprintf('\nCasos convergidos inicialmente: %d/%d\n', ...
    nnz(converged_initial),nAlpha*nAR);

fprintf('Casos recuperados: %d\n',nRecovered);

fprintf('Total final de casos convergidos: %d/%d\n', ...
    nnz(converged),nAlpha*nAR);


%% 9. Verificação da convergência 

nConverged = sum(converged,1).';
nFailed = nAlpha - nConverged;

convergenceTable = table( ...
    AR_list(:), ...
    nConverged(:), ...
    nFailed(:), ...
    100*nConverged(:)/nAlpha, ...
    'VariableNames',{ ...
    'AR', ...
    'Converged', ...
    'Failed', ...
    'Convergence_pct'});
disp('Resumo de convergência:');
disp(convergenceTable);
fprintf('\nTotal de casos convergidos: %d/%d\n', ...
    sum(converged(:)),nAR*nAlpha);


%% 10. Identificação dos casos não convergidos

for k = 1:nAR

    failedAlpha = alpha_list(~converged(:,k));

    if ~isempty(failedAlpha)

        fprintf('\nAR = %.4f\n',AR_list(k));

        disp('Ângulos sem convergência [graus]:');
        disp(failedAlpha);

        fprintf('Número de casos não convergidos: %d\n', ...
            numel(failedAlpha));

    end

end

%% 11. Verificação do caso de referência

% Identificação do alongamento real
[~,idxAR] = min(abs(AR_list - AR_real));

% Identificação do ângulo de ataque de 5 graus
idxAlpha = find(alpha_list == 5,1);

fprintf('\nCaso de referência SR22:\n');

fprintf('AR  = %.4f\n',AR_list(idxAR));
fprintf('alpha = %.2f graus\n',alpha_list(idxAlpha));

fprintf('CL  = %.4f\n',CL(idxAlpha,idxAR));
fprintf('CDi = %.5f\n',CDi(idxAlpha,idxAR));
fprintf('CD0 = %.5f\n',CD0(idxAlpha,idxAR));
fprintf('CD  = %.5f\n',CD(idxAlpha,idxAR));
fprintf('E   = %.4f\n',E(idxAlpha,idxAR));

fprintf('Converged = %d\n', ...
    converged(idxAlpha,idxAR));

%% 12. Filtragem dos resultados não convergidos

% Cópias das matrizes originais
CL_plot = CL;
CD_plot = CD;
CDi_plot = CDi;
CD0_plot = CD0;
E_plot = E;

% Identificação dos resultados inválidos
invalid = ~converged | ...
    ~isfinite(CL) | ...
    ~isfinite(CD) | ...
    ~isfinite(CDi) | ...
    ~isfinite(CD0) | ...
    ~isfinite(E) | ...
    CD <= 0;

% Exclusão dos resultados inválidos
CL_plot(invalid) = NaN;
CD_plot(invalid) = NaN;
CDi_plot(invalid) = NaN;
CD0_plot(invalid) = NaN;
E_plot(invalid) = NaN;

disp('Filtragem dos resultados concluída.');

%% 13. Determinação da eficiência máxima

Emax = NaN(nAR,1);
alpha_Emax = NaN(nAR,1);

CL_Emax = NaN(nAR,1);
CD_Emax = NaN(nAR,1);
CDi_Emax = NaN(nAR,1);
CD0_Emax = NaN(nAR,1);

for k = 1:nAR

    % Índices dos resultados válidos
    validIdx = find(isfinite(E_plot(:,k)));

    if isempty(validIdx)
        continue;
    end

    % Eficiência máxima
    [Emax(k),idxLocal] = max(E_plot(validIdx,k));

    idxMax = validIdx(idxLocal);

    % Parâmetros correspondentes
    alpha_Emax(k) = alpha_list(idxMax);

    CL_Emax(k) = CL_plot(idxMax,k);
    CD_Emax(k) = CD_plot(idxMax,k);
    CDi_Emax(k) = CDi_plot(idxMax,k);
    CD0_Emax(k) = CD0_plot(idxMax,k);

end

%% Tabela de eficiência máxima

efficiencyTable = table( ...
    AR_list(:), ...
    Emax(:), ...
    alpha_Emax(:), ...
    CL_Emax(:), ...
    CD_Emax(:), ...
    CDi_Emax(:), ...
    CD0_Emax(:), ...
    'VariableNames', { ...
    'AR', ...
    'Emax', ...
    'alpha_deg', ...
    'CL', ...
    'CD', ...
    'CDi', ...
    'CD0'});

disp('Eficiência máxima para cada alongamento:');
disp(efficiencyTable);

%% 14. Polar aerodinâmica

colors = lines(nAR);

legendLabels = compose('AR = %.2f',AR_list);

legendLabels{idxAR} = sprintf( ...
    'AR = %.2f (SR22)',AR_real);

figure('Color','w','Name','Polar aerodinâmica');

hold on;
grid on;
box on;

for k = 1:nAR

    if k == idxAR

        plot(CD_plot(:,k),CL_plot(:,k), ...
            'k-', ...
            'LineWidth',2.5);

    else

        plot(CD_plot(:,k),CL_plot(:,k), ...
            'Color',colors(k,:), ...
            'LineWidth',1.5);

    end

end

xlabel('$C_D$','Interpreter','latex');
ylabel('$C_L$','Interpreter','latex');

title('Polar aerodinâmica para diferentes alongamentos');

legend(legendLabels,'Location','best');

set(gca,'FontSize',11);

hold off;

%% 15. Eficiência aerodinâmica

figure('Color','w','Name','Eficiência aerodinâmica');

hold on;
grid on;
box on;

for k = 1:nAR

    if k == idxAR

        plot(alpha_list,E_plot(:,k), ...
            'k-', ...
            'LineWidth',2.5);

    else

        plot(alpha_list,E_plot(:,k), ...
            'Color',colors(k,:), ...
            'LineWidth',1.5);

    end

end

% Identificação dos máximos
for k = 1:nAR

    if k == idxAR
        markerColor = [0 0 0];
    else
        markerColor = colors(k,:);
    end

    plot(alpha_Emax(k),Emax(k),'o', ...
        'Color',markerColor, ...
        'MarkerFaceColor',markerColor, ...
        'MarkerSize',5, ...
        'HandleVisibility','off');

end

xlabel('$\alpha$ [graus]','Interpreter','latex');

ylabel('$E=C_L/C_D$','Interpreter','latex');

title('Eficiência aerodinâmica para diferentes alongamentos');

legend(legendLabels,'Location','best');

set(gca,'FontSize',11);

hold off;

%% 16. Influência do alongamento na eficiência máxima

figure('Color','w','Name','Eficiência máxima');

hold on;
grid on;
box on;

% Curva da eficiência máxima
plot(AR_list,Emax, ...
    '-o', ...
    'Color',[0 0.4470 0.7410], ...
    'MarkerFaceColor',[0 0.4470 0.7410], ...
    'MarkerSize',6, ...
    'LineWidth',1.8);

% Identificação da asa original SR22
plot(AR_real,Emax(idxAR), ...
    'ro', ...
    'MarkerFaceColor','r', ...
    'MarkerSize',8);

xline(AR_real,'--k', ...
    'HandleVisibility','off');

xlabel('$\Lambda$','Interpreter','latex');

ylabel('$E_{\mathrm{max}}$','Interpreter','latex');

title('Influência do alongamento na eficiência máxima');

legend('Eficiência máxima','SR22', ...
    'Location','best');

set(gca,'FontSize',11);

hold off;

%% 17. Estudo de sensibilidade à discretização

% Valores de discretização
N_list = [40 80 120 160 240];

nN = numel(N_list);

% Geometrias representativas
idxStudy = [1 idxAR nAR];

nStudy = numel(idxStudy);

% Ângulo de ataque de referência [graus]
alpha_test = 5;

% Inicialização das matrizes
CL_N = NaN(nN,nStudy);
CDi_N = NaN(nN,nStudy);
CD_N = NaN(nN,nStudy);
E_N = NaN(nN,nStudy);

conv_N = false(nN,nStudy);

for j = 1:nStudy

    k = idxStudy(j);

    fprintf('\nEstudo de sensibilidade: AR = %.4f\n', ...
        AR_list(k));

    for i = 1:nN

        N_test = N_list(i);

        % Discretização da asa
        sec = discretize( ...
            wings(k),N_test,cfg.spacing);

        
        % Opções numéricas do solver
        opts_mesh = cfg.opts;
        
        % Ajuste do fator de relaxação para AR = 4
        if abs(AR_list(k)-4) < 1e-10
            opts_mesh.D = 0.03;
        end
        
        % Cálculo aerodinâmico
        sw = sweepAlpha( ...
            sec, ...
            wings(k), ...
            cfg.af, ...
            alpha_test, ...
            cfg.flight, ...
            opts_mesh);


        % Estado de convergência
        conv_N(i,j) = sw.converged;

        % Armazenamento dos resultados válidos
        if sw.converged

            CL_N(i,j) = sw.CL;
            CDi_N(i,j) = sw.CDi;
            CD_N(i,j) = sw.CD;
            E_N(i,j) = sw.E;

        end

        fprintf(['N = %d | CL = %.6f | ' ...
            'CDi = %.6f | E = %.6f | ' ...
            'Converged = %d\n'], ...
            N_test, ...
            CL_N(i,j), ...
            CDi_N(i,j), ...
            E_N(i,j), ...
            conv_N(i,j));

    end

end

%% 18. Cálculo dos erros relativos

% Referência: N = 240
idxRef = numel(N_list);

err_CL = NaN(nN,nStudy);
err_CDi = NaN(nN,nStudy);
err_E = NaN(nN,nStudy);

for j = 1:nStudy

    % Verificação da solução de referência
    if ~conv_N(idxRef,j)

        warning(['A solução de referência não ' ...
            'convergiu para AR = %.4f'], ...
            AR_list(idxStudy(j)));

        continue;

    end

    % Erro relativo de CL
    err_CL(:,j) = 100*abs( ...
        (CL_N(:,j)-CL_N(idxRef,j)) ...
        ./CL_N(idxRef,j));

    % Erro relativo de CDi
    err_CDi(:,j) = 100*abs( ...
        (CDi_N(:,j)-CDi_N(idxRef,j)) ...
        ./CDi_N(idxRef,j));

    % Erro relativo da eficiência
    err_E(:,j) = 100*abs( ...
        (E_N(:,j)-E_N(idxRef,j)) ...
        ./E_N(idxRef,j));

end

%% Apresentação dos resultados

for j = 1:nStudy

    fprintf('\nSensibilidade numérica: AR = %.4f\n', ...
        AR_list(idxStudy(j)));

    sensitivityTable = table( ...
        N_list(:), ...
        CL_N(:,j), ...
        CDi_N(:,j), ...
        E_N(:,j), ...
        err_CL(:,j), ...
        err_CDi(:,j), ...
        err_E(:,j), ...
        conv_N(:,j), ...
        'VariableNames', { ...
        'N', ...
        'CL', ...
        'CDi', ...
        'E', ...
        'Error_CL_pct', ...
        'Error_CDi_pct', ...
        'Error_E_pct', ...
        'Converged'});

    disp(sensitivityTable);

end

%% 19. Verificação de N = 80

tol_mesh = 0.5; % Percentagem

idx80 = find(N_list == 80,1);

% Critério de aceitação
accepted = conv_N(idx80,:) & ...
    conv_N(idxRef,:) & ...
    err_CL(idx80,:) <= tol_mesh & ...
    err_CDi(idx80,:) <= tol_mesh & ...
    err_E(idx80,:) <= tol_mesh;

meshTable = table( ...
    reshape(AR_list(idxStudy),[],1), ...
    err_CL(idx80,:).', ...
    err_CDi(idx80,:).', ...
    err_E(idx80,:).', ...
    accepted(:), ...
    'VariableNames', { ...
    'AR', ...
    'Error_CL_pct', ...
    'Error_CDi_pct', ...
    'Error_E_pct', ...
    'Accepted_N80'});

disp('Verificação da discretização N = 80:');
disp(meshTable);

%% 20. Diagnóstico da não convergência para AR = 4

k_test = 1;

alpha_test = 5;

N_diag = [80 120 160 240];

fprintf('\nDiagnóstico do solver para AR = 4\n');

for i = 1:numel(N_diag)

    % Discretização
    sec = discretize( ...
        wings(k_test), ...
        N_diag(i), ...
        cfg.spacing);

    % Resolução direta do solver
    res_diag = solveLLT( ...
        sec, ...
        cfg.af, ...
        alpha_test, ...
        cfg.flight, ...
        cfg.opts);

    % Apresentação dos resultados
    fprintf('\nN = %d\n',N_diag(i));

    fprintf('D = %.6f\n',res_diag.opts.D);

    fprintf('Estado = %s\n',res_diag.status);

    fprintf('Iterações = %d\n',res_diag.iter);

    fprintf('Converged = %d\n',res_diag.converged);

    % Intervalo dos ângulos efetivos
    alphaEff_deg = rad2deg(res_diag.alphaEff);

    fprintf('alpha_eff_min = %.4f graus\n', ...
        min(alphaEff_deg));

    fprintf('alpha_eff_max = %.4f graus\n', ...
        max(alphaEff_deg));

end

% Intervalo disponível das curvas 2D
disp('Intervalo disponível das curvas 2D [graus]:');

disp(rad2deg(cfg.af.alphaRange));

%% 21. Sensibilidade ao fator de relaxação

k_test = 1;

N_test = 240;

alpha_test = 5;

sec = discretize( ...
    wings(k_test), ...
    N_test, ...
    cfg.spacing);

% Valores do fator de relaxação
D_list = [recommendedD(sec), ...
    0.03, 0.02, 0.01, 0.005];

nD = numel(D_list);

% Inicialização
CL_D = NaN(nD,1);
CDi_D = NaN(nD,1);
E_D = NaN(nD,1);

iter_D = NaN(nD,1);

conv_D = false(nD,1);

status_D = cell(nD,1);

for i = 1:nD

    % Cópia das opções originais
    opts_test = cfg.opts;

    % Alteração do fator de relaxação
    opts_test.D = D_list(i);

    % Resolução
    res_test = solveLLT( ...
        sec, ...
        cfg.af, ...
        alpha_test, ...
        cfg.flight, ...
        opts_test);

    % Estado do solver
    conv_D(i) = res_test.converged;
    status_D{i} = res_test.status;
    iter_D(i) = res_test.iter;

    % Coeficientes aerodinâmicos
    if res_test.converged

        out_test = wingCoefficients( ...
            res_test, ...
            sec, ...
            wings(k_test), ...
            cfg.flight);

        CL_D(i) = out_test.CL;
        CDi_D(i) = out_test.CDi;
        E_D(i) = out_test.E;

    end

    fprintf(['D = %.6f | Iter = %d | ' ...
        'Estado = %s\n'], ...
        D_list(i), ...
        iter_D(i), ...
        status_D{i});

end

%% Tabela de resultados

relaxationTable = table( ...
    D_list(:), ...
    CL_D(:), ...
    CDi_D(:), ...
    E_D(:), ...
    iter_D(:), ...
    conv_D(:), ...
    status_D(:), ...
    'VariableNames', { ...
    'D', ...
    'CL', ...
    'CDi', ...
    'E', ...
    'Iterations', ...
    'Converged', ...
    'Status'});

disp('Estudo do fator de relaxação:');
disp(relaxationTable);

%% 22. Preparação das pastas de exportação

resultsDir = fullfile(root,'results','aspect_ratio');
figuresDir = fullfile(root,'figures','aspect_ratio');

if ~exist(resultsDir,'dir')
    mkdir(resultsDir);
end

if ~exist(figuresDir,'dir')
    mkdir(figuresDir);
end

fprintf('\nPasta de resultados:\n%s\n',resultsDir);
fprintf('\nPasta de figuras:\n%s\n',figuresDir);

%% 23. Exportação das tabelas principais

% Parâmetros geométricos
writetable(geometryTable, ...
    fullfile(resultsDir,'geometry_AR.csv'));

% Convergência do estudo
writetable(convergenceTable, ...
    fullfile(resultsDir,'convergence_AR.csv'));

% Eficiência máxima
writetable(efficiencyTable, ...
    fullfile(resultsDir,'efficiency_max_AR.csv'));

% Verificação da discretização
writetable(meshTable, ...
    fullfile(resultsDir,'mesh_verification_AR.csv'));

% Estudo do fator de relaxação
writetable(relaxationTable, ...
    fullfile(resultsDir,'relaxation_AR4.csv'));

% Identificação dos casos recuperados
[i_rec,k_rec] = find(converged & ~converged_initial);

recoveredTable = table( ...
    reshape(AR_list(k_rec),[],1), ...
    reshape(alpha_list(i_rec),[],1), ...
    D_recovered(sub2ind( ...
    size(D_recovered),i_rec,k_rec)), ...
    'VariableNames',{'AR','alpha_deg','D'});

writetable(recoveredTable, ...
    fullfile(resultsDir,'recovered_cases.csv'));

disp('Tabelas principais exportadas com sucesso.');

%% 24. Exportação dos resultados aerodinâmicos

% Matrizes de alongamento e ângulo de ataque
[alphaGrid,ARGrid] = ndgrid(alpha_list,AR_list);

% Tabela completa dos resultados
aeroTable = table( ...
    ARGrid(:), ...
    alphaGrid(:), ...
    CL_plot(:), ...
    CD_plot(:), ...
    CDi_plot(:), ...
    CD0_plot(:), ...
    E_plot(:), ...
    converged_initial(:), ...
    converged(:), ...
    D_recovered(:), ...
    'VariableNames',{ ...
    'AR', ...
    'alpha_deg', ...
    'CL', ...
    'CD', ...
    'CDi', ...
    'CD0', ...
    'E', ...
    'Converged_initial', ...
    'Converged_final', ...
    'D_recovered'});

writetable(aeroTable, ...
    fullfile(resultsDir,'aerodynamic_results_AR.csv'));

fprintf('\nNúmero de casos exportados: %d\n', ...
    height(aeroTable));

%% 25. Exportação do estudo de sensibilidade

[NGrid,ARMeshGrid] = ndgrid( ...
    N_list,AR_list(idxStudy));

sensitivityFullTable = table( ...
    ARMeshGrid(:), ...
    NGrid(:), ...
    CL_N(:), ...
    CDi_N(:), ...
    CD_N(:), ...
    E_N(:), ...
    err_CL(:), ...
    err_CDi(:), ...
    err_E(:), ...
    conv_N(:), ...
    'VariableNames',{ ...
    'AR', ...
    'N', ...
    'CL', ...
    'CDi', ...
    'CD', ...
    'E', ...
    'Error_CL_pct', ...
    'Error_CDi_pct', ...
    'Error_E_pct', ...
    'Converged'});

writetable(sensitivityFullTable, ...
    fullfile(resultsDir,'mesh_sensitivity_AR.csv'));

disp('Estudo de sensibilidade exportado.');

%% 26. Exportação das figuras

figureNames = { ...
    'Polar aerodinâmica', ...
    'Eficiência aerodinâmica', ...
    'Eficiência máxima'};

fileNames = { ...
    'AR_polar', ...
    'AR_efficiency', ...
    'AR_efficiency_max'};
nExported = 0;
for i = 1:numel(figureNames)

    % Localização da figura pelo nome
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
    savefig(fig, ...aaaw
        fullfile(figuresDir,[fileNames{i},'.fig']));
    nExported = nExported + 1;
end
assert(nExported == numel(figureNames), ...
    'Existem figuras por exportar.');
disp('Figuras exportadas com sucesso.');

%% 27. Armazenamento dos resultados MATLAB

save(fullfile(resultsDir,'aspect_ratio_results.mat'), ...
    'AR_list', ...
    'AR_real', ...
    'alpha_list', ...
    'geometryTable', ...
    'convergenceTable', ...
    'efficiencyTable', ...
    'meshTable', ...
    'relaxationTable', ...
    'recoveredTable', ...
    'aeroTable', ...
    'sensitivityFullTable', ...
    'CL','CD','CDi','CD0','E', ...
    'CL_plot','CD_plot','CDi_plot','CD0_plot','E_plot', ...
    'Emax','alpha_Emax', ...
    'converged','converged_initial', ...
    'D_recovered','status_retry', ...
    'N_list','CL_N','CDi_N','CD_N','E_N', ...
    'err_CL','err_CDi','err_E','conv_N', ...
    'cfg');

fprintf('\n====================================\n');
fprintf('ESTUDO DO ALONGAMENTO CONCLUÍDO\n');
fprintf('====================================\n');

fprintf('Casos convergidos: %d/%d\n', ...
    nnz(converged),nAR*nAlpha);

fprintf('Perfil utilizado: %s\n',cfg.af.name);

disp('Todos os resultados foram exportados.');
