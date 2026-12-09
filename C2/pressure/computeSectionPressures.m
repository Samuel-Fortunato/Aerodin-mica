function pressures = computeSectionPressures(sections, N, V_inf)
% sections: tabela com y_m, chord_m, x_le_m, alpha_eff_deg, profile_file.
% profile_file: caminho relativo à raiz do repositório.
% N: número par de painéis; V_inf: velocidade de referência.
% Os ângulos efetivos devem vir de uma solução convergida.

repo = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(repo,'C1','panel-method'));
blocks = cell(height(sections),1);

for k = 1:height(sections)
    profile = fullfile(repo,string(sections.profile_file(k)));
    r = resolver_paineis_C1(profile,N,sections.alpha_eff_deg(k),V_inf);
    n = numel(r.Cp);
    x_c = (r.x_start(:)+r.x_end(:))/2;
    z_c = (r.z_start(:)+r.z_end(:))/2;
    surface = [repmat("upper",n/2,1); repmat("lower",n/2,1)];
    x_m = sections.x_le_m(k)+sections.chord_m(k)*x_c;
    blocks{k} = table(repmat(sections.y_m(k),n,1), ...
        repmat(sections.alpha_eff_deg(k),n,1), (1:n)', ...
        surface,x_c,z_c,x_m,r.Cp(:), ...
        'VariableNames',{'y_m','alpha_eff_deg','panel_index','surface', ...
        'x_c','z_c','x_m','cp'});
end

pressures = vertcat(blocks{:});
end
