function r = resolver_paineis_C1(filename,N_deseado,AoA_graus,V_inf_modul)
[xs,zs,xe,ze,xc,zc,nx,nz,tx,tz,dS] = panelizationRoncz(filename,N_deseado,false);
N=numel(dS);
A=zeros(N+1,N+1);
% Guardar influencias unitarias para evitar recalcular VorticeDist no Cp
Us=zeros(N,N); Ws=zeros(N,N); Ue=zeros(N,N); We=zeros(N,N);
for i=1:N
	for j=1:N
		[us,ws,~,~]=VorticeDist(1,0,xc(i),zc(i),xs(j),zs(j),xe(j),ze(j));
		[~,~,ue,we]=VorticeDist(0,1,xc(i),zc(i),xs(j),zs(j),xe(j),ze(j));
		Us(i,j)=us; Ws(i,j)=ws; Ue(i,j)=ue; We(i,j)=we;
		A(i,j)=A(i,j)+us*nx(i)+ws*nz(i);
		A(i,j+1)=A(i,j+1)+ue*nx(i)+we*nz(i);
	end
end
A(N+1,1)=1; A(N+1,N+1)=1;
alpha=deg2rad(AoA_graus);
[u_inf,w_inf]=EsUniforme(V_inf_modul,alpha);
b=[-(u_inf*nx+w_inf*nz);0];
gamma=A\b;
Ut=u_inf+Us*gamma(1:N)+Ue*gamma(2:N+1);
Wt=w_inf+Ws*gamma(1:N)+We*gamma(2:N+1);
Vt=Ut.*tx+Wt.*tz;
Vn=Ut.*nx+Wt.*nz;
Cp=1-(Vt/V_inf_modul).^2;
Cx=-sum(Cp.*nx.*dS); Cz=-sum(Cp.*nz.*dS);
r.CL=-Cx*sin(alpha)+Cz*cos(alpha);
r.CD_pressure=Cx*cos(alpha)+Cz*sin(alpha);
r.erro_normal=max(abs(Vn))/V_inf_modul;
r.residuo=max(abs(A*gamma-b));
r.gamma=gamma; r.Cp=Cp; r.Vt=Vt; r.Cp_min=min(Cp);
[~,im]=min(Cp); r.x_Cp_min=xc(im);
%---------------------

%% Localizacao do ponto de estagnacao

% Identificar mudancas de sinal da velocidade tangencial
idx = find(Vt(1:end-1).*Vt(2:end) < 0);

% Inicializar coordenadas
r.x_est = NaN;
r.z_est = NaN;

% Procurar a mudanca de sinal mais proxima do bordo de ataque
if ~isempty(idx)

	% Coordenadas interpoladas para cada mudanca de sinal
	x_candidatos = zeros(length(idx),1);
	z_candidatos = zeros(length(idx),1);

	for k = 1:length(idx)

		i = idx(k);

		% Fator de interpolacao linear
		lambda = -Vt(i)/(Vt(i+1)-Vt(i));

		% Coordenadas do ponto onde Vt = 0
		x_candidatos(k) = xc(i) + ...
			lambda*(xc(i+1)-xc(i));

		z_candidatos(k) = zc(i) + ...
			lambda*(zc(i+1)-zc(i));

	end

	% Selecionar candidato mais proximo do bordo de ataque
	[~,imin] = min(x_candidatos);

	r.x_est = x_candidatos(imin);
	r.z_est = z_candidatos(imin);
	fprintf('AoA = %.1f deg: %d mudancas de sinal de Vt\n', ...
		AoA_graus, numel(idx));
end
%------------------
r.x_start=xs; r.z_start=zs; r.x_end=xe; r.z_end=ze;
end
