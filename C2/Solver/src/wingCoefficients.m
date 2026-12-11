function out = wingCoefficients(res, sec, wing, flight)
% WINGCOEFFICIENTS  Pós-processamento: ações por unidade de envergadura,
% forças e momentos totais e coeficientes da asa (slides, eqs. 5.48-5.50).
%
%   out = wingCoefficients(res, sec, wing, flight)
%
% Por unidade de envergadura, nos pontos de controlo (eq. 5.48):
%   l   = rho V Gamma               sustentação
%   di  = l sin(alpha_i)            resistência induzida
%   d0  = q c cd                    resistência do perfil
%   d   = di + d0                   resistência total (pedida para os ailerons)
%   m   = q c^2 cm - l (x_c4 - x_ref)
%         (o 2.º termo só existe se a linha a c/4 tiver flecha; com
%          x_c4 = x_ref = 0 fica a expressão dos slides, m = q c^2 cm)
%
% Integração (eq. 5.49): regra dos trapézios ACRESCENTANDO AS PONTAS com
% valor nulo, como nos slides.
%
% Coeficientes (eq. 5.50), com cbar = S/b:
%   CL = L/(qS), CDi = Di/(qS), CD0 = D0/(qS), CD = CDi + CD0,
%   CM = M/(q S cbar), E = L/(Di + D0)
% Momento de balanço (enunciado do C2):
%   Cl = -1/(q S b) * int l(y) y dy     (Cl < 0: rola para a esquerda)

V = flight.Vinf; rho = flight.rho;
q = 0.5*rho*V^2;
b = wing.b; S = wing.S;
cbar = S/b;
xref = 0; if isfield(wing, 'xref'), xref = wing.xref; end

l  = rho*V*res.Gamma;
di = l.*sin(res.alphaI);
d0 = q*sec.c.*res.cd;
m  = q*sec.c.^2.*res.cm - l.*(sec.xc4 - xref);

yI = [-b/2; sec.y; b/2];
integ = @(f) trapz(yI, [0; f(:); 0]);

out.y  = sec.y;
out.l  = l;  out.di = di;  out.d0 = d0;  out.d = di + d0;  out.m = m;
out.cl = res.cl;  out.alphaI = res.alphaI;  out.alphaEff = res.alphaEff;

out.L  = integ(l);
out.Di = integ(di);
out.D0 = integ(d0);
out.M  = integ(m);
out.Lroll = -integ(l.*sec.y);

out.CL  = out.L/(q*S);
out.CDi = out.Di/(q*S);
out.CD0 = out.D0/(q*S);
out.CD  = out.CDi + out.CD0;
out.CM  = out.M/(q*S*cbar);
out.Cl  = out.Lroll/(q*S*b);
out.E   = out.L/(out.Di + out.D0);
out.converged = res.converged;
out.status    = res.status;
out.iter      = res.iter;
end
