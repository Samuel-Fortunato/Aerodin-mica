function df = fdDeriv(f, x, scheme)
% FDDERIV  Derivada df/dx por diferenças finitas numa malha não uniforme.
%
%   df = fdDeriv(f, x)            esquema 'slides' (por defeito)
%   df = fdDeriv(f, x, 'fd2')     esquema de 2.ª ordem
%
% 'slides': é o esquema que reproduz os valores do exemplo do C-212 nos
%           slides (alpha_i = 0,642; 0,642; 0,625; 0,585 graus). É o mesmo
%           que a função gradient do MATLAB:
%             nós interiores:  f'_i = (f_{i+1} - f_{i-1}) / (x_{i+1} - x_{i-1})
%             extremos:        diferença lateral de 1.ª ordem
%
% 'fd2':    diferença centrada de 2.ª ordem para malha não uniforme
%             f'_i = -h2/(h1(h1+h2)) f_{i-1} + (h2-h1)/(h1 h2) f_i + h1/(h2(h1+h2)) f_{i+1}
%           (h1 = x_i - x_{i-1}, h2 = x_{i+1} - x_i) e laterais de 2.ª ordem
%           nos extremos. Converge um pouco melhor; é uma opção para o estudo
%           de convergência.
%
% f e x são vetores coluna do mesmo tamanho (pelo menos 3 nós).

if nargin < 3 || isempty(scheme), scheme = 'slides'; end
f = f(:); x = x(:);
n = numel(f);
if n < 3, error('fdDeriv: são precisos pelo menos 3 nós'); end
df = zeros(n,1);

switch lower(scheme)
    case 'slides'
        df(2:end-1) = (f(3:end) - f(1:end-2))./(x(3:end) - x(1:end-2));
        df(1)   = (f(2) - f(1))/(x(2) - x(1));
        df(end) = (f(end) - f(end-1))/(x(end) - x(end-1));

    case 'fd2'
        h1 = x(2:end-1) - x(1:end-2);
        h2 = x(3:end)   - x(2:end-1);
        df(2:end-1) = -h2./(h1.*(h1+h2)).*f(1:end-2) ...
                      + (h2-h1)./(h1.*h2).*f(2:end-1) ...
                      + h1./(h2.*(h1+h2)).*f(3:end);
        a = x(2)-x(1); c = x(3)-x(2);
        df(1) = -(2*a+c)/(a*(a+c))*f(1) + (a+c)/(a*c)*f(2) - a/(c*(a+c))*f(3);
        a = x(end)-x(end-1); c = x(end-1)-x(end-2);
        df(end) = (2*a+c)/(a*(a+c))*f(end) - (a+c)/(a*c)*f(end-1) + a/(c*(a+c))*f(end-2);

    otherwise
        error('fdDeriv: esquema desconhecido "%s"', scheme);
end
end
