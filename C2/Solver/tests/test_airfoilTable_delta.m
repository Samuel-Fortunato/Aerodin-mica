function test_airfoilTable_delta()
% TEST_AIRFOILTABLE_DELTA  Tabelas de delta com gamas de alpha diferentes:
% uma secção com delta = 0 tem de usar só a tabela de delta = 0, mesmo que
% o alpha esteja fora da gama das tabelas deflectidas (antes dava NaN).

a0 = (-10:20).';
t(1) = struct('deltaDeg', -5, 'alphaDeg', a0 + 3, 'cl', 0.1*a0, 'cd', 0*a0 + 0.01, 'cm', 0*a0);
t(2) = struct('deltaDeg',  0, 'alphaDeg', a0,     'cl', 0.1*a0, 'cd', 0*a0 + 0.01, 'cm', 0*a0);
t(3) = struct('deltaDeg',  5, 'alphaDeg', a0 - 3, 'cl', 0.1*a0, 'cd', 0*a0 + 0.01, 'cm', 0*a0);
af = airfoilTable(t);

% alpha = -9.5 graus: dentro da tabela delta = 0, fora da de delta = -5
cl = af.eval(deg2rad([-9.5; -9.5]), deg2rad([0; 5]));
assert(all(isfinite(cl)), 'NaN numa secção cujo delta tem tabela válida');
assert(abs(cl(1) - (-0.95)) < 1e-12, 'delta = 0 não usou a tabela de delta = 0');

% interpolação entre tabelas (delta = 2,5 graus a meio de 0 e 5)
cl = af.eval(deg2rad(4), deg2rad(2.5));
assert(abs(cl - 0.5*(0.4 + 0.7)) < 1e-12, 'interpolação em delta errada');

% delta fora da gama -> NaN
cl = af.eval(deg2rad(4), deg2rad(6));
assert(isnan(cl), 'delta fora da gama devia dar NaN');
end
