%FARADAY_SYMBOLIC  Indices and polarization states of a Faraday rotator.
%   Symbolic Math Toolbox version of the Mathematica appendix in
%   D. H. McIntyre, "Faraday Optical Isolators" (2001).
%
%   For propagation direction s, the wave equation is an eigenvalue problem:
%       -[s][s] eta D = (1/n^2) D,   eta = inverse of the relative dielectric tensor
%   and [s] is the matrix that performs the cross product with s.
%
%   Sign convention: fields vary as exp(i(kz - wt)), and x + iy is sigma+.
%   The signs in eps are chosen so that n(sigma+)^2 = e1 - gB.

syms e1 e2 gB th real
assume(e1 > gB & gB > 0 & e2 > 0)
crossm = @(s) [0 -s(3) s(2); s(3) 0 -s(1); -s(2) s(1) 0];
wave   = @(s, eta) simplify(-crossm(s)*crossm(s)*eta);

eps_r = [e1 1i*gB 0; -1i*gB e1 0; 0 0 e2];      % field B along z
eta   = simplify(inv(eps_r));

disp('1. Along the field: circular states, eigenvalues 1/n^2')
[V, D] = eig(wave([0 0 1], eta));  show_modes(V, D)
splus = [1; 1i; 0];  sminus = [1; -1i; 0];
M = wave([0 0 1], eta);
assert(all(isAlways(M*splus  == splus /(e1 - gB))))
assert(all(isAlways(M*sminus == sminus/(e1 + gB))))
disp('   Checked: n(sigma+)^2 = e1 - gB,  n(sigma-)^2 = e1 + gB')

disp('2. Across the field: linear states (Cotton-Mouton effect)')
[V, D] = eig(wave([0 1 0], eta));  show_modes(V, D)

disp('3. At angle th to the field, to first order in gB, with e2 = e1')
eta1 = [1/e1 -1i*gB/e1^2 0; 1i*gB/e1^2 1/e1 0; 0 0 1/e1];
R    = [1 0 0; 0 cos(th) -sin(th); 0 sin(th) cos(th)];   % puts new z along the beam
H1   = simplify(R*eta1*R.');  H1 = H1(1:2,1:2)
assert(all(isAlways(H1*splus(1:2) == splus(1:2)*(e1 + gB*cos(th))/e1^2)))
disp('   Checked: still circular, with B replaced by B*cos(th)')

disp('4. At angle th, exact: elliptical states')
H = simplify(R*eta*R.');  H = H(1:2,1:2)

disp('5. Leakage for a small angle (see README)')
syms n1 n2 lambda positive
d    = n1*lambda/(4*gB);                         % length for 45 degrees
dn   = n1^3/2*(1/n1^2 - 1/n2^2);                 % birefringence is dn*th^2
beta = simplify((2*pi/lambda*dn*d/(pi/2))^2/4)   % leakage = beta*th^4
fprintf('   beta = %.1f for n1 = 1.50, n2 = 1.51, gB = 0.001\n', ...
    double(subs(beta, {n1, n2, gB}, {1.5, 1.51, 1e-3})))

function show_modes(V, D)
for k = 1:3
    if isAlways(D(k,k) == 0, 'Unknown', 'false'), continue; end
    fprintf('   1/n^2 = %-24s D = [%s]\n', char(simplify(D(k,k))), ...
        strjoin(arrayfun(@char, simplify(V(:,k)).', 'UniformOutput', false), ', '));
end
end
