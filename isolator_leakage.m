function [leak, S] = isolator_leakage(th, n1, n2, gB, lambda)
%ISOLATOR_LEAKAGE  Power that gets back through an ideal 45 degree isolator.
%   leak = isolator_leakage(th, n1, n2, gB, lambda) for a beam at angle th
%   (radians, inside the crystal) from the magnetic field. Polarizers are
%   perfect. S is the path of the Stokes vector [S1; S2; S3] in the crystal.
d   = n1*lambda/(4*gB);                          % thickness for 45 degrees
eta = inv([n1^2 1i*gB 0; -1i*gB n1^2 0; 0 0 n2^2]);
R   = [1 0 0; 0 cos(th) -sin(th); 0 sin(th) cos(th)];
H   = R*eta*R.';  H = (H(1:2,1:2) + H(1:2,1:2)')/2;
[V, D] = eig(H);  n = 1./sqrt(diag(D));          % the two modes and their indices
L   = d/cos(th);                                 % path length in the crystal

f = linspace(0, 1, 101);  S = zeros(3, 101);
for k = 1:101
    J = V*diag(exp(2i*pi*(n - n1)*f(k)*L/lambda))*V'*[1; 0];   % starts along x
    S(:,k) = [abs(J(1))^2 - abs(J(2))^2; 2*real(conj(J(1))*J(2)); 2*imag(conj(J(1))*J(2))];
end
leak = abs([1 -1]*J)^2/2;                        % polarizer crossed with +45 degrees
end
