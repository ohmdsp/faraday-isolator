%ISOLATOR_DEMO  Isolation of a Faraday isolator. Base MATLAB or Octave.
n1 = 1.5;  n2 = 1.51;  gB = 1e-3;  lambda = 1.310;      % microns
fprintf('Rotator length %.0f um, index difference %.2e\n', n1*lambda/(4*gB), gB/n1);

% Isolation against an error in the rotation angle
delta = linspace(-3, 3, 600);
figure;  plot(delta, -10*log10(sind(delta).^2));  grid on;  ylim([0 80])
xlabel('Rotation error (degrees)');  ylabel('Isolation (dB)')

% Leakage for a beam at an angle to the field
th = linspace(0.005, 0.2, 60);  leak = zeros(size(th));
for k = 1:numel(th), leak(k) = isolator_leakage(th(k), n1, n2, gB, lambda); end
dn   = n1^3/2*(1/n1^2 - 1/n2^2);
beta = (n1*dn/gB)^2/4;
fprintf('Leakage = %.1f th^4 (calculated %.1f th^4 at 0.05 rad)\n', beta, ...
    isolator_leakage(0.05, n1, n2, gB, lambda)/0.05^4);
figure;  semilogy(th*180/pi, leak, 'o', th*180/pi, beta*th.^4, '-');  grid on
xlabel('Angle inside the crystal (degrees)');  ylabel('Leakage')
legend('Calculated', '\beta\theta^4', 'Location', 'southeast')

% Path of the polarization on the Poincare sphere
figure;  hold on
for a = [0 0.15]
    [~, S] = isolator_leakage(a, n1, n2, gB, lambda);
    plot3(S(1,:), S(2,:), S(3,:), 'LineWidth', 2)
end
axis equal;  grid on;  view(120, 20);  legend('On axis', '0.15 rad off axis')
xlabel('S_1');  ylabel('S_2');  zlabel('S_3')
