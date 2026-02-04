%% Define calculated Re and Cd
Re1 = 0.1025;  % glycerol
Cd1 = 234.2277;

Re2 = 2.4471; % vaseline
Cd2 = 9.8077;

Re3 = 1.1110; % sae 30
Cd3 = 21.6013;
%% ---- Plot Cd vs Re (log–log) with Stokes & Brown–Lawler ----

figure(4); clf;

% Current experimental data point
loglog(Re1, Cd1, 'ro', 'MarkerFaceColor','r', 'MarkerSize',8); hold on;
loglog(Re2, Cd2, 'ro', 'MarkerFaceColor','g', 'MarkerSize',8); hold on;
loglog(Re3, Cd3, 'ro', 'MarkerFaceColor','y', 'MarkerSize',8); hold on;

% Range of Re for theory curves
Re_theory = logspace(-3, 3, 400);

% --- Stokes formula (valid for Re << 1)
Cd_stokes = 24 ./ Re_theory;

% --- Brown & Lawler (2003) correlation
Cd_BrownLawler = 24 ./ Re_theory .* (1 + 0.15 * Re_theory.^0.687);

% Plot theoretical curves
loglog(Re_theory, Cd_stokes, 'k--', 'LineWidth',2);
loglog(Re_theory, Cd_BrownLawler, 'b-', 'LineWidth',2);

% Formatting
xlabel('Reynolds number, $Re$', 'Interpreter','latex');
ylabel('Drag coefficient, $C_D$', 'Interpreter','latex');
legend('Experimental data (Glycerol)', 'Experimental data (Vaseline)', ...
    'Experimental data (SAE 30 Oil)','Stoke''s formula', ...
    'Brown & Lawler (2003)','Location','best');
grid on;
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
title('Drag coefficient vs Reynolds number (log–log)','Interpreter','latex');


