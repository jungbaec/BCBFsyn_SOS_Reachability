%% bCBF-QP Comparison: Original vs BRS-based (Time-Varying)
%  Dubin's Car with Obstacle (Yin et al. 2021 Sec 5.1.1)
%
% System: x1_dot = u1, x2_dot = u2, x3_dot = x2*u1 - x1*u2
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup: k_b = sat(-x(1), -x(2)), h_b = c - x'x >= 0
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP: Dubin''s Car with Obstacle\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 4;               % Backup finite horizon  
params.T1 = 4;              % BRS finite horizon (T = T1)
params.dt = 0.01;
params.N_discretize = 40;
params.alpha = @(r) 5*r;
params.alpha_b = @(r) 3*r;
params.ode_opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% SOS parameters
params.N_iter = 20;
params.deg_V = 6;
params.deg_k = 2;
params.deg_s = 2;

% Backup set: h_b(x) = c - x'x >= 0
% c < 1.0 guarantees backup set inside safe set
c = 0.2^2;
params.c = c;

% Backup controller and set, k_b(x) = sat(-x(1), -x(2)) is backup controller
% for the set h_b(x) = c - x'*x >= 0
k_b = @(x) [max(params.u_min, min(params.u_max, -x(1))); max(params.u_min, min(params.u_max, -x(2)))];

%% Relaxed solve to search high-degree V^0
fprintf('Relaxed solve to search high-degree V0...\n');
% [V0, ~, ~, gam0] = compute_BRS_SOS_search_V0(params);
% 
% fprintf('Search V0 complete.\n');
% fprintf('gamma = %.4f\n\n', gam0);
% 
% display(V0);
% params.V0 = V0 - gam0;

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');

% [V, k1, k2, gam] = compute_BRS_SOS(params);
% 
% fprintf('BRS computation complete.\n');
% fprintf('gamma = %.4f\n\n', gam);
% 
% display(V);
% display(k1);
% display(k2);
% 
% save('BRS_SOS_result.mat', 'V', 'k1', 'k2', 'gam');
load('BRS_SOS_result.mat');

V_BRS = build_V_evaluator(V);
k_BRS = build_TV_k_evaluator(k1, k2, params.u_min, params.u_max);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories...\n');

k_p = @(x) [0.5; -0.3]; 
T_sim = 10;
t_span = 0:params.dt:T_sim;
x0 = [-0.8; 1.4; 0.3];

% Simulate with original backup controller
fprintf('Simulating with original backup controller...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b, params);

% Simulate with BRS-based extended backup controller
fprintf('Simulating with BRS-based extended backup controller...\n');
[t_BRS,x_BRS,u_BRS] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_b, k_BRS, params);

%% Define slices
% Each slice: build_x(a,b) -> [x1;x2;x3], axis labels, title, obstacle info
slices = struct();

slices(1).build_x   = @(a,b) [a; b; 0];
slices(1).xlabel     = '$x_1$';
slices(1).ylabel     = '$x_2$';
slices(1).title_str  = '$x_1$-$x_2$ slice ($x_3{=}0$)';
slices(1).traj_idx   = [1, 2];    % columns of x_orig/x_BRS to plot
slices(1).has_obs    = true;
slices(1).obs_center = [1.5, 0];  % obstacle center projected onto this slice
slices(1).pdf_name   = 'DubinsCar_x1x2.pdf';

slices(2).build_x   = @(a,b) [a; 0; b];
slices(2).xlabel     = '$x_1$';
slices(2).ylabel     = '$x_3$';
slices(2).title_str  = '$x_1$-$x_3$ slice ($x_2{=}0$)';
slices(2).traj_idx   = [1, 3];
slices(2).has_obs    = true;
slices(2).obs_center = [1.5, 0];
slices(2).pdf_name   = 'DubinsCar_x1x3.pdf';

slices(3).build_x   = @(a,b) [0; a; b];
slices(3).xlabel     = '$x_2$';
slices(3).ylabel     = '$x_3$';
slices(3).title_str  = '$x_2$-$x_3$ slice ($x_1{=}0$)';
slices(3).traj_idx   = [2, 3];
slices(3).has_obs    = false;      % obstacle at x1=1.5, not visible in x1=0 slice
slices(3).obs_center = [];
slices(3).pdf_name   = 'DubinsCar_x2x3.pdf';

%% Common geometry
N_grid = 100;
ax_range = linspace(-2.5, 2.5, N_grid);
[GA, GB] = meshgrid(ax_range, ax_range);

theta_circ = linspace(0, 2*pi, 200);
obs_r = 0.5;
cb_r = sqrt(c);

%% Generate figures for each slice
for s = 1:3
    sl = slices(s);
    fprintf('Processing %s ...\n', sl.pdf_name);

    % Compute CI on this slice
    fprintf('Computing C_I (original)...\n');
    CI_orig = compute_CI_slice(GA, GB, sl.build_x, k_b, params);
    fprintf('Computing C_I^e (extended)...\n');
    CI_BRS = compute_ext_CI_slice(GA, GB, sl.build_x, k_b, k_BRS, params);

    % Compute V_BRS on grid
    V_vals = zeros(size(GA));
    for ii = 1:size(GA,1)
        for jj = 1:size(GA,2)
            pt = sl.build_x(GA(ii,jj), GB(ii,jj));
            V_vals(ii,jj) = V_BRS(pt);
        end
    end

    % Obstacle boundary (if visible in this slice)
    if sl.has_obs
        obs_a = sl.obs_center(1) + obs_r*cos(theta_circ);
        obs_b = sl.obs_center(2) + obs_r*sin(theta_circ);
    end

    % Backup set boundary (always a circle at origin with radius sqrt(c))
    cb_a = cb_r*cos(theta_circ);
    cb_b = cb_r*sin(theta_circ);

    % Trajectory projected onto this slice
    traj_orig_a = x_orig(:, sl.traj_idx(1));
    traj_orig_b = x_orig(:, sl.traj_idx(2));
    traj_BRS_a  = x_BRS(:, sl.traj_idx(1));
    traj_BRS_b  = x_BRS(:, sl.traj_idx(2));

    % x0 projected
    x0_a = x0(sl.traj_idx(1));
    x0_b = x0(sl.traj_idx(2));

    figure(s);

    % Original backup controller
    subplot(1,2,1); hold on;

    if sl.has_obs
        Obs_fill = fill(obs_a, obs_b, [1,0.9,0.9], 'EdgeColor','r', 'LineWidth',1.5);
    end
    Cb_p = plot(cb_a, cb_b, 'b-', 'LineWidth', 1.5);
    [~, Ci_p] = contour(GA, GB, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
    Traj_p = plot(traj_orig_a, traj_orig_b, 'Color',[0,0.6,0], 'LineWidth', 1.5);
    plot(x0_a, x0_b, 'o', 'Color',[0,0.6,0], 'MarkerFaceColor',[0,0.6,0], 'MarkerSize',5);

    xlabel(sl.xlabel, 'Interpreter','latex', 'FontSize',10);
    ylabel(sl.ylabel, 'Interpreter','latex', 'FontSize',10);
    title('Use original $k_b$', 'Interpreter','latex', 'FontSize',10);

    if sl.has_obs
        legend([Obs_fill, Cb_p, Ci_p, Traj_p], ...
            {'Obstacle','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
            'Interpreter','latex','Location','southwest','FontSize',9);
    else
        legend([Cb_p, Ci_p, Traj_p], ...
            {'$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
            'Interpreter','latex','Location','southwest','FontSize',9);
    end
    xlim([-2.5,2.5]); ylim([-2.5,2.5]); grid on; axis equal;

    % BRS-based extended backup controller
    subplot(1,2,2); hold on;

    if sl.has_obs
        Obs_fill2 = fill(obs_a, obs_b, [1,0.9,0.9], 'EdgeColor','r', 'LineWidth',1.5);
    end
    Cb_p2 = plot(cb_a, cb_b, 'b-', 'LineWidth', 1.5);
    [~, BRS_p] = contour(GA, GB, V_vals, [gam,gam], 'Color',[0,0.5,0], 'LineWidth', 1.5);
    [~, Ci_p2] = contour(GA, GB, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 1.5);
    Traj_p2 = plot(traj_BRS_a, traj_BRS_b, 'Color',[0,0.6,0], 'LineWidth', 1.5);
    plot(x0_a, x0_b, 'o', 'Color',[0,0.6,0], 'MarkerFaceColor',[0,0.6,0], 'MarkerSize',5);

    xlabel(sl.xlabel, 'Interpreter','latex', 'FontSize',10);
    ylabel(sl.ylabel, 'Interpreter','latex', 'FontSize',10);
    title('Use BRS-based $k_e$', 'Interpreter','latex', 'FontSize',10);

    if sl.has_obs
        legend([Obs_fill2, Cb_p2, BRS_p, Ci_p2, Traj_p2], ...
            {'Obstacle','$\mathcal{C}_B$','$\Omega^V_{0,\gamma}$','$\mathcal{C}_I^e$','Trajectory'}, ...
            'Interpreter','latex','Location','southwest','FontSize',9);
    else
        legend([Cb_p2, BRS_p, Ci_p2, Traj_p2], ...
            {'$\mathcal{C}_B$','$\Omega^V_{0,\gamma}$','$\mathcal{C}_I^e$','Trajectory'}, ...
            'Interpreter','latex','Location','southwest','FontSize',9);
    end
    xlim([-2.5,2.5]); ylim([-2.5,2.5]); grid on; axis equal;

    sgtitle(sl.title_str, 'Interpreter','latex', 'FontSize',12);
    exportgraphics(gcf, sl.pdf_name);
end

% Control input comparison
fprintf('Plotting control inputs...\n');
figure(4);
hold on;
plot(t_orig(1:end-1), u_orig(:,1), 'b-',  'LineWidth', 1.5);
plot(t_orig(1:end-1), u_orig(:,2), 'b--', 'LineWidth', 1.5);
plot(t_BRS(1:end-1),  u_BRS(:,1),  'r-',  'LineWidth', 1.5);
plot(t_BRS(1:end-1),  u_BRS(:,2),  'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter','latex', 'FontSize',10);
ylabel('$u$', 'Interpreter','latex', 'FontSize',10);
title('Control Input Comparison', 'FontSize', 12);
legend('Orig $u_1$','Orig $u_2$','Ext $u_1$','Ext $u_2$', ...
       'Interpreter','latex', 'Location','best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf, 'DubinsCar_control.pdf');
