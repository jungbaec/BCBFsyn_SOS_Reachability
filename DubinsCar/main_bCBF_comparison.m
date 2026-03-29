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
params.T = 2;               % Backup finite horizon  
params.T1 = 2;              % BRS finite horizon (T = T1)
params.dt = 0.01;
params.N_discretize = 60;
params.alpha = @(r) 15*r;
params.alpha_b = @(r) 10*r;
params.ode_opts = odeset('RelTol',1e-6,'AbsTol',1e-6);

% SOS parameters
params.N_iter = 10;
params.deg_V = 6;
params.deg_k = 2;
params.deg_s = 2;

% Backup set: h_b(x) = c - x'x >= 0
% c < 1.0 guarantees backup set inside safe set
c = 0.4^2;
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
% 
% %% Compute BRS using SOS (Algorithm 1)
% fprintf('Computing BRS via SOS optimization...\n');
% 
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

%% Compute 3D grids
fprintf('Computing 3D grids...\n');

N_3d = 100;  
ax_range = linspace(-2.5, 2.5, N_3d);
[X1, X2, X3] = meshgrid(ax_range, ax_range, ax_range);

% C_I (original)
fprintf('Computing C_I (original)...\n');
CI_orig = compute_CI(X1, X2, X3, k_b, params);

% C_I^e (extended)
fprintf('Computing C_I^e (extended)...\n');
CI_BRS = compute_ext_CI(X1, X2, X3, k_b, k_BRS, params);

% V_BRS on 3D grid
fprintf('Computing V_BRS on 3D grid...\n');
V_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        for k = 1:size(X1,3)
            V_vals(i,j,k) = V_BRS([X1(i,j,k); X2(i,j,k); X3(i,j,k)]);
        end
    end
end

%% Obstacle and C_B spheres
[obs_sx, obs_sy, obs_sz] = sphere(30);
obs_sx = 0.5*obs_sx + 1.5;
obs_sy = 0.5*obs_sy;
obs_sz = 0.5*obs_sz;

cb_r = sqrt(c);
[cb_sx, cb_sy, cb_sz] = sphere(30);
cb_sx = cb_r*cb_sx;
cb_sy = cb_r*cb_sy;
cb_sz = cb_r*cb_sz;

%% Figure 1: 3D comparison
fprintf('Plotting 3D comparison...\n');

figure(1);

% ---- Left: Original k_b ----
subplot(1,2,1); hold on;

Obs_s = surf(obs_sx, obs_sy, obs_sz, 'FaceColor','r', 'FaceAlpha',0.2, 'EdgeColor','none');
Cb_s = surf(cb_sx, cb_sy, cb_sz, 'FaceColor','b', 'FaceAlpha',0.2, 'EdgeColor','none');
Ci_p = patch(isosurface(X1, X2, X3, smooth3(CI_orig), 0.5));
set(Ci_p, 'FaceColor','k', 'FaceAlpha',0.15, 'EdgeColor','none');
Traj_p = plot3(x_orig(:,1), x_orig(:,2), x_orig(:,3), 'm', 'LineWidth', 1.5);
plot3(x0(1), x0(2), x0(3), 'mo', 'MarkerFaceColor','m', 'MarkerSize',5);

xlabel('$x_1$', 'Interpreter','latex', 'FontSize',10);
ylabel('$x_2$', 'Interpreter','latex', 'FontSize',10);
zlabel('$x_3$', 'Interpreter','latex', 'FontSize',10);
legend([Obs_s, Cb_s, Ci_p, Traj_p], ...
    {'Obstacle','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
    'Interpreter','latex','Location','best','FontSize',9);
xlim([-2.5,2.5]); ylim([-2.5,2.5]); zlim([-2.5,2.5]);
grid on; axis equal; view(3); lighting gouraud; camlight;

% ---- Right: Extended k_e (BRS-based) ----
subplot(1,2,2); hold on;

Obs_s2 = surf(obs_sx, obs_sy, obs_sz, 'FaceColor','r', 'FaceAlpha',0.2, 'EdgeColor','none');
Cb_s2 = surf(cb_sx, cb_sy, cb_sz, 'FaceColor','b', 'FaceAlpha',0.2, 'EdgeColor','none');
BRS_p = patch(isosurface(X1, X2, X3, V_vals, gam));
set(BRS_p, 'FaceColor',[0,0.5,0], 'FaceAlpha',0.25, 'EdgeColor','none');
Ci_p2 = patch(isosurface(X1, X2, X3, smooth3(CI_BRS), 0.5));
set(Ci_p2, 'FaceColor','k', 'FaceAlpha',0.15, 'EdgeColor','none');
Traj_p2 = plot3(x_BRS(:,1), x_BRS(:,2), x_BRS(:,3), 'm', 'LineWidth', 1.5);
plot3(x0(1), x0(2), x0(3), 'mo', 'MarkerFaceColor','m', 'MarkerSize',5);

xlabel('$x_1$', 'Interpreter','latex', 'FontSize',10);
ylabel('$x_2$', 'Interpreter','latex', 'FontSize',10);
zlabel('$x_3$', 'Interpreter','latex', 'FontSize',10);
legend([Obs_s2, Cb_s2, BRS_p, Ci_p2, Traj_p2], ...
    {'Obstacle','$\mathcal{C}_B$','$\Omega^V_{0,\gamma}$','$\mathcal{C}_I^e$','Trajectory'}, ...
    'Interpreter','latex','Location','best','FontSize',9);
xlim([-2.5,2.5]); ylim([-2.5,2.5]); zlim([-2.5,2.5]);
grid on; axis equal; view(3); lighting gouraud; camlight;

% sgtitle({'The bCBF-QP: Dubin''s Car 3D Comparison', ...
%          'Use original $k_b$ \hspace{4cm} Use BRS-based $k_e$'}, ...
%          'Interpreter','latex', 'FontSize', 12);
exportgraphics(gcf, 'DubinsCar_3D.pdf');

%% Figure 2: Control input comparison
fprintf('Plotting control inputs...\n');
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig(:,1), 'b-',  'LineWidth', 1.5);
plot(t_orig(1:end-1), u_orig(:,2), 'b--', 'LineWidth', 1.5);
plot(t_BRS(1:end-1),  u_BRS(:,1),  'r-',  'LineWidth', 1.5);
plot(t_BRS(1:end-1),  u_BRS(:,2),  'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter','latex', 'FontSize',10);
ylabel('$u$', 'Interpreter','latex', 'FontSize',10);
% title('Control Input Comparison', 'FontSize', 12);
legend('Orig $u_1$','Orig $u_2$','Ext $u_1$','Ext $u_2$', ...
       'Interpreter','latex', 'Location','best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf, 'DubinsCar_control.pdf');
