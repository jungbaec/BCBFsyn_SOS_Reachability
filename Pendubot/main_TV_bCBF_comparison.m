%% bCBF-QP Comparison: Original vs BRS-based (Time-Varying)
%
% Compares two bCBF-QP approaches for pendubot:
% 1. Original: LQR-Lyapunov backup set, saturated LQR backup controller
% 2. BRS-TV:   C_B = Omega^V_{0,gamma}, k_b = k(tau,x) (time-varying)
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS-TV\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 2;               % Backup finite horizon  
params.T1 = 4;              % BRS finite horizon 
params.dt = 0.01;           % Simulation timestep
params.N_discretize = 40;   % bCBF constraint discretization
params.alpha = @(r) 5*r;    % Class K_inf function for h              
params.alpha_b = @(r) 3*r;  % Class K_inf function for h_b
params.ode_opts = odeset('RelTol',1e-6,'AbsTol',1e-8);

% Safe set (box)
params.x1_b = 0.6;
params.x2_b = 3;
params.x3_b = 0.6;
params.x4_b = 3;

% SOS parameters (for BRS computation)
params.N_iter = 5;
params.deg_V = 4; 
params.deg_k = 1;
params.deg_s = 2;

%% System: Pendubot, Original backup set and controllers
% Linearization at origin
A = [0       1       0       0;
     66.523  0      -24.511  0;
     0       0       0       1;
    -68.642  0      103.978  0];
B = [0; 44.252; 0; -83.912];

% LQR design
K = lqr(A, B, eye(4), 1);
Acl = A - B*K;

% CTLE: Acl'*P + P*Acl = -Q
P = lyap(Acl', eye(4));

% Maximum c to satisfy Cb is subset of {x: u_min <= -Kx <= u_max}
Pinv = inv(P);
bds = [params.x1_b; params.x2_b; params.x3_b; params.x4_b];
c_sat = 1 / (K *Pinv*K'); % u_max = 1

% Maximum c to satisfy Cb is subset of Cs
c_safe = zeros(4,1);
for i = 1:4
    e = zeros(4,1); e(i) = 1;
    c_safe(i) = bds(i)^2 / (e'*Pinv*e);
end

c = 0.001;
params.P = P;
params.c = c;

h_b_orig = @(x) c - x(:)'*P*x(:);
k_b_orig = @(x) max(params.u_min, min(params.u_max, -K*x(:)));

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');
fprintf('(Target set = original backup set)\n\n');

[V_BRS, k_BRS, gam_BRS] = compute_BRS_SOS(params);

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam_BRS);

fprintf('V_BRS\n');
sdisplay(V_BRS);
fprintf('k_BRS\n');
sdisplay(k_BRS);

save("BRS_SOS_result.mat", "V_BRS", "k_BRS", "gam_BRS");
load("BRS_SOS_result.mat");

h_b_BRS = @(x) gam_BRS - evaluate_V(x(:), V_BRS);
k_b_BRS = @(tau, x) evaluate_TV_k(tau, x(:), k_BRS);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

k_p = @(x) 1;
T_sim = 10;
t_span = 0:params.dt:T_sim;
x0 = [-0.35; 0.5; 0.35; -0.5];

fprintf('Simulating with original backup set...\n');
[t_orig,x_orig,u_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b_orig, h_b_orig, params);

fprintf('Simulating with BRS-TV backup set...\n');
[t_BRS,x_BRS,u_BRS] = simulate_TV_bCBF_QP(x0, t_span, k_p, k_b_BRS, h_b_BRS, params);

%% Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets C_I...\n');

x1b = params.x1_b;  x2b = params.x2_b;
x3b = params.x3_b;  x4b = params.x4_b;

% x1-x3 grids (x2=0, x4=0)
x1_grid = linspace(-x1b*1.2, x1b*1.2, 200);
x3_grid = linspace(-x3b*1.2, x3b*1.2, 200);
[X1, X3] = meshgrid(x1_grid, x3_grid);

CI_orig_13 = compute_CI_13(X1, X3, k_b_orig, h_b_orig, params);
CI_BRS_13  = compute_TV_CI_13(X1, X3, k_b_BRS, h_b_BRS, params);

% x2-x4 grids (x1=0, x3=0) 
x2_grid = linspace(-x2b*1.2, x2b*1.2, 400);
x4_grid = linspace(-x4b*1.2, x4b*1.2, 400);
[X2, X4] = meshgrid(x2_grid, x4_grid);

CI_orig_24 = compute_CI_24(X2, X4, k_b_orig, h_b_orig, params);
CI_BRS_24  = compute_TV_CI_24(X2, X4, k_b_BRS, h_b_BRS, params);
%% Visualization
fprintf('Plotting...\n');

%% Figure 1: x1-x3 slice (x2=0, x4=0)
figure(1);

% Original
subplot(1,2,1); hold on;
Cs_orig = fill([-x1b,x1b,x1b,-x1b], [-x3b,-x3b,x3b,x3b], [0.9,1,0.9], 'EdgeColor','none');

h_b_orig_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for jj = 1:size(X1,2)
        h_b_orig_vals(i,jj) = h_b_orig([X1(i,jj); 0; X3(i,jj); 0]);
    end
end
[~, Cb_orig] = contour(X1, X3, h_b_orig_vals, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X1, X3, CI_orig_13, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_orig = plot(x_orig(:,1), x_orig(:,3), 'r-', 'LineWidth', 1.5);
plot(x0(1), x0(3), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex'); ylabel('$x_3$', 'Interpreter', 'latex');
title('Original: LQR backup', 'FontSize', 8);
legend([Cs_orig, Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_S$','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','best','FontSize',9);
xlim([-x1b*1.2, x1b*1.2]); ylim([-x3b*1.2, x3b*1.2]); grid on; axis equal;

% BRS-TV
subplot(1,2,2); hold on;
Cs_BRS = fill([-x1b,x1b,x1b,-x1b], [-x3b,-x3b,x3b,x3b], [0.9,1,0.9], 'EdgeColor','none');

h_b_BRS_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for jj = 1:size(X1,2)
        h_b_BRS_vals(i,jj) = h_b_BRS([X1(i,jj); 0; X3(i,jj); 0]);
    end
end
[~, Cb_BRS] = contour(X1, X3, h_b_BRS_vals, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X3, CI_BRS_13, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,3), 'r-', 'LineWidth', 1.5);
plot(x0(1), x0(3), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex'); ylabel('$x_3$', 'Interpreter', 'latex');
title('BRS: $\mathcal{C}_B = \Omega^V_{0,\gamma}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_S$','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','best','FontSize',9);
xlim([-x1b*1.2, x1b*1.2]); ylim([-x3b*1.2, x3b*1.2]); grid on; axis equal;

sgtitle('bCBF-QP Comparison ($x_1$-$x_3$ slice, $x_2{=}0, x_4{=}0$)', ...
    'Interpreter','latex','FontSize',12);
exportgraphics(gcf,'Original v.s. BRS-TV x1x3.pdf')

%% Figure 2: x2-x4 slice (x1=0, x3=0)
figure(2);

% Original
subplot(1,2,1); hold on;
Cs_orig = fill([-x2b,x2b,x2b,-x2b], [-x4b,-x4b,x4b,x4b], [0.9,1,0.9], 'EdgeColor','none');

h_b_orig_vals_24 = zeros(size(X2));
for i = 1:size(X2,1)
    for jj = 1:size(X2,2)
        h_b_orig_vals_24(i,jj) = h_b_orig([0; X2(i,jj); 0; X4(i,jj)]);
    end
end
[~, Cb_orig] = contour(X2, X4, h_b_orig_vals_24, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X2, X4, CI_orig_24, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_orig = plot(x_orig(:,2), x_orig(:,4), 'r-', 'LineWidth', 1.5);
plot(x0(2), x0(4), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_2$', 'Interpreter', 'latex'); ylabel('$x_4$', 'Interpreter', 'latex');
title('Original: LQR backup', 'FontSize', 8);
legend([Cs_orig, Cb_orig, Ci_orig, Traj_orig], ...
       {'$\mathcal{C}_S$','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','best','FontSize',9);
xlim([-x2b*1.2, x2b*1.2]); ylim([-x4b*1.2, x4b*1.2]); grid on; axis equal;

% BRS-TV
subplot(1,2,2); hold on;
Cs_BRS = fill([-x2b,x2b,x2b,-x2b], [-x4b,-x4b,x4b,x4b], [0.9,1,0.9], 'EdgeColor','none');

h_b_BRS_vals_24 = zeros(size(X2));
for i = 1:size(X2,1)
    for jj = 1:size(X2,2)
        h_b_BRS_vals_24(i,jj) = h_b_BRS([0; X2(i,jj); 0; X4(i,jj)]);
    end
end
[~, Cb_BRS] = contour(X2, X4, h_b_BRS_vals_24, [0,0], 'b-', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X2, X4, CI_BRS_24, [0.5,0.5], 'k--', 'LineWidth', 1.5);
Traj_BRS = plot(x_BRS(:,2), x_BRS(:,4), 'r-', 'LineWidth', 1.5);
plot(x0(2), x0(4), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_2$', 'Interpreter', 'latex'); ylabel('$x_4$', 'Interpreter', 'latex');
title('BRS: $\mathcal{C}_B = \Omega^V_{0,\gamma}$', 'Interpreter', 'latex', 'FontSize', 8);
legend([Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS], ...
       {'$\mathcal{C}_S$','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory'}, ...
       'Interpreter','latex','Location','best','FontSize',9);
xlim([-x2b*1.2, x2b*1.2]); ylim([-x4b*1.2, x4b*1.2]); grid on; axis equal;

sgtitle('bCBF-QP Comparison ($x_2$-$x_4$ slice, $x_1{=}0, x_3{=}0$)', ...
    'Interpreter','latex','FontSize',12);
exportgraphics(gcf,'Original v.s. BRS-TV x2x4.pdf')

%% Figure 3: Control input comparison
figure(3);
hold on;
plot(t_orig(1:end-1), u_orig, 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS, 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1);
yline(params.u_max, 'k:', 'LineWidth', 1);
xlabel('Time (s)', 'Interpreter', 'latex', 'FontSize', 10);
ylabel('$u$', 'Interpreter', 'latex', 'FontSize', 10);
title('Control Input Comparison', 'FontSize', 12);
legend('Original', 'BRS', '$u_{min}$, $u_{max}$', 'Interpreter', 'latex', 'Location', 'best');
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); grid on;
exportgraphics(gcf,'Control input comparison TV.pdf')
