%% bCBF-QP Comparison: Original vs BRS-based 
%
% Compares two bCBF-QP approaches for double integrator:
% 1. Original: C_B = {x : -x1 - 2 - 0.5*(x2 + 1)^2 >= 0}, k_b = -1
% 2. BRS:      backup set Omega^V_{0,gamma}, k_e(x) = sat_U(k(x))
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 2;                    % Backup finite horizon  
params.T1 = 2;                   % BRS finite horizon (T = T1)
params.dt = 0.01;                % Simulation timestep
params.N_discretize = 30;        % bCBF constraint discretization
params.alpha = @(r) 15*r + r^3;  % Class K_inf function for h
params.alpha_b = @(r) 10*r;      % Class K_inf function for h_b

params.N_iter = 40;
params.deg_V = 6;
params.deg_k = 2;
params.deg_s = 2;

%% System: Double Integrator, Original backup set and controllers
h_b = @(x) -x(1) - 2 - 0.5*(x(2) + 1)^2;
k_b = @(x) -1;

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');

t_sos_start = tic;
[V, k, gam, sos_stats] = compute_BRS_SOS(params);
sos_stats.time = toc(t_sos_start);   % total offline computation time (s)

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam);

display(V);
display(k);

save('BRS_SOS_result.mat', 'V', 'k', 'gam', 'sos_stats');
load('BRS_SOS_result.mat');

V_BRS = build_V_evaluator(V);
k_BRS = build_k_evaluator(k, params.u_min, params.u_max);

% BRS as a backup set
h_BRS = @(x) gam - V_BRS(x);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

k_p = @(x) 1;
T_sim = 10;
t_span = 0:params.dt:T_sim;
x0 = [-2; 0.5];

fprintf('Simulating with original backup controller...\n');
[t_orig,x_orig,u_orig,tc_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b, h_b, params);

fprintf('Simulating with BRS-based extended backup controller...\n');
[t_BRS,x_BRS,u_BRS,tc_BRS] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_BRS, h_BRS, params);

%% Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets...\n');

x1_grid = linspace(-4, 0.5, 400);
x2_grid = linspace(-4, 4, 800);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_CI(X1, X2, k_b, h_b, params);
CI_BRS = compute_ext_CI(X1, X2, k_BRS, h_BRS, params);

%% Compute h_b and h_BRS on grid for plotting
h_b_vals = zeros(size(X1));
h_BRS_vals = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        h_b_vals(i,j) = h_b([X1(i,j); X2(i,j)]);
        h_BRS_vals(i,j) = h_BRS([X1(i,j); X2(i,j)]);
    end
end
 
%% Compute backup flows from trajectory sample points
fprintf('Computing backup flows...\n');
 
T_flow = params.T;
Nd_flow = 100;
Delta_flow = T_flow / Nd_flow;
N_skip = 10;  % Sample every N_skip-th trajectory point
 
% phi_b: flows under original k_b
idx_orig = 1:N_skip:size(x_orig,1);
flows_orig = cell(length(idx_orig),1);
for ii = 1:length(idx_orig)
    phi = x_orig(idx_orig(ii),:)';
    traj = zeros(Nd_flow+1, 2);  traj(1,:) = phi';
    for kk = 1:Nd_flow
        phi = phi + Delta_flow*[phi(2); k_b(phi)];
        traj(kk+1,:) = phi';
    end
    flows_orig{ii} = traj;
end
 
% phi_e: flows under extended k_e
idx_BRS = 1:N_skip:size(x_BRS,1);
flows_BRS = cell(length(idx_BRS),1);
for ii = 1:length(idx_BRS)
    phi = x_BRS(idx_BRS(ii),:)';
    traj = zeros(Nd_flow+1, 2);  traj(1,:) = phi';
    for kk = 1:Nd_flow
        u_e = k_BRS(phi);   % k_e(x) = sat_U(k(x))
        phi = phi + Delta_flow*[phi(2); u_e];
        traj(kk+1,:) = phi';
    end
    flows_BRS{ii} = traj;
end
 
%% Volume ratios (Monte Carlo over the box D) -- Table I
fprintf('Estimating volume ratios...\n');
rng(0);
N_mc = 2e4;
D_lb = [-4; -4];  D_ub = [0; 4];          % bounding box D (C_B is unbounded)
Xs = D_lb + (D_ub - D_lb).*rand(2, N_mc);
in_CB = false(1, N_mc);  in_Om = false(1, N_mc);
for i = 1:N_mc
    in_CB(i) = h_b(Xs(:,i)) >= 0;
    in_Om(i) = h_BRS(Xs(:,i)) >= 0;
end
in_CI  = compute_CI(Xs(1,:)', Xs(2,:)', k_b, h_b, params);
in_CIe = compute_ext_CI(Xs(1,:)', Xs(2,:)', k_BRS, h_BRS, params);
ratio_Om_CB  = sum(in_Om) / sum(in_CB);
ratio_CIe_CI = sum(in_CIe) / sum(in_CI);

%% Table I summary
% Online times: mean over all QP steps except the first
fprintf('\n===== Table I (double integrator) =====\n');
fprintf('Number of iterations       : %d\n', sos_stats.n_iter);
fprintf('Max. Gram matrix size      : %g\n', sos_stats.gram_max);
fprintf('SDPs solved (total)        : %d\n', sos_stats.n_sdp);
fprintf('Offline computation time   : %.1f s\n', sos_stats.time);
fprintf('vol(Omega)/vol(C_B) in D   : %.3f\n', ratio_Om_CB);
fprintf('vol(C_I^e)/vol(C_I) in D   : %.3f\n', ratio_CIe_CI);
fprintf('Online time, original      : %.3f ms (mean, first step excluded)\n', 1e3*mean(tc_orig(2:end)));
fprintf('Online time, proposed      : %.3f ms (mean, first step excluded)\n', 1e3*mean(tc_BRS(2:end)));

%% Visualization
fprintf('Plotting...\n');
figure(1);
tiledlayout(1,2, 'TileSpacing','compact', 'Padding','tight');

% Original
nexttile; hold on;
Cs_orig = fill([0,-4,-4,0], [-4,-4,4,4], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_orig = fill([0,0.5,0.5,0], [-4,-4,4,4], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_orig = plot([0,0], [-4,4], 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
 
[~, Cb_orig] = contourf(X1, X2, h_b_vals, [0,0]);
set(Cb_orig, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_orig] = contour(X1, X2, CI_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
 
% Backup flows
for ii = 1:length(flows_orig)
    phi_orig = plot(flows_orig{ii}(:,1), flows_orig{ii}(:,2), '--', ...
        'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
 
Traj_orig = plot(x_orig(:,1), x_orig(:,2), 'r-', 'LineWidth', 1.5);
x0_orig = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 14);
legend([Cs_orig, X_sub_Cs_orig, Cb_orig, Ci_orig, Traj_orig, phi_orig], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\mathcal{C}_B$', '$\mathcal{C}_I$', 'Trajectory', '$\phi_b(\tau,x)$'}, ...
       'Interpreter', 'latex', 'Orientation', 'horizontal', 'NumColumns', 2, 'Location', 'northeast', 'FontSize', 14);
xlim([-4, 0.5]); ylim([-4, 4]); box on; set(gca, 'Layer', 'top'); daspect([1 1.5 1]); 
 
% BRS-based
nexttile; hold on;
Cs_BRS = fill([0,-4,-4,0], [-4,-4,4,4], [0.9,1,0.9], 'EdgeColor','none');
X_sub_Cs_BRS = fill([0,0.5,0.5,0], [-4,-4,4,4], [1,0.9,0.9], 'EdgeColor','none');
Safe_Bound_BRS = plot([0,0], [-4,4], 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
 
[~, Cb_BRS] = contourf(X1, X2, h_BRS_vals, [0,0]);
set(Cb_BRS, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_BRS] = contour(X1, X2, CI_BRS, [0.5,0.5], 'k--', 'LineWidth', 1.5);
 
% Backup flows
for ii = 1:length(flows_BRS)
    phi_BRS = plot(flows_BRS{ii}(:,1), flows_BRS{ii}(:,2), '--', ...
        'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
 
Traj_BRS = plot(x_BRS(:,1), x_BRS(:,2), 'r-', 'LineWidth', 1.5);
x0_BRS = plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 14);
legend([Cs_BRS, X_sub_Cs_BRS, Cb_BRS, Ci_BRS, Traj_BRS, phi_BRS], ...
       {'$\mathcal{C}_S$', '$\mathcal{X} \backslash \mathcal{C}_S$', '$\Omega^V_{0,\gamma}$', '$\mathcal{C}_I^e$', 'Trajectory', '$\phi_e(\tau,x)$'}, ...
       'Interpreter', 'latex', 'Orientation', 'horizontal', 'NumColumns', 2, 'Location', 'northeast', 'FontSize', 14);
xlim([-4, 0.5]); ylim([-4, 4]); box on; set(gca, 'Layer', 'top'); daspect([1 1.5 1]); 

% sgtitle('The bCBF-QP Comparison', 'FontSize', 12);
set(gcf,'Units','inches','Position',[1 1 7 4]);
exportgraphics(gcf, 'Original_vs_BRS_rev.pdf');

% Safe control input comparison
figure(2);
hold on;
plot(t_orig(1:end-1), u_orig, 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS, 'r--', 'LineWidth', 1.5);
yline(params.u_min, 'k:', 'LineWidth', 1.5);
yline(params.u_max, 'k:', 'LineWidth', 1.5);
xlabel('time (s)', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$u$', 'Interpreter', 'latex', 'FontSize', 14);
% title('Control Input Comparison', 'FontSize', 12);
legend('Original', 'BRS', '$\partial\mathcal{U}$', 'Interpreter', 'latex', 'Location', 'southeast', 'FontSize', 14);
xlim([0, T_sim]); ylim([params.u_min-0.2, params.u_max+0.2]); box on; 
set(gcf,'Units','inches','Position',[1 1 7 2]);
exportgraphics(gcf, 'Control_input_comparison_rev.pdf');