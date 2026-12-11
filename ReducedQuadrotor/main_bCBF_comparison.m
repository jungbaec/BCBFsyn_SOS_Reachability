%% bCBF-QP Comparison: Original vs BRS-based
%  Reduced Quadrotor (Yin et al. 2021 Sec V-D, vertical states removed)
%
% State: x = [x1; x2; x3; x4] = [horiz pos; horiz vel; roll; roll rate]
% Dynamics:
%   x1_dot = x2
%   x2_dot = u1 * K * p(x3), where p(x3) is the poly. approx. of sin(x3)
%   x3_dot = x4
%   x4_dot = -d0*x3 - d1*x4 + n0*u2
%
% Safe set: |x1|<=1.7, |x2|<=0.8, |x3|<=pi/12, |x4|<=pi/2
% Backup: LQR-based, h_b = c - x'*P*x >= 0
%
% Author: Jungbae Chun

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP: Reduced Quadrotor\n');
fprintf('============================================\n\n');

%% Physical parameters 
params.gn = 9.8;
params.K_ph = 0.89/1.4;    
params.d0 = 70;
params.d1 = 17;
params.n0 = 55;

%% Control bounds
params.u1_min = -1.5 + params.gn/params.K_ph;   
params.u1_max = 1.5 + params.gn/params.K_ph;   
params.u2_min = -pi/12;
params.u2_max = pi/12;

%% Safe set (box)
params.x1_max = 1.7;     % horiz position
params.x2_max = 0.8;     % horiz velocity
params.x3_max = pi/12;   % roll angle
params.x4_max = pi/2;    % roll rate

%% Design backup set and controller
fprintf('Designing backup set and controller...\n');
[P, K, c] = design_backup(params);

params.P = P;
params.K = K;
params.c = c;

% Backup controller: k_b(x) = sat(u* - K*x)
u_eq = [params.gn/params.K_ph; 0];
k_b = @(x) max([params.u1_min; params.u2_min], ...
           min([params.u1_max; params.u2_max], u_eq - K*x));

% Backup set function
h_b = @(x) c - x'*P*x;

%% SOS parameters
params.T  = 1;               % Backup finite horizon
params.T1 = 1;               % BRS finite horizon
params.dt = 0.01;
params.N_discretize = 60;
params.alpha   = @(r) 10*r + r^3;
params.alpha_b = @(r) 5*r;
params.ode_opts = odeset('RelTol',1e-6,'AbsTol',1e-6);

params.N_iter = 5;
params.deg_V = 4;          
params.deg_k = 2;          
params.deg_s = 2;          

%% Compute BRS using SOS (Algorithm 1)
fprintf('Computing BRS via SOS optimization...\n');

t_sos_start = tic;
[V, k1, k2, gam, sos_stats] = compute_BRS_SOS(params);
sos_stats.time = toc(t_sos_start);   % total offline computation time (s)

fprintf('BRS computation complete.\n');
fprintf('gamma = %.4f\n\n', gam);

display(V);
display(k1);
display(k2);

save('BRS_SOS_result.mat', 'V', 'k1', 'k2', 'gam', 'sos_stats');
load('BRS_SOS_result.mat');

u_min_vec = [params.u1_min; params.u2_min];
u_max_vec = [params.u1_max; params.u2_max];

V_BRS = build_V_evaluator(V);
k_BRS = build_k_evaluator(k1, k2, u_min_vec, u_max_vec);

% BRS as backup set
h_BRS = @(x) gam - V_BRS(x);

%% Simulate with bCBF-QP
fprintf('Simulating trajectories...\n');

% Primary controller
k_p = @(x) [(params.u1_max + params.u1_min)/2; params.u2_max]; 
T_sim = 5;
t_span = 0:params.dt:T_sim;
x0 = [-0.05; 0.4; -0.15; 0.8]; % Initial condition

% Simulate with original backup controller
fprintf('Simulating with original backup controller...\n');
[t_orig,x_orig,u_orig,tc_orig] = simulate_bCBF_QP(x0, t_span, k_p, k_b, params);

% Simulate with BRS-based extended backup controller
fprintf('Simulating with BRS-based extended backup controller...\n');
[t_BRS,x_BRS,u_BRS,tc_BRS] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_BRS, h_BRS, params);

%% Compute Controlled Invariant Sets
fprintf('Computing controlled invariant sets...\n');
 
bds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];
 
% Grid for (x1, x2) slice
x1_grid = linspace(-bds(1)*1.3, bds(1)*1.3, 450); 
x2_grid = linspace(-bds(2)*1.3, bds(2)*1.3, 200); 
[X1, X2] = meshgrid(x1_grid, x2_grid);
 
fprintf('C_I on (x1, x2)...\n');
CI_12_orig = compute_CI_slice(X1, X2, [1,2], k_b, params);
CI_12_ext  = compute_ext_CI_slice(X1, X2, [1,2], k_BRS, h_BRS, params);
CI_12_orig = imgaussfilt(double(CI_12_orig), 2);
CI_12_ext  = imgaussfilt(double(CI_12_ext), 2);
 
% Grid for (x3, x4) slice
x3_grid = linspace(-bds(3)*1.3, bds(3)*1.3, 200); 
x4_grid = linspace(-bds(4)*1.3, bds(4)*1.3, 400); 
[X3, X4] = meshgrid(x3_grid, x4_grid);
 
fprintf('C_I on (x3, x4)...\n');
CI_34_orig = compute_CI_slice(X3, X4, [3,4], k_b, params);
CI_34_ext  = compute_ext_CI_slice(X3, X4, [3,4], k_BRS, h_BRS, params);
CI_34_orig = imgaussfilt(double(CI_34_orig), 2);
CI_34_ext  = imgaussfilt(double(CI_34_ext), 2);

%% Compute h_b and h_BRS on grids
h_b_12 = zeros(size(X1));  h_BRS_12 = zeros(size(X1));
for i = 1:size(X1,1)
    for j = 1:size(X1,2)
        h_b_12(i,j) = h_b([X1(i,j); X2(i,j); 0; 0]);
        h_BRS_12(i,j) = h_BRS([X1(i,j); X2(i,j); 0; 0]);
    end
end
 
h_b_34 = zeros(size(X3));  h_BRS_34 = zeros(size(X3));
for i = 1:size(X3,1)
    for j = 1:size(X3,2)
        h_b_34(i,j) = h_b([0; 0; X3(i,j); X4(i,j)]);
        h_BRS_34(i,j) = h_BRS([0; 0; X3(i,j); X4(i,j)]);
    end
end
 
%% Compute backup flows from trajectory sample points
fprintf('Computing backup flows...\n');
 
T_flow = params.T;
Nd_flow = 100;
Delta_flow = T_flow / Nd_flow;
N_skip = 10;
 
% phi_b: flows under original k_b
idx_orig = 1:N_skip:size(x_orig,1);
flows_orig = cell(length(idx_orig),1);
for ii = 1:length(idx_orig)
    phi = x_orig(idx_orig(ii),:)';
    traj = zeros(Nd_flow+1, 4);  traj(1,:) = phi';
    for kk = 1:Nd_flow
        [fv, gv] = quadrotor_fg(phi);
        phi = phi + Delta_flow*(fv + gv*k_b(phi));
        traj(kk+1,:) = phi';
    end
    flows_orig{ii} = traj;
end
 
% phi_e: flows under extended k_e
idx_BRS = 1:N_skip:size(x_BRS,1);
flows_BRS = cell(length(idx_BRS),1);
for ii = 1:length(idx_BRS)
    phi = x_BRS(idx_BRS(ii),:)';
    traj = zeros(Nd_flow+1, 4);  traj(1,:) = phi';
    for kk = 1:Nd_flow
        u_e = k_BRS(phi);   % k_e(x) = sat_U(k(x))
        [fv, gv] = quadrotor_fg(phi);
        phi = phi + Delta_flow*(fv + gv*u_e);
        traj(kk+1,:) = phi';
    end
    flows_BRS{ii} = traj;
end

%% Volume ratios (Monte Carlo over the box D = C_S) -- Table I
fprintf('Estimating volume ratios...\n');
rng(0);
% (i) vol(Omega)/vol(C_B): only polynomial evaluations, many samples
N_set = 1e6;
Xs = bds .* (2*rand(4, N_set) - 1);
in_CB = false(1, N_set);  in_Om = false(1, N_set);
for i = 1:N_set
    in_CB(i) = h_b(Xs(:,i)) >= 0;
    in_Om(i) = h_BRS(Xs(:,i)) >= 0;
end
ratio_Om_CB = sum(in_Om) / sum(in_CB);
% (ii) vol(C_I^e)/vol(C_I): one flow integration per sample
N_mc = 2e4;
Xs = bds .* (2*rand(4, N_mc) - 1);
in_CI  = compute_CI_points(Xs, k_b, h_b, params);
in_CIe = compute_CI_points(Xs, k_BRS, h_BRS, params);
ratio_CIe_CI = sum(in_CIe) / sum(in_CI);

%% Table I summary
% Online times: mean over all QP steps except the first
fprintf('\n===== Table I (quadrotor) =====\n');
fprintf('Number of iterations       : %d\n', sos_stats.n_iter);
fprintf('Max. Gram matrix size      : %g\n', sos_stats.gram_max);
fprintf('SDPs solved (total)        : %d\n', sos_stats.n_sdp);
fprintf('Offline computation time   : %.1f s\n', sos_stats.time);
fprintf('vol(Omega)/vol(C_B)        : %.3f  (%d / %d samples)\n', ratio_Om_CB, sum(in_Om), sum(in_CB));
fprintf('vol(C_I^e)/vol(C_I)        : %.3f  (%d / %d samples)\n', ratio_CIe_CI, sum(in_CIe), sum(in_CI));
fprintf('Online time, original      : %.3f ms (mean, first step excluded)\n', 1e3*mean(tc_orig(2:end)));
fprintf('Online time, proposed      : %.3f ms (mean, first step excluded)\n', 1e3*mean(tc_BRS(2:end)));

%% Figure 1: Slice plots
fprintf('Plotting...\n');
figure(1); 

t_main = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'tight');
t_left = tiledlayout(t_main, 2, 1, 'TileSpacing', 'compact');
t_left.Layout.Tile = 1;

% Original, (x1,x2), x3 = x4 = 0
nexttile(t_left); hold on;
xL = bds(1)*1.3;  yL = bds(2)*1.3;
Cs_h = fill([-xL,xL,xL,-xL], [-yL,-yL,yL,yL], [0.9,1,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [bds(2),bds(2),yL,yL], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [-yL,-yL,-bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,-xL,-bds(1),-bds(1)], [-bds(2),bds(2),bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
X_h = fill([bds(1),bds(1),xL,xL], [-bds(2),bds(2),bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
rectangle('Position',[-bds(1),-bds(2),2*bds(1),2*bds(2)], 'EdgeColor',[0.7,0.7,0.7], 'LineWidth',0.8);
[~, Cb_h] = contourf(X1, X2, h_b_12, [0,0]); 
set(Cb_h, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_h] = contour(X1, X2, CI_12_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
flow_h = [];
for ii = 1:length(flows_orig)
    flow_h = plot(flows_orig{ii}(:,1), flows_orig{ii}(:,2), '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
Traj_h = plot(x_orig(:,1), x_orig(:,2), 'r-', 'LineWidth', 1.5);
plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter','latex', 'FontSize',14);
ylabel('$x_2$', 'Interpreter','latex', 'FontSize',14);
xlim([-xL,xL]); ylim([-yL,yL]); box on; set(gca, 'Layer', 'top');

% Original, (x3,x4), x1 = x2 = 0
nexttile(t_left); hold on;
xL = bds(3)*1.3;  yL = bds(4)*1.3;
Cs_h = fill([-xL,xL,xL,-xL], [-yL,-yL,yL,yL], [0.9,1,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [bds(4),bds(4),yL,yL], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [-yL,-yL,-bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,-xL,-bds(3),-bds(3)], [-bds(4),bds(4),bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
X_h = fill([bds(3),bds(3),xL,xL], [-bds(4),bds(4),bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
rectangle('Position',[-bds(3),-bds(4),2*bds(3),2*bds(4)], 'EdgeColor',[0.7,0.7,0.7], 'LineWidth',0.8);
[~, Cb_h] = contourf(X3, X4, h_b_34, [0,0]);
set(Cb_h, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_h] = contour(X3, X4, CI_34_orig, [0.5,0.5], 'k--', 'LineWidth', 1.5);
flow_h = [];
for ii = 1:length(flows_orig)
    flow_h = plot(flows_orig{ii}(:,3), flows_orig{ii}(:,4), '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
Traj_h = plot(x_orig(:,3), x_orig(:,4), 'r-', 'LineWidth', 1.5);
plot(x0(3), x0(4), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_3$', 'Interpreter','latex', 'FontSize',14);
ylabel('$x_4$', 'Interpreter','latex', 'FontSize',14);
xlim([-xL,xL]); ylim([-yL,yL]); box on; set(gca, 'Layer', 'top');

lgd_left = legend([Cs_h, X_h, Cb_h, Ci_h, Traj_h, flow_h], ...
    {'$\mathcal{C}_S$','$\mathcal{X}\backslash\mathcal{C}_S$','$\mathcal{C}_B$','$\mathcal{C}_I$','Trajectory','$\phi_b(\tau,x)$'}, ...
    'Interpreter','latex','Orientation','horizontal','NumColumns',2,'FontSize',14);
lgd_left.Layout.Tile = 'south';

t_right = tiledlayout(t_main, 2, 1, 'TileSpacing', 'compact');
t_right.Layout.Tile = 2;

% Extended, (x1,x2), x3 = x4 = 0
nexttile(t_right); hold on;
xL = bds(1)*1.3;  yL = bds(2)*1.3;
Cs_h = fill([-xL,xL,xL,-xL], [-yL,-yL,yL,yL], [0.9,1,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [bds(2),bds(2),yL,yL], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [-yL,-yL,-bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,-xL,-bds(1),-bds(1)], [-bds(2),bds(2),bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
X_h = fill([bds(1),bds(1),xL,xL], [-bds(2),bds(2),bds(2),-bds(2)], [1,0.9,0.9], 'EdgeColor','none');
rectangle('Position',[-bds(1),-bds(2),2*bds(1),2*bds(2)], 'EdgeColor',[0.7,0.7,0.7], 'LineWidth',0.8);
[~, Cb_h] = contourf(X1, X2, h_BRS_12, [0,0]);
set(Cb_h, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_h] = contour(X1, X2, CI_12_ext, [0.5,0.5], 'k--', 'LineWidth', 1.5);
flow_h = [];
for ii = 1:length(flows_BRS)
    flow_h = plot(flows_BRS{ii}(:,1), flows_BRS{ii}(:,2), '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
Traj_h = plot(x_BRS(:,1), x_BRS(:,2), 'r-', 'LineWidth', 1.5);
plot(x0(1), x0(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_1$', 'Interpreter','latex', 'FontSize',14);
ylabel('$x_2$', 'Interpreter','latex', 'FontSize',14);
xlim([-xL,xL]); ylim([-yL,yL]); box on; set(gca, 'Layer', 'top');
 
% Extended, (x3,x4), x1 = x2 = 0
nexttile(t_right); hold on;
xL = bds(3)*1.3;  yL = bds(4)*1.3;
Cs_h = fill([-xL,xL,xL,-xL], [-yL,-yL,yL,yL], [0.9,1,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [bds(4),bds(4),yL,yL], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,xL,xL,-xL], [-yL,-yL,-bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
fill([-xL,-xL,-bds(3),-bds(3)], [-bds(4),bds(4),bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
X_h = fill([bds(3),bds(3),xL,xL], [-bds(4),bds(4),bds(4),-bds(4)], [1,0.9,0.9], 'EdgeColor','none');
rectangle('Position',[-bds(3),-bds(4),2*bds(3),2*bds(4)], 'EdgeColor',[0.7,0.7,0.7], 'LineWidth',0.8);
[~, Cb_h] = contourf(X3, X4, h_BRS_34, [0,0]);
set(Cb_h, 'FaceColor', [0.8,0.8,1], 'FaceAlpha', 0.3, 'EdgeColor', 'b', 'LineWidth', 1.5);
[~, Ci_h] = contour(X3, X4, CI_34_ext, [0.5,0.5], 'k--', 'LineWidth', 1.5);
flow_h = [];
for ii = 1:length(flows_BRS)
    flow_h = plot(flows_BRS{ii}(:,3), flows_BRS{ii}(:,4), '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 0.8);
end
Traj_h = plot(x_BRS(:,3), x_BRS(:,4), 'r-', 'LineWidth', 1.5);
plot(x0(3), x0(4), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
xlabel('$x_3$', 'Interpreter','latex', 'FontSize',14);
ylabel('$x_4$', 'Interpreter','latex', 'FontSize',14);
xlim([-xL,xL]); ylim([-yL,yL]); box on; set(gca, 'Layer', 'top');

lgd_right = legend([Cs_h, X_h, Cb_h, Ci_h, Traj_h, flow_h], ...
    {'$\mathcal{C}_S$','$\mathcal{X}\backslash\mathcal{C}_S$','$\Omega^V_{0,\gamma}$','$\mathcal{C}_I^e$','Trajectory','$\phi_e(\tau,x)$'}, ...
    'Interpreter','latex','Orientation','horizontal','NumColumns',2,'FontSize',14);
lgd_right.Layout.Tile = 'south';
savefig(gcf,'Quadrotor_BRS_slices_rev.fig');
set(gcf,'Units','inches','Position',[1 1 6.5 6]);
exportgraphics(gcf,'Quadrotor_BRS_slices_rev.pdf');
 
%% Figure 2: State trajectories 
figure(2); 
tiledlayout(2,2, 'TileSpacing','compact', 'Padding','tight');
state_labels = {'$x_1$','$x_2$','$x_3$','$x_4$'};
for ii = 1:4
    nexttile; hold on;
    plot(t_orig, x_orig(:,ii), 'b-', 'LineWidth', 1.5);
    plot(t_BRS, x_BRS(:,ii), 'r--', 'LineWidth', 1.5);
    xlabel('time (s)', 'Interpreter','latex','FontSize',14);
    ylabel(state_labels{ii}, 'Interpreter','latex','FontSize',14);
    if ii == 1
        legend('Original','BRS', 'Interpreter','latex','Location','best','FontSize',14); 
    end
    xlim([0, T_sim]); 
    y_min = min([x_orig(:,ii); x_BRS(:,ii)]);
    y_max = max([x_orig(:,ii); x_BRS(:,ii)]);
    y_margin = 0.1*(y_max-y_min);
    ylim([y_min-y_margin, y_max+y_margin]); box on; 
end
set(gcf,'Units','inches','Position',[1 1 6.5 3]);
exportgraphics(gcf,'Quadrotor_trajectories_rev.pdf');
 
%% Figure 3: Control inputs
figure(3);
tiledlayout(1,2, 'TileSpacing','compact', 'Padding','tight');

nexttile; hold on;
plot(t_orig(1:end-1), u_orig(:,1), 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS(:,1), 'r--', 'LineWidth', 1.5);
yline(params.u1_min, 'k:', 'LineWidth', 1.5);
yline(params.u1_max, 'k:', 'LineWidth', 1.5);
xlabel('time (s)', 'Interpreter','latex', 'FontSize',14);
ylabel('$u_1$', 'Interpreter','latex', 'FontSize',14);
legend('Original','BRS','$\partial\mathcal{U}$','Interpreter','latex','Location','southeast','FontSize',14);
u1_margin = 0.1*(params.u1_max-params.u1_min);
xlim([0, T_sim]); ylim([params.u1_min-u1_margin, params.u1_max+u1_margin]); box on;
 
nexttile; hold on;
plot(t_orig(1:end-1), u_orig(:,2), 'b-', 'LineWidth', 1.5);
plot(t_BRS(1:end-1), u_BRS(:,2), 'r--', 'LineWidth', 1.5);
yline(params.u2_min, 'k:', 'LineWidth', 1.5);
yline(params.u2_max, 'k:', 'LineWidth', 1.5);
xlabel('time (s)', 'Interpreter','latex', 'FontSize',14);
ylabel('$u_2$', 'Interpreter','latex', 'FontSize',14);
% legend('Original','BRS','$\partial\mathcal{U}$','Interpreter','latex','Location','southeast','FontSize',14);
u2_margin = 0.1*(params.u2_max-params.u2_min);
xlim([0, T_sim]); ylim([params.u2_min-u2_margin, params.u2_max+u2_margin]); box on;

set(gcf,'Units','inches','Position',[1 1 6.5 1.5]);
exportgraphics(gcf,'Control_input_comparison_rev.pdf');
