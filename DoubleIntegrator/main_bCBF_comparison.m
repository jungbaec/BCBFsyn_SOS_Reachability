%% bCBF-QP Comparison: Original vs BRS-based Backup Set
%
% Compares two bCBF-QP approaches for double integrator:
% 1. Original  2. BRS-based
%
% Requirements: SOSTOOLS, SeDuMi or MOSEK
%
% Author: For Jungbae Chun
% Date: January 2026

clear; close all; clc;

fprintf('============================================\n');
fprintf('bCBF-QP Comparison: Original vs BRS-based\n');
fprintf('============================================\n\n');

%% Parameters
params.u_min = -1;
params.u_max = 1;
params.T = 3;               % Backup finite horizon & BRS finite horizon (currently T = T1)
params.dt = 0.01;           % Simulation timestep
params.N_discretize = 30;   % bCBF constraint discretization
params.alpha = 1;           % Class-K function for h
params.alpha_b = 1;         % Class-K function for h_b

% SOS parameters (for BRS computation)
params.N_iter = 5;
params.deg_V = 4;
params.deg_k = 2;
params.deg_s = 2;

%% System: Double Integrator
% x_dot = [x2; u], x = [position; velocity], u in [-1, 1]
% Safe set: C_S = {x : h(x) = -x1 >= 0}  (x1 <= 0)

%% Step 1: Compute BRS using SOS (Algorithm 1 from Yin et al.)
fprintf('Computing BRS via SOS optimization...\n');
fprintf('(Target set = original backup set)\n\n');

[V_BRS, k_BRS_poly, gamma_BRS] = compute_BRS_SOS(params);

fprintf('  BRS computation complete.\n');
fprintf('  gamma = %.4f\n\n', gamma_BRS);

%% Step 2: Define backup sets and controllers

% Original backup set: C_B = {x : h_b(x) >= 0} where h_b = min(-x1, -x2)
h_b_orig = @(x) min(-x(1), -x(2));

% Original backup controller: k_b = -1 
k_b_orig = @(x) -1;

% BRS-based backup set: Omega^V_{0,gamma} = {x : gamma - V(0,x) >= 0}
% h_b_brs(x) = gamma - V(0,x) >= 0
h_b_BRS = @(x) gamma_BRS - evaluate_V(x, V_BRS);

% BRS-based backup controller: k(0,x)
k_b_BRS = @(x) evaluate_k(x, k_BRS_poly);

%% Step 3: Simulate with bCBF-QP
fprintf('Simulating trajectories with bCBF-QP...\n');

% Primary controller (tries to push into unsafe region)
k_p = @(x) 1;

% Simulation setup
T_sim = 7;
t_span = 0:params.dt:T_sim;

% Initial conditions
x0 = [-2; 0.5];

% Simulate with original backup set
fprintf('  Simulating with original backup set...\n');
results_orig = simulate_bCBF_QP(x0, t_span, k_p, k_b_orig, h_b_orig, params);

% Simulate with BRS-based backup set
fprintf('  Simulating with BRS-based backup set...\n');
results_BRS = simulate_bCBF_QP(x0, t_span, k_p, k_b_BRS, h_b_BRS, params);
end

%% Step 4: Compute Controlled Invariant Sets
fprintf('\nComputing controlled invariant sets C_I...\n');

x1_grid = linspace(-3, 0, 100);
x2_grid = linspace(-3, 3, 100);
[X1, X2] = meshgrid(x1_grid, x2_grid);

CI_orig = compute_controlled_invariant_set(X1, X2, k_b_orig, h_b_orig, params);
CI_brs = compute_controlled_invariant_set(X1, X2, k_b_BRS, h_b_BRS, params);

% Compute areas
dx = (x1_grid(2)-x1_grid(1)) * (x2_grid(2)-x2_grid(1));
area_orig = sum(CI_orig(:)) * dx;
area_BRS = sum(CI_brs(:)) * dx;

fprintf('\n  C_I area (original):  %.4f\n', area_orig);
fprintf('  C_I area (BRS-based): %.4f\n', area_BRS);
fprintf('  Improvement: %.2f%%\n', (area_BRS/area_orig - 1)*100);

%% Step 5: Visualization
fprintf('\nGenerating figures...\n');

