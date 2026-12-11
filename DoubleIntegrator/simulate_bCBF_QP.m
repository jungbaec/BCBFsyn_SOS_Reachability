function [t,x,u,t_comp] = simulate_bCBF_QP(x0, t_span, k_p, k_b, h_b, params)
% bCBF-QP for original backup set
%
% Inputs:
%   k_b  - Backup controller (function handle): u = k_b(x)
%   h_b  - Backup set constraint (function handle): h_b(x) >= 0

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);
t_comp = zeros(N-1, 1);   % computation time of the bCBF-QP at each step (s)

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    t_start = tic;
    u_safe = solve_bCBF_QP_orig(x_cur, u_p, k_b, h_b, params);
    t_comp(i) = toc(t_start);
    u(i) = u_safe;
    
    x_cur = x_cur + dt * [x_cur(2); u_safe];
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_bCBF_QP_orig(x, u_p, k_b, h_b, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
Delta = T/Nd;

eps = 1e-3;

%% Integrate backup flow phi_b and sensitivity Phi_b
phi_b_all = zeros(2, Nd+1);
Phi_b_all = zeros(2, 2, Nd+1);

phi_b = x;
Phi_b = eye(2);

phi_b_all(:,1) = phi_b;
Phi_b_all(:,:,1) = Phi_b;

for j = 1:Nd
    u_b = k_b(phi_b);
    
    pdk_b_pdx1 = (k_b(phi_b + [eps;0]) - k_b(phi_b)) / eps;
    pdk_b_pdx2 = (k_b(phi_b + [0;eps]) - k_b(phi_b)) / eps;
    F_cl = [0 1; pdk_b_pdx1 pdk_b_pdx2];
    
    % Integration
    phi_b = phi_b + Delta*[phi_b(2); u_b];
    Phi_b = Phi_b + Delta*F_cl*Phi_b;
    
    phi_b_all(:,j+1) = phi_b;
    Phi_b_all(:,:,j+1) = Phi_b;
end

%% Build bCBF-QP constraints
A_ineq = zeros(Nd+2, 1);
b_ineq = zeros(Nd+2, 1);

grad_h = [-1 0];
f_x = [x(2); 0];
g_x = [0; 1];

% Safe set constraints along flow
for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    h_i = -phi_b_i(1);
    
    A_ineq(i) = -grad_h*Phi_b_i*g_x;
    b_ineq(i) = grad_h*Phi_b_i*f_x + alpha(h_i);
end

% Terminal: h_b(phi_b(T)) >= 0
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);

h_b_T = h_b(phi_b_T);
grad_hb = [(h_b(phi_b_T + [eps;0]) - h_b(phi_b_T)) / eps, ...
           (h_b(phi_b_T + [0;eps]) - h_b(phi_b_T)) / eps];

A_ineq(Nd+2) = -grad_hb*Phi_b_T*g_x;
b_ineq(Nd+2) = grad_hb*Phi_b_T*f_x + alpha_b(h_b_T);

%% Solve QP
H = 1; f = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end
