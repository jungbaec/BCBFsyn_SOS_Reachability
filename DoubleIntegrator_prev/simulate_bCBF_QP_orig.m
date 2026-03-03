function [t,x,u] = simulate_bCBF_QP_orig(x0, t_span, k_p, params)
% bCBF-QP for original backup set with SPLIT constraints
%
% Original backup set: C_B = {x : -x1 >= 0, -x2 >= 0}
% Instead of min(-x1, -x2), we use two separate constraints.
% Backup controller: k_b = -1

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_bCBF_QP_orig(x_cur, u_p, params);
    u(i) = u_safe;
    
    % Integration
    x_cur = x_cur + dt * [x_cur(2); u_safe];
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_bCBF_QP_orig(x, u_p, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
Delta = T/Nd;

k_b = -1;  % Constant backup controller

%% Integrate backup flow phi_b and sensitivity Phi_b
phi_b_all = zeros(2, Nd+1);
Phi_b_all = zeros(2, 2, Nd+1);

phi_b = x;
Phi_b = eye(2);

phi_b_all(:,1) = phi_b;
Phi_b_all(:,:,1) = Phi_b;

for j = 1:Nd
    % F_cl = [0 1; 0 0] since k_b is constant
    F_cl = [0 1; 0 0];
    
    % Integration
    phi_b = phi_b + Delta*[phi_b(2); k_b];
    Phi_b = Phi_b + Delta*F_cl*Phi_b;
    
    phi_b_all(:,j+1) = phi_b;
    Phi_b_all(:,:,j+1) = Phi_b;
end

%% Build bCBF-QP constraints
% (Nd+1) for h along flow, 2 for h_b1=-x1 and h_b2=-x2 at terminal

A_ineq = zeros(Nd+3, 1);
b_ineq = zeros(Nd+3, 1);

grad_h = [-1 0];
f_x = [x(2); 0];
g_x = [0; 1];

% Constraints along backup flow
for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    h_i = -phi_b_i(1);
    
    A_ineq(i) = -grad_h*Phi_b_i*g_x;
    b_ineq(i) = grad_h*Phi_b_i*f_x + alpha(h_i);
end

% Terminal constraints (SPLIT: h_b1 = -x1, h_b2 = -x2)
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);

% h_b1 = -x1, grad_hb1 = [-1, 0]
h_b1_T = -phi_b_T(1);
grad_hb1 = [-1 0];
A_ineq(Nd+2) = -grad_hb1*Phi_b_T*g_x;
b_ineq(Nd+2) = grad_hb1*Phi_b_T*f_x + alpha_b(h_b1_T);

% h_b2 = -x2, grad_hb2 = [0, -1]
h_b2_T = -phi_b_T(2);
grad_hb2 = [0 -1];
A_ineq(Nd+3) = -grad_hb2*Phi_b_T*g_x;
b_ineq(Nd+3) = grad_hb2*Phi_b_T*f_x + alpha_b(h_b2_T);

%% Solve QP
H = 1; f = -u_p;
options = optimoptions('quadprog', 'Display', 'off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end
