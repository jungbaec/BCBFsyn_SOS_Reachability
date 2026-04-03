function [t,x,u] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_b, k_BRS, h_b, h_BRS, params)
% bCBF-QP with EXTENDED backup policy for double integrator
% "Previous" formulation: Omega^V_{0,gamma} as backup set
%
% Inputs:
%   k_b      - Original backup controller (function handle): u = k_b(x)
%   k_b_BRS  - BRS controller, TIME-INVARIANT (function handle): u = k_b_BRS(x)
%   h_b      - Original backup set (function handle): h_b(x) >= 0 for switching
%   h_b_BRS  - BRS backup set (function handle): h_b_BRS(x) = gam - V(0,x) >= 0
%
% Extended backup controller k_e(x)
%   if h_b(x) >= 0 (x in C_B):  k_b(x)
%   else:                       k_b_BRS(x)

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_ext_bCBF_QP(x_cur, u_p, k_b, k_BRS, h_b, h_BRS, params);
    u(i) = u_safe;
    
    x_cur = x_cur + dt * [x_cur(2); u_safe];
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_ext_bCBF_QP(x, u_p, k_b, k_BRS, h_b, h_BRS, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
Delta = T/Nd;

eps = 1e-3;

%% Integrate extended backup flow phi_e and sensitivity Phi_e
phi_e_all = zeros(2, Nd+1);
Phi_e_all = zeros(2, 2, Nd+1);

phi_e = x;
Phi_e = eye(2);

phi_e_all(:,1) = phi_e;
Phi_e_all(:,:,1) = Phi_e;

for j = 1:Nd
    % Extended backup controller
    if h_b(phi_e) >= 0
        k_e = k_b(phi_e);
        pdk_pdx1 = (k_b(phi_e + [eps;0]) - k_b(phi_e)) / eps;
        pdk_pdx2 = (k_b(phi_e + [0;eps]) - k_b(phi_e)) / eps;
    else
        k_e = k_BRS(phi_e);
        pdk_pdx1 = (k_BRS(phi_e + [eps;0]) - k_BRS(phi_e)) / eps;
        pdk_pdx2 = (k_BRS(phi_e + [0;eps]) - k_BRS(phi_e)) / eps;
    end
    F_cl = [0 1; pdk_pdx1 pdk_pdx2];
    
    phi_e = phi_e + Delta*[phi_e(2); k_e];
    Phi_e = Phi_e + Delta*F_cl*Phi_e;
    
    phi_e_all(:,j+1) = phi_e;
    Phi_e_all(:,:,j+1) = Phi_e;
end

%% Build bCBF-QP constraints
A_ineq = zeros(Nd+2, 1);
b_ineq = zeros(Nd+2, 1);

grad_h = [-1 0];
f_x = [x(2); 0];
g_x = [0; 1];

% Safe set constraints along flow
for i = 1:Nd+1
    phi_e_i = phi_e_all(:,i);
    Phi_e_i = Phi_e_all(:,:,i);
    
    h_i = -phi_e_i(1);
    
    A_ineq(i) = -grad_h*Phi_e_i*g_x;
    b_ineq(i) = grad_h*Phi_e_i*f_x + alpha(h_i);
end

% Terminal: h_b_BRS(phi_e(T)) = gam - V(0, phi_e(T)) >= 0
phi_e_T = phi_e_all(:, end);
Phi_e_T = Phi_e_all(:,:, end);

h_BRS_T = h_BRS(phi_e_T);
grad_h_BRS = [(h_BRS(phi_e_T + [eps;0]) - h_BRS_T) / eps, ...
              (h_BRS(phi_e_T + [0;eps]) - h_BRS_T) / eps];

A_ineq(Nd+2) = -grad_h_BRS*Phi_e_T*g_x;
b_ineq(Nd+2) = grad_h_BRS*Phi_e_T*f_x + alpha_b(h_BRS_T);

%% Solve QP
H = 1; f = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end
