function [t,x,u] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_BRS, params)
% bCBF-QP with EXTENDED backup policy for double integrator
%
% Backup set: C_B = {x : -x1 >= 0, -x2 >= 0} (handled internally)
% Backup controller: k_b = -1
%
% Extended backup controller k_e(tau, x): (Here, 0 <= tau <= T <= T1)
%   if x in C_B:  k_b
%   else:         k_SOS(tau, x)

k_b = -1;

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_ext_bCBF_QP(x_cur, u_p, k_b, k_BRS, params);
    u(i) = u_safe;
    
    % Integration
    x_cur = x_cur + dt * [x_cur(2); u_safe];
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_ext_bCBF_QP(x, u_p, k_b, k_BRS, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
Delta = T/Nd;

%% Integrate extended backup flow phi_e and sensitivity Phi_e
phi_b_all = zeros(2, Nd+1);
Phi_b_all = zeros(2, 2, Nd+1);

phi_b = x;
Phi_b = eye(2);

phi_b_all(:,1) = phi_b;
Phi_b_all(:,:,1) = Phi_b;

eps = 1e-3; % Small positive value for numerical gradient 

for j = 1:Nd
    tau_j = (j-1) * Delta;
    
    % Extended backup controller
    if phi_b(1) <= 0 && phi_b(2) <= 0
        k_e = k_b;
        F_cl = [0 1; 0 0];  % k_b = -1 is constant
    else
        k_e = k_BRS(tau_j, phi_b);
        pdk_pdx1 = (k_BRS(tau_j, phi_b + [eps;0]) - k_BRS(tau_j, phi_b))/eps;
        pdk_pdx2 = (k_BRS(tau_j, phi_b + [0;eps]) - k_BRS(tau_j, phi_b))/eps;
        F_cl = [0 1; pdk_pdx1 pdk_pdx2];
    end
    
    % Integration
    phi_b = phi_b + Delta*[phi_b(2); k_e];
    Phi_b = Phi_b + Delta*F_cl*Phi_b;
    
    phi_b_all(:,j+1) = phi_b;
    Phi_b_all(:,:,j+1) = Phi_b;
end

%% Build bCBF-QP constraints
% (Nd+1) for h along flow, 2 for split terminal backup set
A_ineq = zeros(Nd+3, 1);
b_ineq = zeros(Nd+3, 1);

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

% Terminal backup set constraints (split: h_b1=-x1, h_b2=-x2)
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);

h_b1_T = -phi_b_T(1);
grad_hb1 = [-1 0];
A_ineq(Nd+2) = -grad_hb1*Phi_b_T*g_x;
b_ineq(Nd+2) = grad_hb1*Phi_b_T*f_x + alpha_b(h_b1_T);

h_b2_T = -phi_b_T(2);
grad_hb2 = [0 -1];
A_ineq(Nd+3) = -grad_hb2*Phi_b_T*g_x;
b_ineq(Nd+3) = grad_hb2*Phi_b_T*f_x + alpha_b(h_b2_T);

%% Solve QP
H = 1; f = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end
