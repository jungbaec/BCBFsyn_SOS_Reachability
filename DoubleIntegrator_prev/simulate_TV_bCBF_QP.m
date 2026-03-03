function [t,x,u] = simulate_TV_bCBF_QP(x0, t_span, k_p, k_b_TV, h_b, params)
% bCBF-QP with TIME-VARYING backup controller k(tau, x)
%
% Key difference from time-invariant:
%   f_cl(tau, x) = f(x) + g(x)*k(tau, x)
%   F_cl(tau, x) = pdf_cl(tau, x)/pdx

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_TV_bCBF_QP(x_cur, u_p, k_b_TV, h_b, params);
    u(i) = u_safe;
    
    % Integration
    x_cur = x_cur + dt * [x_cur(2); u_safe];
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_TV_bCBF_QP(x, u_p, k_b_TV, h_b, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
Delta = T/Nd;

%% Integrate backup flow phi_b and sensitivity Phi_b
phi_b_all = zeros(2, Nd+1);
Phi_b_all = zeros(2, 2, Nd+1);

phi_b = x;
Phi_b = eye(2);

phi_b_all(:,1) = phi_b;
Phi_b_all(:,:,1) = Phi_b;

eps = 1e-3; % Small positive value for numerical gradient 

for j = 1:Nd
    tau_j = (j-1) * Delta;
    u_b = k_b_TV(tau_j, phi_b);
    
    % F_cl(tau, x) = pdf_cl/pdx, f_cl = [x2; k(tau, x)]
    eps = 1e-3;
    pdk_b_pdx1 = (k_b_TV(tau_j, phi_b + [eps;0]) - k_b_TV(tau_j, phi_b))/eps;
    pdk_b_pdx2 = (k_b_TV(tau_j, phi_b + [0;eps]) - k_b_TV(tau_j, phi_b))/eps;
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

% Constraints along backup flow
for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    h_i = -phi_b_i(1);
    
    A_ineq(i) = -grad_h*Phi_b_i*g_x;
    b_ineq(i) = grad_h*Phi_b_i*f_x + alpha(h_i);
end

% Constraint of terminal backup set
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);

h_b_T = h_b(phi_b_T);

grad_hb = [(h_b(phi_b_T + [eps;0]) - h_b(phi_b_T))/eps ...
    (h_b(phi_b_T + [0;eps]) - h_b(phi_b_T))/eps];

A_ineq(Nd+2) = -grad_hb*Phi_b_T*g_x;
b_ineq(Nd+2) = grad_hb*Phi_b_T*f_x + alpha_b(h_b_T);

%% Solve QP
H = 1; f = -u_p;
options = optimoptions('quadprog', 'Display', 'off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end
