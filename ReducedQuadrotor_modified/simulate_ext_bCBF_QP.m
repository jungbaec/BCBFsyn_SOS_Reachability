function [t,x,u,t_comp] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_BRS, h_BRS, params)
% bCBF-QP with extended backup controller for reduced quadrotor
%
% Inputs:
%   k_BRS  - extended backup controller k_e(x) = sat_U(k(x)) (function handle)
%   h_BRS  - enlarged backup set (function handle): gam - V(0,x) >= 0
% t_comp: computation time of the bCBF-QP at each time step (s)

n = 4; m = 2;
dt = params.dt;
N = length(t_span);

x = zeros(N, n);
u = zeros(N-1, m);
t_comp = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    t_start = tic;
    u_safe = solve_ext_bCBF_QP(x_cur, u_p, k_BRS, h_BRS, params);
    t_comp(i) = toc(t_start);
    u(i,:) = u_safe';
    
    [~, X_step] = ode45(@(tt,xx) fcl_sim(xx, u_safe), [0, dt], x_cur, params.ode_opts);
    x_cur = X_step(end,:)';
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_ext_bCBF_QP(x, u_p, k_BRS, h_BRS, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = [params.u1_min; params.u2_min];
u_max = [params.u1_max; params.u2_max];
bounds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];
n = 4; m = 2;

z0 = [x(:); reshape(eye(n),[],1)];
tau_grid = linspace(0, T, Nd+1);

[~, Z] = ode45(@(tt,zz) ext_backup_ode(zz, k_BRS, n), ...
    tau_grid, z0, params.ode_opts);

phi_e_all = Z(:, 1:n)';
Phi_e_all = zeros(n, n, Nd+1);
for j = 1:Nd+1
    Phi_e_all(:,:,j) = reshape(Z(j, n+1:n+n^2), [n, n]);
end

% 4 safe constraints * (Nd+1) + 1 terminal
n_ineq = 4*(Nd+1) + 1;
A_ineq = zeros(n_ineq, m);
b_ineq = zeros(n_ineq, 1);

[f_x, g_x] = quadrotor_fg(x);

idx = 0;
for i = 1:Nd+1
    phi_e_i = phi_e_all(:,i);
    Phi_e_i = Phi_e_all(:,:,i);
    
    for dd = 1:4
        idx = idx + 1;
        h_i = bounds(dd)^2 - phi_e_i(dd)^2;
        grad_h = zeros(1,n);
        grad_h(dd) = -2*phi_e_i(dd);
        
        A_ineq(idx,:) = -grad_h*Phi_e_i*g_x;
        b_ineq(idx) = grad_h*Phi_e_i*f_x + alpha(h_i);
    end
end

% Terminal: h_BRS(phi_e(T)) = gam - V(0, phi_e(T))
phi_e_T = phi_e_all(:, end);
Phi_e_T = Phi_e_all(:,:, end);

eps = 1e-3;
h_BRS_T = h_BRS(phi_e_T);
grad_h_BRS = zeros(1,n);
for dd = 1:n
    e_j = zeros(n,1); e_j(dd) = eps;
    grad_h_BRS(dd) = (h_BRS(phi_e_T + e_j) - h_BRS_T) / eps;
end

idx = idx + 1;
A_ineq(idx,:) = -grad_h_BRS*Phi_e_T*g_x;
b_ineq(idx) = grad_h_BRS*Phi_e_T*f_x + alpha_b(h_BRS_T);

% Solve QP
H = eye(m); f_qp = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f_qp, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
end

function dz = ext_backup_ode(z, k_BRS, n)
phi_e = z(1:n);
Phi_e = reshape(z(n+1:n+n^2), [n, n]);

[f_e, g_e] = quadrotor_fg(phi_e);

eps = 1e-3;
F_cl = zeros(n,n);
for j = 1:n
    e_j = zeros(n,1); e_j(j) = eps;
    phi_e_j = phi_e + e_j;
    [f_e_j, g_e_j] = quadrotor_fg(phi_e_j);
    k_e = k_BRS(phi_e);        % k_e(x) = sat_U(k(x))
    k_e_j = k_BRS(phi_e_j);
    F_cl(:,j) = ((f_e_j + g_e_j*k_e_j) - (f_e + g_e*k_e)) / eps;
end

dz = [f_e + g_e*k_e; reshape(F_cl*Phi_e,[],1)];
end

function dxdt = fcl_sim(x, u)
[f, g] = quadrotor_fg(x);
dxdt = f + g*u;
end
