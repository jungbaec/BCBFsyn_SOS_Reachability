function [t,x,u] = simulate_bCBF_QP(x0, t_span, k_p, k_b, h_b, params)
% bCBF-QP with time-invariant backup controller for pendubot
%
% h_dot(phi_b(tau,x), u) = grad_h(phi_b) * Phi_b(tau,x) * (f(x)+g(x)*u)
% Phi_b: d/d_tau Phi_b = F_cl(phi_b)*Phi_b, Phi_b(0)=I

n = 4;
dt = params.dt;
N = length(t_span);

x = zeros(N, n);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_bCBF_QP(x_cur, u_p, k_b, h_b, params);
    u(i) = u_safe;
    
    % Integration (ode45)
    [~, X_step] = ode45(@(tt,xx) fcl_sim(xx, u_safe), [0, dt], x_cur, params.ode_opts);
    x_cur = X_step(end,:)';
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_bCBF_QP(x, u_p, k_b, h_b, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
n = 4; N_h = 4; % Number of h functions for box constraints is the same as number of state
bds = [params.x1_b; params.x2_b; params.x3_b; params.x4_b];

%% Integrate backup flow phi_b and sensitivity Phi_b (ode45)
z0 = [x(:); reshape(eye(n),[],1)];
tau_grid = linspace(0, T, Nd+1);

[~, Z] = ode45(@(tt,zz) backup_ode(zz, k_b, n), tau_grid, z0, params.ode_opts);

phi_b_all = Z(:, 1:n)';
Phi_b_all = zeros(n, n, Nd+1);
for j = 1:Nd+1
    Phi_b_all(:,:,j) = reshape(Z(j, n+1:n+n^2), [n, n]);
end

%% Build bCBF-QP constraints
A_ineq = zeros(N_h*(Nd+1) + 1, 1);
b_ineq = zeros(N_h*(Nd+1) + 1, 1);

[f_x, g_x] = pendubot_fg(x);

row = 0;
for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    for ii = 1:N_h
        row = row + 1;
        h_i = bds(ii)^2 - phi_b_i(ii)^2;
        grad_h = zeros(1,n); 
        grad_h(ii) = -2*phi_b_i(ii);
        A_ineq(row) = -grad_h*Phi_b_i*g_x;
        b_ineq(row) = grad_h*Phi_b_i*f_x + alpha(h_i);
    end
end

% Terminal backup set constraint
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);
h_b_T = h_b(phi_b_T);

eps = 1e-3;
grad_hb = zeros(1,n);
for ii = 1:n
    e_i = zeros(n,1); e_i(ii) = eps;
    grad_hb(ii) = (h_b(phi_b_T + e_i) - h_b(phi_b_T)) / eps;
end

row = row + 1;
A_ineq(row) = -grad_hb*Phi_b_T*g_x;
b_ineq(row) = grad_hb*Phi_b_T*f_x + alpha_b(h_b_T);

%% Solve QP
H = 1; f = -u_p;
options = optimoptions('quadprog', 'Display', 'off');
u_opt = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
u_safe = u_opt;
end

function dz = backup_ode(z, k_b, n)
phi_b = z(1:n);
Phi_b = reshape(z(n+1:n+n^2), [n, n]);

[f_val, g_val] = pendubot_fg(phi_b);
u_b = k_b(phi_b);

eps = 1e-3;
f_cl_0 = f_val + g_val*u_b;
F_cl = zeros(n,n);
for j = 1:n
    e_j = zeros(n,1); e_j(j) = eps;
    [f_p, g_p] = pendubot_fg(phi_b + e_j);
    F_cl(:,j) = (f_p + g_p*k_b(phi_b + e_j) - f_cl_0) / eps;
end

dz = [f_cl_0; reshape(F_cl*Phi_b,[],1)];
end

function dxdt = fcl_sim(x, u)
[f, g] = pendubot_fg(x);
dxdt = f + g*u;
end
