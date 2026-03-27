function [t,x,u] = simulate_ext_bCBF_QP(x0, t_span, k_p, k_b, k_BRS, params)
% bCBF-QP with EXTENDED backup policy for Dubin's car
%
% Backup set: h_b(x) = c - x'x >= 0 (handled internally)
% Extended backup policy k_e(tau, x):
%   if x in C_B (h_b >= 0):  k_b(x)
%   else:                     k_BRS(tau, x)

n = 3; m = 2;
c = params.c;
dt = params.dt;
N = length(t_span);

x = zeros(N, n);
u = zeros(N-1, m);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_ext_bCBF_QP(x_cur, u_p, k_b, k_BRS, c, params);
    u(i,:) = u_safe';
    
    [~, X_step] = ode45(@(tt,xx) fcl_sim(xx, u_safe), [0, dt], x_cur, params.ode_opts);
    x_cur = X_step(end,:)';
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_ext_bCBF_QP(x, u_p, k_b, k_BRS, c, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
n = 3; m = 2;

z0 = [x(:); reshape(eye(n),[],1)];
tau_grid = linspace(0, T, Nd+1);

[~, Z] = ode45(@(tt,zz) ext_backup_ode(tt, zz, k_b, k_BRS, c, n), ...
    tau_grid, z0, params.ode_opts);

phi_b_all = Z(:, 1:n)';
Phi_b_all = zeros(n, n, Nd+1);
for j = 1:Nd+1
    Phi_b_all(:,:,j) = reshape(Z(j, n+1:n+n^2), [n, n]);
end

A_ineq = zeros(Nd+2, m);
b_ineq = zeros(Nd+2, 1);

[f_x, g_x] = dubins_fg(x);

for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    h_i = (phi_b_i(1)-1.5)^2 + phi_b_i(2)^2 + phi_b_i(3)^2 - 0.5^2;
    grad_h = [2*(phi_b_i(1)-1.5), 2*phi_b_i(2), 2*phi_b_i(3)];
    
    A_ineq(i,:) = -grad_h*Phi_b_i*g_x;
    b_ineq(i) = grad_h*Phi_b_i*f_x + alpha(h_i);
end

% Terminal: h_b = c - x'x, grad_hb = -2x'
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);
h_b_T = c - phi_b_T'*phi_b_T;
grad_hb = -2*phi_b_T';

A_ineq(Nd+2,:) = -grad_hb*Phi_b_T*g_x;
b_ineq(Nd+2) = grad_hb*Phi_b_T*f_x + alpha_b(h_b_T);

H = eye(m);
f_qp = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f_qp, A_ineq, b_ineq, [], [], ...
    u_min*ones(m,1), u_max*ones(m,1), [], options);
end

function dz = ext_backup_ode(tau, z, k_b, k_BRS, c, n)
phi = z(1:n);
Phi = reshape(z(n+1:n+n^2), [n, n]);

% Extended backup policy: inside C_B?
in_Cb = (c - phi'*phi) >= 0;

if in_Cb
    u_b = k_b(phi);
else
    u_b = k_BRS(tau, phi);
end

[f_val, g_val] = dubins_fg(phi);

eps_fd = 1e-6;
f_cl_0 = f_val + g_val*u_b;
F_cl = zeros(n,n);
for j = 1:n
    e_j = zeros(n,1); e_j(j) = eps_fd;
    phi_p = phi + e_j;
    [f_p, g_p] = dubins_fg(phi_p);
    if (c - phi_p'*phi_p) >= 0
        u_p = k_b(phi_p);
    else
        u_p = k_BRS(tau, phi_p);
    end
    F_cl(:,j) = (f_p + g_p*u_p - f_cl_0) / eps_fd;
end

dz = [f_cl_0; reshape(F_cl*Phi,[],1)];
end

function dxdt = fcl_sim(x, u)
[f, g] = dubins_fg(x);
dxdt = f + g*u;
end
