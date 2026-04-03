function [t,x,u] = simulate_bCBF_QP(x0, t_span, k_p, k_b, params)
% bCBF-QP with time-invariant backup controller for Dubin's car
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup set: h_b(x) = c - x'x >= 0 (handled internally)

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
    u_safe = solve_bCBF_QP(x_cur, u_p, k_b, c, params);
    u(i,:) = u_safe';
    
    [~, X_step] = ode45(@(tt,xx) fcl_sim(xx, u_safe), [0, dt], x_cur, params.ode_opts);
    x_cur = X_step(end,:)';
    x(i+1,:) = x_cur';
end

t = t_span;
end

function u_safe = solve_bCBF_QP(x, u_p, k_b, c, params)
T = params.T;
Nd = params.N_discretize;
alpha = params.alpha;
alpha_b = params.alpha_b;
u_min = params.u_min;
u_max = params.u_max;
n = 3; m = 2;

z0 = [x(:); reshape(eye(n),[],1)];
tau_grid = linspace(0, T, Nd+1);

[~, Z] = ode45(@(tt,zz) backup_ode(zz, k_b, n), tau_grid, z0, params.ode_opts);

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
    grad_h = [2*(phi_b_i(1)-1.5) 2*phi_b_i(2) 2*phi_b_i(3)];
    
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

% Solve QP
H = eye(m); f = -u_p;
options = optimset('Display','off');
u_safe = quadprog(H, f, A_ineq, b_ineq, [], [], ...
    u_min*ones(m,1), u_max*ones(m,1), [], options);
end

function dz = backup_ode(z, k_b, n)
phi_b = z(1:n);
Phi_b = reshape(z(n+1:n+n^2), [n, n]);

[f_b, g_b] = dubins_fg(phi_b);

eps = 1e-3;
F_cl = zeros(n,n);
for j = 1:n
    e_j = zeros(n,1); e_j(j) = eps;
    phi_b_j = phi_b + e_j;
    [f_b_j, g_b_j] = dubins_fg(phi_b_j);
    F_cl(:,j) = ((f_b_j + g_b_j*k_b(phi_b_j)) - (f_b + g_b*k_b(phi_b))) / eps;
end

dz = [f_b + g_b*k_b(phi_b); reshape(F_cl*Phi_b,[],1)];
end

function dxdt = fcl_sim(x, u)
[f, g] = dubins_fg(x);
dxdt = f + g*u;
end
