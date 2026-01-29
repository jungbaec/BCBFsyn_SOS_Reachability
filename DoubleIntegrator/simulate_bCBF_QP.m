function [t,x,u] = simulate_bCBF_QP(x0, t_span, k_p, k_b, h_b, params)
% Implements the backup CBF method from:
%   van Wijk et al., "Safety-Critical Control with Bounded Inputs ... "
%   Gurriet et al., "A Scalable Safety Critical Control Framework"
%
% bCBF-QP:
%   k_safe(x) = argmin_{u in U} ||u - k_p(x)||^2
%               s.t.  h_dot(phi_b(tau,x), u) >= -alpha * h(phi_b(tau,x)),  tau in [0,T]   (10a)
%                     h_b_dot(phi_b(T,x), u) >= -alpha_b * h_b(phi_b(T,x))                (10b)
%
% where
%   h_dot(phi_b(tau,x), u) = grad_h(phi_b(tau,x)) * Phi_b(tau,x) * x_dot
%   h_b_dot(phi_b(T,x), u) = grad_hb(phi_b(T,x)) * Phi_b(T,x) * x_dot
%   x_dot = f(x) + g(x)*u
%
% and Phi_b is the sensitivity matrix satisfying:
%   d/d_tau Phi_b(tau,x) = F_cl(phi_b(tau,x)) * Phi_b(tau,x),  Phi_b(0,x) = I
%   F_cl(x) = d f_cl / dx,  f_cl(x) = f(x) + g(x)*k_b(x)

dt = params.dt;
N = length(t_span);

x = zeros(N, 2);
u = zeros(N-1, 1);

x(1,:) = x0';
x_cur = x0;

for i = 1:N-1
    u_p = k_p(x_cur);
    u_safe = solve_bCBF_QP(x_cur, u_p, k_b, h_b, params);
    u(i) = u_safe;
    
    % Integration
    x_cur = x_cur + dt * [x_cur(2); u_safe];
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
Delta = T/Nd;

%% Integrate backup flow phi_b and sensitivity Phi_b 
phi_b_all = zeros(2, Nd+1);      % phi_b(tau_i, x)
Phi_b_all = zeros(2, 2, Nd+1);   % Phi_b(tau_i, x)

phi_b = x;
Phi_b = eye(2);

phi_b_all(:,1) = phi_b;
Phi_b_all(:,:,1) = Phi_b;

for j = 1:Nd
    u_b = k_b(phi_b);
    
    % F_cl = df_cl/dx,  f_cl = [x2; k_b(x)]
    eps = 1e-3;
    dk_b_dx1 = (k_b(phi_b + [eps;0]) - k_b(phi_b))/eps;
    dk_b_dx2 = (k_b(phi_b + [0;eps]) - k_b(phi_b))/eps;
    F_cl = [0 1; dk_b_dx1 dk_b_dx2];
    
    % Integration 
    phi_b = phi_b + Delta * [phi_b(2); u_b];  % phi_b' = f_cl(phi_b)
    Phi_b = Phi_b + Delta * F_cl * Phi_b;     % Phi_b' = F_cl(phi_b) * Phi_b
    
    phi_b_all(:,j+1) = phi_b;
    Phi_b_all(:,:,j+1) = Phi_b;
end

%% Build bCBF-QP constraints 
% h_dot(phi_b, u) = grad_h(phi_b) * Phi_b * (f(x) + g(x)*u)
%                 = grad_h(phi_b) * Phi_b * f(x) + grad_h(phi_b) * Phi_b * g(x) * u
%                 = A_i + B_i * u
%
% Constraint (10a): A_i + B_i*u >= -alpha * h(phi_b) <-> -B_i*u >= alpha * h(phi_b) + A_i
%
% For double integrator: f(x) = [x2; 0], g(x) = [0; 1], grad_h = [-1, 0]

n_const = Nd+2;  % Nc+1 for h along flow, 1 for h_b at terminal
A_ineq = zeros(n_const, 1);
b_ineq = zeros(n_const, 1);

grad_h = [-1 0];
f_x = [x(2); 0];
g_x = [0; 1];

% Constraints along backup flow
for i = 1:Nd+1
    phi_b_i = phi_b_all(:,i);
    Phi_b_i = Phi_b_all(:,:,i);
    
    h_i = -phi_b_i(1);                          % h(phi_b) = -x1
    dh_dx = grad_h * Phi_b_i;                   % grad_h(phi_b) * Phi_b
    
    A_i = dh_dx * f_x;                        % h_dot drift term
    B_i = dh_dx * g_x;                        % h_dot control coefficient
    
    A_ineq(i) = -B_i;
    b_ineq(i) = alpha * h_i + A_i;
end

% Constraint of terminal backup set
phi_b_T = phi_b_all(:, end);
Phi_b_T = Phi_b_all(:,:, end);

h_b_T = h_b(phi_b_T);

% grad_hb (numerical)
grad_hb = [(h_b(phi_b_T + [eps;0]) - h_b(phi_b_T))/eps ...
    (h_b(phi_b_T + [0;eps]) - h_b(phi_b_T))/eps];

dh_b_dx = grad_hb * Phi_b_T;
A_b = dh_b_dx * f_x;
B_b = dh_b_dx * g_x;

A_ineq(Nd+2) = -B_b;
b_ineq(Nd+2) = alpha_b * h_b_T + A_b;

%% Solve QP using quadprog
% min  (1/2)*u^2 - u_p*u
% s.t. A_ineq*u <= b_ineq, u_min <= u <= u_max

H = 1; f = -u_p;
options = optimoptions('quadprog', 'Display', 'off');
u_opt = quadprog(H, f, A_ineq, b_ineq, [], [], u_min, u_max, [], options);
u_safe = u_opt;
end