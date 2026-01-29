function [V, k, gamma] = compute_BRS_SOS(params)
% Implements sosopt1 from slide 5 and Algorithm 1 (iterative method):
%
%   sup_{V,k,s} volume(Omega^V_{0,gamma})
%
%   s.t. s2, s3, (s4-eps), (s5-eps) in Sigma[t,x]
%        s_{i,6}, s_{i,7} in Sigma[t,x], for i = 1,...,n_p
%        k in R^m[t,x], V in R[t,x]
%
%   (E.2) -(dV/dt + dV/dx*(f + g*k)) - s2*l(t) + s3*(V - gamma) in Sigma[t,x]
%   (E.3) s4*h_b(x) + V(T1,x) - gamma in Sigma[x]   (split for -x1 and -x2)
%   (E.4) s5*h(x) + V(0,x) - gamma in Sigma[x]
%   (E.5) b_i - A_i*k + s_{i,6}*(V - gamma) - s_{i,7}*l(t) in Sigma[t,x]
%
% Algorithm 1 (Iterative method):
%   Input: V^0 such that (E.2-5) are feasible
%   for j = 1 : N_iter
%       gamma-step: decision variables (s, k, gamma)
%                   Fix V = V^{j-1}, maximize gamma s.t. (E.2-5)
%                   -> yields (s3^j, s_{i,6}^j, k^j) and gamma^j
%
%       V-step: decision variables (s1, s2, s4, s5, s_{i,7}, V)
%               Fix (gamma = gamma^j, s3 = s3^j, s_{i,6} = s_{i,6}^j, k = k^j)
%               Maximize feasibility s.t. (E.2-5) and (E.6):
%               (E.6) -(V(0,x) - gamma^j) + s1(x)*(V^{j-1}(0,x) - gamma^j) in Sigma[x]
%               -> yields V^j
%   end for
%
% Notation:
%   l(t) = t*(T1 - t) >= 0 for t in [0, T1]
%   h(x) = -x1 >= 0 (safe set)
%   h_b: backup set C_B = {-x1>=0, -x2>=0}, split as -x1>=0 and -x2>=0
%
% Initial V^0:
%   We use the LQR Lyapunov function V^0 = x'*P*x where P satisfies CARE
%   Constraints (E.2-5) are feasible for LQR controller, proper choice of s, and small gamma
% System: Double integrator x_dot = [x2; u], u in [u_min, u_max]

fprintf('  Initializing SOS program...\n');

%% Extract parameters
T1 = params.T;
u_min = params.u_min;
u_max = params.u_max;
N_iter = params.N_iter;
deg_V = params.deg_V;
deg_k = params.deg_k;
deg_s = params.deg_s;
eps_sos = 1e-4;

%% Define polynomial variables
pvar t x1 x2 real;
x = [x1; x2];

%% System dynamics (double integrator)
f = [x2; 0];
g = [0; 1];

%% Constraint functions

% l(t) = t*(T1 - t) >= 0 for t in [0, T1]
l_t = t * (T1 - t);

% Safe set: h(x) = -x1 >= 0
h = -x1;

% Backup set: split into -x1 >= 0 and -x2 >= 0
h_b1 = -x1;
h_b2 = -x2;

% Control bounds: A_i * k <= b_i
%   k <= u_max  =>  A_1 = 1, b_1 = u_max
%   -k <= -u_min  =>  A_2 = -1, b_2 = -u_min
A = [1; -1];
b = [u_max; -u_min];

%% Initialize V^0 with LQR Lyapunov function
% For double integrator: A = [0,1; 0,0], B = [0;1]
A_sys = [0 1; 0 0];
B_sys = [0; 1];
Q = diag([1 1]);
R = 1;
[K, P, ~] = lqr(A_sys, B_sys, Q, R);

% V^0 = x'*P*x and k^0 = -Kx
V_prev = x'*P*x; k_curr = -K*x;

% Initial gamma (will be updated in first gamma-step)
gamma = 0.5;
fprintf('  Starting Algorithm 1 (N_iter = %d)...\n\n', N_iter);

%% Solver options
opts.solver = 'sedumi'; % 'mosek' also possible
opts.verbose = 0;

%% Algorithm 1: Iterative method
for j = 1:N_iter
    fprintf('  Iteration %d:\n', j);
    
    %% ==================== gamma-step ====================
    % Decision variables: (s, k, gamma)
    % Fix V = V^{j-1}
    % Maximize gamma subject to (E.2-5)
    % Output: s3^j, s_{i,6}^j, k^j, gamma^j
    
    gamma_l = 0;
    gamma_h = 5;
    eps = 1e-3;

    % Store best solution (initialize with current/default polynomials)
    k_best = k_curr;
    s3_best = 0.1 + 0*t + 0*x1 + 0*x2;  % Polynomial form
    s1_6_best = 0.1 + 0*t + 0*x1 + 0*x2;
    s2_6_best = 0.1 + 0*t + 0*x1 + 0*x2;
    
    while gamma_h - gamma_l > eps
        gamma_mid = (gamma_l + gamma_h) / 2;
        
        prog = sosprogram([t; x]);
        
        % Decision variables for gamma-step
        [prog, k_var] = sospolyvar(prog, monomials([t; x], 0:deg_k), 'wscoeff');
        
        % s2, s3 in Sigma[t,x]
        [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (s4 - eps) in Sigma[x] for each backup constraint
        [prog, s4_1] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        [prog, s4_2] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s4_1 - eps_sos);
        prog = sosineq(prog, s4_2 - eps_sos);
        
        % (s5 - eps) in Sigma[x]
        [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s5 - eps_sos);
        
        % s_{i,6}, s_{i,7} in Sigma[t,x]
        [prog, s1_6] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s1_7] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s2_6] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s2_7] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (E.2) Dissipation: -(dV/dt + dV/dx*(f+gk)) - s2*l(t) + s3*(V-gamma) in SOS
        pdV_pdt = diff(V_prev, t);
        pdV_pdx = [diff(V_prev, x1) diff(V_prev, x2)];
        dV_dt = pdV_pdt + pdV_pdx*(f + g*k_var);
        
        constr_E2 = -dV_dt - s2*l_t + s3*(V_prev - gamma_mid);
        prog = sosineq(prog, constr_E2);
        
        % (E.3) Terminal: s4*h_b + V(T1,x) - gamma in SOS (split)
        V_at_T1 = subs(V_prev, t, T1);
        prog = sosineq(prog, s4_1*h_b1 + V_at_T1 - gamma_mid);
        prog = sosineq(prog, s4_2*h_b2 + V_at_T1 - gamma_mid);
        
        % (E.4) Safe set: s5*h + V(0,x) - gamma in SOS
        V_at_0 = subs(V_prev, t, 0);
        prog = sosineq(prog, s5*h + V_at_0 - gamma_mid);
        
        % (E.5) Control bounds: b_i - A_i*k + s_{i,6}*(V-gamma) - s_{i,7}*l(t) in SOS
        prog = sosineq(prog, b(1) - A(1)*k_var + s1_6*(V_prev - gamma_mid) - s1_7*l_t);
        prog = sosineq(prog, b(2) - A(2)*k_var + s2_6*(V_prev - gamma_mid) - s2_7*l_t);
        
        % Solve
        [prog_sol, info] = sossolve(prog, opts);
        
        if info.feasratio > 0
            gamma_l = gamma_mid;
            k_best = sosgetsol(prog_sol, k_var);
            s3_best = sosgetsol(prog_sol, s3);
            s1_6_best = sosgetsol(prog_sol, s1_6);
            s2_6_best = sosgetsol(prog_sol, s2_6);
        else
            gamma_h = gamma_mid;
        end
    end
    
    gamma = gamma_l;
    k_curr = k_best;
    s3_j = s3_best;
    s1_6_j = s1_6_best;
    s2_6_j = s2_6_best;
    
    fprintf('    gamma-step: gamma^%d = %.4f\n', j, gamma);
    
    %% ==================== V-step ====================
    % Decision variables: (s1, s2, s4, s5, s_{i,7}, V)
    % Fix: gamma = gamma^j, s3 = s3^j, s_{i,6} = s_{i,6}^j, k = k^j
    % Constraints: (E.2-5) and (E.6)
    % Output: V^j
    
    prog = sosprogram([t; x]);
    
    % Decision variable: V
    [prog, V_var] = sospolyvar(prog, monomials([t; x], 0:deg_V), 'wscoeff');
    
    % s1 in Sigma[x] (for E.6)
    [prog, s1] = sossosvar(prog, monomials(x, 0:deg_s));
    
    % s2 in Sigma[t,x]
    [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    % (s4 - eps) in Sigma[x]
    [prog, s4_1] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    [prog, s4_2] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s4_1 - eps_sos);
    prog = sosineq(prog, s4_2 - eps_sos);
    
    % (s5 - eps) in Sigma[x]
    [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s5 - eps_sos);
    
    % s_{i,7} in Sigma[t,x]
    [prog, s1_7] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s2_7] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    % (E.2) with fixed k = k^j, s3 = s3^j
    pdV_pdt = diff(V_var, t);
    pdV_pdx = [diff(V_var, x1) diff(V_var, x2)]; 
    dV_dt = pdV_pdt + pdV_pdx*(f + g*k_curr);
    
    constr_E2 = -dV_dt - s2*l_t + s3_j*(V_var - gamma);  
    prog = sosineq(prog, constr_E2);
    
    % (E.3) Terminal constraint
    V_var_at_T1 = subs(V_var, t, T1);
    prog = sosineq(prog, s4_1*h_b1 + V_var_at_T1 - gamma);
    prog = sosineq(prog, s4_2*h_b2 + V_var_at_T1 - gamma);
    
    % (E.4) Safe set constraint
    V_var_at_0 = subs(V_var, t, 0);
    prog = sosineq(prog, s5*h + V_var_at_0 - gamma);
    
    % (E.5) Control bounds with fixed k = k^j, s_{i,6} = s_{i,6}^j
    prog = sosineq(prog, b(1) - A(1)*k_curr + s1_6_j*(V_var - gamma) - s1_7*l_t);
    prog = sosineq(prog, b(2) - A(2)*k_curr + s2_6_j*(V_var - gamma) - s2_7*l_t);
    
    % (E.6) Containment: -(V(0,x) - gamma^j) + s1*(V^{j-1}(0,x) - gamma^j) in SOS
    V_prev_at_0 = subs(V_prev, t, 0);
    constr_E6 = -(V_var_at_0 - gamma) + s1*(V_prev_at_0 - gamma);
    prog = sosineq(prog, constr_E6);
    
    % Solve V-step
    [prog_sol, info] = sossolve(prog, opts);
    
    if info.feasratio > 0
        V_curr = sosgetsol(prog_sol, V_var);
        fprintf('    V-step: V^%d updated successfully\n', j);
    else
        V_curr = V_prev;
        fprintf('    V-step: infeasible, keeping V^%d\n', j-1);
    end
    
    % Update V_prev for next iteration
    V_prev = V_curr;
    
    fprintf('\n');
end

%% Output
V = V_curr;
k = k_curr;

fprintf('  Algorithm 1 complete.\n');
fprintf('  Final gamma = %.4f\n', gamma);

end
