function [V, k, gam] = compute_BRS_SOS(params)
% Implements Algorithm for sosopt1 (iterative method):
%
% Notation:
%   l(t) = t*(T1 - t) >= 0 for t in [0, T1]
%   h(x) = -x1 >= 0 (safe set)
%   h_b: backup set C_B = {x: -x1 - 2 - 0.5*(x2 + 1)^2 >= 0}
%
% System: Double integrator x_dot = [x2; u], u in [u_min, u_max]

fprintf('Initializing SOS program...\n');

%% Parameters
T1      = params.T1;
u_min   = params.u_min;
u_max   = params.u_max;
N_iter  = params.N_iter;
deg_V   = params.deg_V;
deg_k   = params.deg_k;
deg_s   = params.deg_s;
eps_sos = 1e-4;
bis_tol = 1e-3;

%% Polynomial variables & system
pvar t x1 x2 real;
x = [x1; x2];
f = [x2; 0];
g = [0; 1];
l_t = t * (T1 - t);    % nonnegative on [0, T1]
h = -x1;               
h_b = -x1 - 2 - 0.5*(x2 + 1)^2; 

% Control bounds: A_i * k <= b_i
A = [1; -1];
b = [u_max; -u_min];

%% Initialize with V^0 = -h_b (with k = -1, gam = 0)
V = x1 + 2 + 0.5*(x2 + 1)^2;
gam_list = [];

%% Solver options
opts.solver  = 'sedumi'; % 'sedumi' or 'mosek'
opts.verbose = 0;
fprintf('Starting Algorithm 1 (N_iter = %d)...\n\n', N_iter);

%% Algorithm 1
for j = 1:N_iter
    fprintf('Iteration %d:\n', j);
    
    %% ==================== gamma-step ====================
    % Fix V, bisect over gamma
    % Decision variables: k, s, gamma
    % Fixed after solve: k, s3, s7, s9_i -> passed to V-step
    if j == 1
        gam_l = -5;
    else
        gam_l = gam;  % Start from previous gamma value
    end
    gam_h = 5;
    
    pdVpdt = diff(V, t);
    pdVpdx = [diff(V, x1) diff(V, x2)];
    V_T1 = subs(V, t, T1);
    V_0  = subs(V, t, 0);
    
    while gam_h - gam_l > bis_tol
        gam_m = (gam_l + gam_h) / 2;
        
        prog = sosprogram([t; x]);
        
        % k polynomial
        [prog, k_var] = sospolyvar(prog, monomials([t; x], 0:deg_k), 'wscoeff');
        
        % s2, s3 in Sigma[t,x]
        [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (s4 - eps) in Sigma[x] 
        [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s4 - eps_sos);
        
        % (s5 - eps) in Sigma[x]
        [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s5 - eps_sos);
        
        % s6, s7 in Sigma[t,x]  
        [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s7] = sossosvar(prog, monomials([t; x], 0:deg_s));

        % s8 in Sigma[x] 
        [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s));
        
        % s9_i, s10_i in Sigma[t,x] 
        [prog, s9_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s9_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (E.2) Dissipation
        Vdot = pdVpdt + pdVpdx*(f + g*k_var);
        prog = sosineq(prog, -Vdot - s2*l_t + s3*(V - gam_m));
        
        % (E.3) 
        prog = sosineq(prog, s4*h_b + V_T1 - gam_m);
        
        % (E.4) 
        prog = sosineq(prog, s5*h + V_0 - gam_m);
        
        % (E.5) 
        prog = sosineq(prog, -(V_0 - gam_m) - s6*l_t + s7*(V - gam_m));

        % (E.6)
        prog = sosineq(prog, -(V_0 - gam_m) - s8*h_b);

        % (E.7) Control bounds
        prog = sosineq(prog, b(1) - A(1)*k_var + s9_1*(V - gam_m) - s10_1*l_t);
        prog = sosineq(prog, b(2) - A(2)*k_var + s9_2*(V - gam_m) - s10_2*l_t);
        
        [prog_sol, info] = sossolve(prog, opts);
        
        is_pinf = info.pinf;
        is_dinf = info.dinf;
        feasrat = info.feasratio;
        if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.3 % Feasible
        % With mosek, used abs(feasrat - 1) <= 0.5 instead
            gam_l = gam_m;
            k = sosgetsol(prog_sol, k_var);
            s3_fix = sosgetsol(prog_sol, s3);
            s7_fix = sosgetsol(prog_sol, s7);
            s9_1_fix = sosgetsol(prog_sol, s9_1);
            s9_2_fix = sosgetsol(prog_sol, s9_2);
        else
            gam_h = gam_m;
        end
    end
    
    gam = gam_l;
    gam_list = [gam_list gam];
    fprintf('gamma-step: gamma^%d = %.4f\n', j, gam);
    
    %% ==================== V-step ====================
    % Fix: k, gamma, s3_fix, s7_fix, s9_1_fix, s9_2_fix
    % Decision variables: V_new, s1, s2, s4_1, s4_2, s5, s6, s8, s10_i
    
    prog = sosprogram([t; x]);
    
    % V polynomial
    [prog, V_new] = sospolyvar(prog, monomials([t; x], 0:deg_V), 'wscoeff');

    % s1 in Sigma[x]
    [prog, s1] = sossosvar(prog, monomials(x, 0:deg_s));

    % s2 in Sigma[t,x]
    [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    % (s4 - eps) in Sigma[x] 
    [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s4 - eps_sos);
    
    % (s5 - eps) in Sigma[x]
    [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s5 - eps_sos);
    
    % s6 in Sigma[t,x]
    [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s));

    % s8 in Sigma[x] (split)
    [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s));

    % s10_i in Sigma[t,x]
    [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    % (E.2) Dissipation 
    pdV_newpdt = diff(V_new, t);
    pdV_newpdx = [diff(V_new, x1) diff(V_new, x2)];
    V_newdot = pdV_newpdt + pdV_newpdx*(f + g*k);
    prog = sosineq(prog, -V_newdot - s2*l_t + s3_fix*(V_new - gam));
    
    % (E.3) 
    V_new_T1 = subs(V_new, t, T1);
    prog = sosineq(prog, s4*h_b + V_new_T1 - gam);
    
    % (E.4) 
    V_new_0 = subs(V_new, t, 0);
    prog = sosineq(prog, s5*h + V_new_0 - gam);
    
    % (E.5) 
    prog = sosineq(prog, -(V_new_0 - gam) - s6*l_t + s7_fix*(V_new - gam));

    % (E.6)
    prog = sosineq(prog, -(V_new_0 - gam) - s8*h_b);
    
    % (E.7) Control bounds 
    prog = sosineq(prog, b(1) - A(1)*k + s9_1_fix*(V_new - gam) - s10_1*l_t);
    prog = sosineq(prog, b(2) - A(2)*k + s9_2_fix*(V_new - gam) - s10_2*l_t);
    
    % (E.8)
    V_0 = subs(V, t, 0);
    prog = sosineq(prog, -(V_new_0 - gam) + s1*(V_0 - gam));
    
    [prog_sol, info] = sossolve(prog, opts);
    
    is_pinf = info.pinf;
    is_dinf = info.dinf;
    feasrat = info.feasratio;
    if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.3 % Feasible
    % With mosek, used abs(feasrat - 1) <= 0.5 instead
        V = sosgetsol(prog_sol, V_new);
        fprintf('V-step: V^%d updated\n', j);
    else
        fprintf('V-step: infeasible, stopping iterations.\n');
        break;
    end
    fprintf('\n');
end

fprintf('Algorithm 1 complete.\n');
fprintf('List of gamma values = \n');
disp(gam_list);
end
