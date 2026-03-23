function [V, k, gam] = compute_BRS_SOS(params)
% Implements Algorithm for sosopt1 (iterative method):
%
% Notation:
%   l(t) = t*(T1 - t) >= 0 for t in [0, T1]
%   h_i(x): safe set constraints (4 box constraints)
%   h_b(x): backup set (Lyapunov ellipsoid)
%
% System: Pendubot x_dot = f(x) + g(x)*u, u in [u_min, u_max]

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
pvar t x1 x2 x3 x4 real;
x = [x1; x2; x3; x4];

% Pendubot dynamics (Yin et al. 2021 Sec V-A)
f2 = -10.656*x1^3 + 11.531*x1^2*x3 + 7.885*x1*x3^2 ...
     + 0.797*x2^2*x3 + 0.841*x2*x3*x4 + 21.049*x3^3 ...
     + 0.420*x3*x4^2 + 66.523*x1 - 24.511*x3;
f4 = 10.996*x1^3 - 48.915*x1^2*x3 - 6.404*x1*x3^2 ...
     - 2.396*x2^2*x3 - 1.594*x2*x3*x4 - 51.909*x3^3 ...
     - 0.797*x3*x4^2 - 68.642*x1 + 103.978*x3;
g2 = -10.096*x3^2 + 44.252;
g4 =  37.802*x3^2 - 83.912;

f = [x2; f2; x4; f4];
g = [0; g2; 0; g4];
l_t = t * (T1 - t);

% Safe set: h_i(x) = xi_b^2 - xi^2 >= 0 <-> |xi| <= xi_b
x1b = params.x1_b;  x2b = params.x2_b;
x3b = params.x3_b;  x4b = params.x4_b;
h1 = x1b^2 - x1^2; h2 = x2b^2 - x2^2;
h3 = x3b^2 - x3^2; h4 = x4b^2 - x4^2;

% Backup set: h_b(x) = c - x'*P*x >= 0
P = params.P;
c = params.c;
h_b = c - x'*P*x;

% Control bounds: A_i * k <= b_i
A = [1; -1];
b = [u_max; -u_min];

%% Initialize with V^0 = -h_b = x'*P*x - c, gam = 0
V = x'*P*x - c;
gam_list = [];

%% Solver options
opts.solver  = 'mosek'; % 'sedumi' or 'mosek'
opts.verbose = 0;
fprintf('Starting Algorithm 1 (N_iter = %d)...\n\n', N_iter);

%% Algorithm 1
for j = 1:N_iter
    fprintf('Iteration %d:\n', j);
    
    %% ==================== gamma-step ====================
    if j == 1
        gam_l = -5;
    else
        gam_l = gam;  % Start from previous gamma value
    end
    gam_h = 5;
    
    pdVpdt = diff(V, t);
    pdVpdx = [diff(V, x1) diff(V, x2) diff(V, x3) diff(V, x4)];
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
        
        % (s5_i - eps) in Sigma[x], one per safe set constraint
        [prog, s5_1] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        [prog, s5_2] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        [prog, s5_3] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        [prog, s5_4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s5_1 - eps_sos);
        prog = sosineq(prog, s5_2 - eps_sos);
        prog = sosineq(prog, s5_3 - eps_sos);
        prog = sosineq(prog, s5_4 - eps_sos);
        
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
        
        % (E.4), one per safe set constraint
        prog = sosineq(prog, s5_1*h1 + V_0 - gam_m);
        prog = sosineq(prog, s5_2*h2 + V_0 - gam_m);
        prog = sosineq(prog, s5_3*h3 + V_0 - gam_m);
        prog = sosineq(prog, s5_4*h4 + V_0 - gam_m);
        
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
        if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.5 % Feasible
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
    
    % (s5_i - eps) in Sigma[x]
    [prog, s5_1] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    [prog, s5_2] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    [prog, s5_3] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    [prog, s5_4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s5_1 - eps_sos);
    prog = sosineq(prog, s5_2 - eps_sos);
    prog = sosineq(prog, s5_3 - eps_sos);
    prog = sosineq(prog, s5_4 - eps_sos);
    
    % s6 in Sigma[t,x]
    [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s));

    % s8 in Sigma[x]
    [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s));

    % s10_i in Sigma[t,x]
    [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    % (E.2) Dissipation 
    pdV_newpdt = diff(V_new, t);
    pdV_newpdx = [diff(V_new, x1) diff(V_new, x2) diff(V_new, x3) diff(V_new, x4)];
    V_newdot = pdV_newpdt + pdV_newpdx*(f + g*k);
    prog = sosineq(prog, -V_newdot - s2*l_t + s3_fix*(V_new - gam));
    
    % (E.3) 
    V_new_T1 = subs(V_new, t, T1);
    prog = sosineq(prog, s4*h_b + V_new_T1 - gam);
    
    % (E.4) 
    V_new_0 = subs(V_new, t, 0);
    prog = sosineq(prog, s5_1*h1 + V_new_0 - gam);
    prog = sosineq(prog, s5_2*h2 + V_new_0 - gam);
    prog = sosineq(prog, s5_3*h3 + V_new_0 - gam);
    prog = sosineq(prog, s5_4*h4 + V_new_0 - gam);
    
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
    if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.5 % Feasible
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
