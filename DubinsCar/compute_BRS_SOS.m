function [V, k1, k2, gam] = compute_BRS_SOS(params)
% Implements Algorithm 1 (sosopt1) for Dubin's car with obstacle
%
% System: x_dot = g(x)*u (driftless), u = [u1; u2] in [-1,1]^2
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup set: h_b(x) = c - x'*x >= 0

fprintf('Initializing SOS program...\n');

%% Parameters
T1      = params.T1;
N_iter  = params.N_iter;
deg_V   = params.deg_V;
deg_k   = params.deg_k;
deg_s   = params.deg_s;
eps_sos = 1e-3;
bis_tol = 1e-3;

%% Polynomial variables & system
pvar t x1 x2 x3 real;
x = [x1; x2; x3];

% Dubin's car dynamics
f = [0; 0; 0];
g = [1 0; 0 1; x2 -x1];
l_t = t * (T1 - t);

% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.5^2 >= 0 (obstacle complement)
h = (x1 - 1.5)^2 + x2^2 + x3^2 - 0.5^2;

% Backup set: h_b(x) = c - x'*x >= 0
c = params.c;
h_b = c - (10*x1^2 + 10*x2^2 + x3^2);

% Control bounds: A_i * k <= b_i
A = [eye(2); -eye(2)];
b = [params.u_max; params.u_max; -params.u_min; -params.u_min];

%% Initialize with V^0 = -h_b = x'*x - c
V = 10*x1^2 + 10*x2^2 + x3^2 - c;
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
    pdVpdx = [diff(V, x1) diff(V, x2) diff(V, x3)];
    V_T1 = subs(V, t, T1);
    V_0  = subs(V, t, 0);
    
    while gam_h - gam_l > bis_tol
        gam_m = (gam_l + gam_h) / 2;
        
        prog = sosprogram([t; x]);
        
        % k1, k2 polynomials (two control inputs)
        [prog, k1_var] = sospolyvar(prog, monomials([t; x], 0:deg_k), 'wscoeff');
        [prog, k2_var] = sospolyvar(prog, monomials([t; x], 0:deg_k), 'wscoeff');
        k_var = [k1_var; k2_var];
        
        % s2, s3 in Sigma[t,x]
        [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (s4 - eps) in Sigma[x] for terminal constraint
        [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s4 - eps_sos);
        
        % (s5 - eps) in Sigma[x] for safe set (single h)
        [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s5 - eps_sos);
        
        % s6, s7 in Sigma[t,x]
        [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s7] = sossosvar(prog, monomials([t; x], 0:deg_s));

        % s8 in Sigma[x]
        [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s));
        
        % s9_i, s10_i in Sigma[t,x] for each control bound (4 constraints)
        [prog, s9_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s9_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s9_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s9_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
        % (E.2) Dissipation
        Vdot = pdVpdt + pdVpdx*(f + g*k_var);
        prog = sosineq(prog, -Vdot - s2*l_t + s3*(V - gam_m));
        
        % (E.3) Terminal: s4*h_b + V(T1) - gam >= 0
        prog = sosineq(prog, s4*h_b + V_T1 - gam_m);
        
        % (E.4) Safe set (single constraint): s5*h + V(0) - gam >= 0
        prog = sosineq(prog, s5*h + V_0 - gam_m);
        
        % (E.5)
        prog = sosineq(prog, -(V_0 - gam_m) - s6*l_t + s7*(V - gam_m));

        % (E.6)
        prog = sosineq(prog, -(V_0 - gam_m) - s8*h_b);

        % (E.7) Control bounds
        prog = sosineq(prog, b(1) - A(1,:)*k_var + s9_1*(V - gam_m) - s10_1*l_t);
        prog = sosineq(prog, b(2) - A(2,:)*k_var + s9_2*(V - gam_m) - s10_2*l_t);
        prog = sosineq(prog, b(3) - A(3,:)*k_var + s9_3*(V - gam_m) - s10_3*l_t);
        prog = sosineq(prog, b(4) - A(4,:)*k_var + s9_4*(V - gam_m) - s10_4*l_t);
        
        [prog_sol, info] = sossolve(prog, opts);
        
        if info.pinf == 0 && info.dinf == 0 && abs(info.feasratio - 1) <= 0.5
            gam_l = gam_m;
            k1 = sosgetsol(prog_sol, k1_var);
            k2 = sosgetsol(prog_sol, k2_var);
            s3_fix = sosgetsol(prog_sol, s3);
            s7_fix = sosgetsol(prog_sol, s7);
            s9_1_fix = sosgetsol(prog_sol, s9_1);
            s9_2_fix = sosgetsol(prog_sol, s9_2);
            s9_3_fix = sosgetsol(prog_sol, s9_3);
            s9_4_fix = sosgetsol(prog_sol, s9_4);
        else
            gam_h = gam_m;
        end
    end
    
    gam = gam_l;
    gam_list = [gam_list gam];
    fprintf('gamma-step: gamma^%d = %.4f\n', j, gam);
    
    %% ==================== V-step ====================
    prog = sosprogram([t; x]);
    
    [prog, V_new] = sospolyvar(prog, monomials([t; x], 0:deg_V), 'wscoeff');

    [prog, s1] = sossosvar(prog, monomials(x, 0:deg_s));
    [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s4 - eps_sos);
    
    [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s5 - eps_sos);
    
    [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s));

    [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    k = [k1; k2];
    
    % (E.2)
    pdV_newpdt = diff(V_new, t);
    pdV_newpdx = [diff(V_new, x1) diff(V_new, x2) diff(V_new, x3)];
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
    prog = sosineq(prog, b(1) - A(1,:)*k + s9_1_fix*(V_new - gam) - s10_1*l_t);
    prog = sosineq(prog, b(2) - A(2,:)*k + s9_2_fix*(V_new - gam) - s10_2*l_t);
    prog = sosineq(prog, b(3) - A(3,:)*k + s9_3_fix*(V_new - gam) - s10_3*l_t);
    prog = sosineq(prog, b(4) - A(4,:)*k + s9_4_fix*(V_new - gam) - s10_4*l_t);
    
    % (E.8)
    V_0 = subs(V, t, 0);
    prog = sosineq(prog, -(V_new_0 - gam) + s1*(V_0 - gam));
    
    [prog_sol, info] = sossolve(prog, opts);
    
    if info.pinf == 0 && info.dinf == 0 && abs(info.feasratio - 1) <= 0.5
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
