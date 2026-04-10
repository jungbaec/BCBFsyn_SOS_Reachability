function [V, k1, k2, gam] = compute_BRS_SOS(params)
% Implements Algorithm 1 for reduced quadrotor.
%
% Safe set: 4 box constraints h_j(x) >= 0
% Backup set: h_b(x) = c - x'*P*x >= 0

fprintf('Initializing SOS program...\n');

%% Parameters
T1      = params.T1;
N_iter  = params.N_iter;
deg_V   = params.deg_V;
deg_k   = params.deg_k;
deg_s   = params.deg_s;
eps_sos = 1e-4;
bis_tol = 1e-3;

K_ph = params.K_ph;
d0   = params.d0;
d1   = params.d1;
n0   = params.n0;
P    = params.P;
c    = params.c;

%% Polynomial variables & system
pvar t x1 x2 x3 x4 real;
x = [x1; x2; x3; x4];

% Reduced quadrotor dynamics: dot(x) = f(x) + g(x)*u
% sin(x3) ~= -0.166*x3^3 + x3 approximated
f = [x2; 0; x4; -d0*x3 - d1*x4];
g = [0 0; K_ph*(-0.166*x3^3 + x3) 0; 0 0; 0 n0];
l_t = t * (T1 - t);

% Safe set: 4 box constraints
x1max = params.x1_max; x2max = params.x2_max;
x3max = params.x3_max; x4max = params.x4_max;
h1 = x1max^2 - x1^2; h2 = x2max^2 - x2^2;
h3 = x3max^2 - x3^2; h4 = x4max^2 - x4^2;

% Backup set: h_b(x) = c - x'*P*x >= 0
h_b = c - x'*P*x;

% Control bounds: A_i * k <= b_i
A = [eye(2); -eye(2)];
b = [params.u1_max; params.u2_max; -params.u1_min; -params.u2_min];

%% Initialize
V = x'*P*x - c;
gam_list = [];

%% Solver options
opts.solver  = 'mosek';
opts.verbose = 0;
fprintf('Starting Algorithm 1 (N_iter = %d)...\n\n', N_iter);

%% Algorithm 1
for j = 1:N_iter
    fprintf('Iteration %d:\n', j);
    
    %% ==================== gamma-step ====================
    if j == 1
        gam_l = -5;
    else
        gam_l = gam;
    end
    gam_h = 5;
    
    pdVpdt = diff(V, t);
    pdVpdx = [diff(V, x1) diff(V, x2) diff(V, x3) diff(V, x4)];
    V_T1 = subs(V, t, T1);
    V_0  = subs(V, t, 0);
    
    while gam_h - gam_l > bis_tol
        gam_m = (gam_l + gam_h) / 2;
        
        prog = sosprogram([t; x]);
        
        % k1, k2 polynomials (Time-invariant)
        [prog, k1_var] = sospolyvar(prog, monomials(x, 0:deg_k), 'wscoeff');
        [prog, k2_var] = sospolyvar(prog, monomials(x, 0:deg_k), 'wscoeff');
        k_var = [k1_var; k2_var];
        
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
        [prog, s9_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s9_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
        [prog, s10_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
        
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
        prog = sosineq(prog, b(1) - A(1,:)*k_var + s9_1*(V - gam_m) - s10_1*l_t);
        prog = sosineq(prog, b(2) - A(2,:)*k_var + s9_2*(V - gam_m) - s10_2*l_t);
        prog = sosineq(prog, b(3) - A(3,:)*k_var + s9_3*(V - gam_m) - s10_3*l_t);
        prog = sosineq(prog, b(4) - A(4,:)*k_var + s9_4*(V - gam_m) - s10_4*l_t);
        
        [prog_sol, info] = sossolve(prog, opts);
        
        if info.pinf == 0 && info.dinf == 0 && abs(info.feasratio - 1) <= 0.3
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
    [prog, s10_3] = sossosvar(prog, monomials([t; x], 0:deg_s));
    [prog, s10_4] = sossosvar(prog, monomials([t; x], 0:deg_s));
    
    k = [k1; k2];
    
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
    prog = sosineq(prog, b(1) - A(1,:)*k + s9_1_fix*(V_new - gam) - s10_1*l_t);
    prog = sosineq(prog, b(2) - A(2,:)*k + s9_2_fix*(V_new - gam) - s10_2*l_t);
    prog = sosineq(prog, b(3) - A(3,:)*k + s9_3_fix*(V_new - gam) - s10_3*l_t);
    prog = sosineq(prog, b(4) - A(4,:)*k + s9_4_fix*(V_new - gam) - s10_4*l_t);
    
    % (E.8)
    V_0 = subs(V, t, 0);
    prog = sosineq(prog, -(V_new_0 - gam) + s1*(V_0 - gam));
    
    [prog_sol, info] = sossolve(prog, opts);
    
    if info.pinf == 0 && info.dinf == 0 && abs(info.feasratio - 1) <= 0.3
        V = sosgetsol(prog_sol, V_new);
        fprintf('V-step: V^%d updated.\n', j);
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
