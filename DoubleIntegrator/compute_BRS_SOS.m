function [V, k, gam, stats] = compute_BRS_SOS(params)
% Implements Algorithm 1 (iterative method) for (sosopt):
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
n_iter = 0;      % number of (gamma-step) iterations of Algorithm 1
n_sdp = 0;       % total number of SDPs solved
gram_max = NaN;  % largest Gram matrix dimension over all SDPs (NaN if unavailable)

%% Solver options
opts.solver  = 'mosek'; % 'sedumi' or 'mosek'
opts.verbose = 0;
fprintf('Starting Algorithm 1 (N_iter = %d)...\n\n', N_iter);

%% Algorithm 1
for j = 1:N_iter
    fprintf('Iteration %d:\n', j);
    n_iter = j;
    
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
        
        % k polynomial (Time-invariant)
        [prog, k_var] = sospolyvar(prog, monomials(x, 0:deg_k), 'wscoeff');
        
        % s2, s3 in Sigma[t,x]
        [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        [prog, s3] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        
        % (s4 - eps) in Sigma[x] 
        [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s4 - eps_sos);
        
        % (s5 - eps) in Sigma[x]
        [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
        prog = sosineq(prog, s5 - eps_sos);
        
        % s6, s7 in Sigma[t,x]  
        [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        [prog, s7] = sossosvar(prog, monomials([t; x], 0:deg_s/2));

        % s8 in Sigma[x] 
        [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s/2));
        
        % s9_i, s10_i in Sigma[t,x] 
        [prog, s9_1] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        [prog, s9_2] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
        
        % (B.2) Dissipation
        Vdot = pdVpdt + pdVpdx*(f + g*k_var);
        prog = sosineq(prog, -Vdot - s2*l_t + s3*(V - gam_m));
        
        % (B.3) 
        prog = sosineq(prog, s4*h_b + V_T1 - gam_m);
        
        % (B.4) 
        prog = sosineq(prog, s5*h + V_0 - gam_m);
        
        % (B.5) 
        prog = sosineq(prog, -(V_0 - gam_m) - s6*l_t + s7*(V - gam_m));

        % (B.6)
        prog = sosineq(prog, -(V_0 - gam_m) - s8*h_b);

        % (B.7) Control bounds
        prog = sosineq(prog, b(1) - A(1)*k_var + s9_1*(V - gam_m) - s10_1*l_t);
        prog = sosineq(prog, b(2) - A(2)*k_var + s9_2*(V - gam_m) - s10_2*l_t);
        
        [prog_sol, info] = sossolve(prog, opts);
        n_sdp = n_sdp + 1;  gram_max = max(gram_max, gram_size(prog_sol));
        
        is_pinf = info.pinf;
        is_dinf = info.dinf;
        feasrat = info.feasratio;
        if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.4 % Feasible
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
    % Decision variables: V_new, s1, s2, s4, s5, s6, s8, s10_i
    
    prog = sosprogram([t; x]);
    
    % V polynomial
    [prog, V_new] = sospolyvar(prog, monomials([t; x], 0:deg_V), 'wscoeff');

    % s1 in Sigma[x]
    [prog, s1] = sossosvar(prog, monomials(x, 0:deg_s/2));

    % s2 in Sigma[t,x]
    [prog, s2] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
    
    % (s4 - eps) in Sigma[x] 
    [prog, s4] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s4 - eps_sos);
    
    % (s5 - eps) in Sigma[x]
    [prog, s5] = sospolyvar(prog, monomials(x, 0:deg_s), 'wscoeff');
    prog = sosineq(prog, s5 - eps_sos);
    
    % s6 in Sigma[t,x]
    [prog, s6] = sossosvar(prog, monomials([t; x], 0:deg_s/2));

    % s8 in Sigma[x]
    [prog, s8] = sossosvar(prog, monomials(x, 0:deg_s/2));

    % s10_i in Sigma[t,x]
    [prog, s10_1] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
    [prog, s10_2] = sossosvar(prog, monomials([t; x], 0:deg_s/2));
    
    % (B.2) Dissipation 
    pdV_newpdt = diff(V_new, t);
    pdV_newpdx = [diff(V_new, x1) diff(V_new, x2)];
    V_newdot = pdV_newpdt + pdV_newpdx*(f + g*k);
    prog = sosineq(prog, -V_newdot - s2*l_t + s3_fix*(V_new - gam));
    
    % (B.3) 
    V_new_T1 = subs(V_new, t, T1);
    prog = sosineq(prog, s4*h_b + V_new_T1 - gam);
    
    % (B.4) 
    V_new_0 = subs(V_new, t, 0);
    prog = sosineq(prog, s5*h + V_new_0 - gam);
    
    % (B.5) 
    prog = sosineq(prog, -(V_new_0 - gam) - s6*l_t + s7_fix*(V_new - gam));

    % (B.6)
    prog = sosineq(prog, -(V_new_0 - gam) - s8*h_b);
    
    % (B.7) Control bounds 
    prog = sosineq(prog, b(1) - A(1)*k + s9_1_fix*(V_new - gam) - s10_1*l_t);
    prog = sosineq(prog, b(2) - A(2)*k + s9_2_fix*(V_new - gam) - s10_2*l_t);
    
    % (B.8)
    V_0 = subs(V, t, 0);
    prog = sosineq(prog, -(V_new_0 - gam) + s1*(V_0 - gam));
    
    [prog_sol, info] = sossolve(prog, opts);
    n_sdp = n_sdp + 1;  gram_max = max(gram_max, gram_size(prog_sol));
    
    is_pinf = info.pinf;
    is_dinf = info.dinf;
    feasrat = info.feasratio;
    if is_pinf == 0 && is_dinf == 0 && abs(feasrat - 1) <= 0.4 % Feasible
        V = sosgetsol(prog_sol, V_new);
        fprintf('V-step: V^%d updated\n', j);
    else
        fprintf('V-step: infeasible, stopping iterations.\n');
        break;
    end
    fprintf('\n');
end

stats.n_iter = n_iter;
stats.n_sdp = n_sdp;
stats.gram_max = gram_max;
fprintf('Algorithm 1 complete.\n');
fprintf('List of gamma values = \n');
disp(gam_list);
end

function g = gram_size(prog)
% Largest Gram matrix dimension of a solved SOSTOOLS program.
% Reads the monomial bases of the SOS variables (prog.var) and of the
% Gram matrices added for SOS constraints (prog.extravar).
% Returns NaN if these internal fields are not available in the installed
% SOSTOOLS version (then read the PSD block sizes from the MOSEK log with
% opts.verbose = 1).
g = NaN;
try
    sz = [];
    if isfield(prog,'extravar') && isfield(prog.extravar,'Z')
        sz = [sz, cellfun(@(z) size(z,1), prog.extravar.Z)];
    end
    if isfield(prog,'var') && isfield(prog.var,'Z') && isfield(prog.var,'type')
        is_sos = strcmp(prog.var.type, 'sos');
        sz = [sz, cellfun(@(z) size(z,1), prog.var.Z(is_sos))];
    end
    if ~isempty(sz), g = max(sz); end
catch
end
end
