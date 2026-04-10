function [P, K, c] = design_backup(params)
% Construct valid backup set - backup controller pair
% for the reduced quadrotor via linearization, LQR, and Lyapunov equation.
%
% Eq. point: x* = 0,  u* = [gn/K; 0]
%
% Backup controller and Backup set:
%   k_b(x) = sat(u* - K_lqr * x,  u_min,  u_max)
%   h_b(x) = c - x'*P*x >= 0

gn = params.gn;
K_ph = params.K_ph;
d0 = params.d0;
d1 = params.d1;
n0 = params.n0;
u2_max = params.u2_max;
bis_tol = 1e-3;

% Eq. point (x_eq is zero vector, u_eq is below)
u_eq = [gn/K_ph; 0];

% Linearized system matrices about eq. point
A = [0  1   0    0;
     0  0   gn   0;
     0  0   0    1;
     0  0  -d0  -d1];

B = [0   0;
     0   0;
     0   0;
     0  n0];

% LQR design 
Q = 10*eye(4);
R = 100*eye(2);
K = lqr(A, B, Q, R);
Acl = A - B*K;

% CTLE
P = lyap(Acl', Q);

% Maximum c to satisfy Cb is subset of Cs
Pinv = inv(P);
bds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];
c1 = (bds.^2) ./ diag(Pinv);

% Maximum c to satisfy Cb is subset of {x: u_min <= -Kx <= u_max}
% K(1,:) = 0 so no need to consider
c2 = u2_max^2 / (K(2,:)*Pinv*K(2,:)');

c3 = 0.8*min([c1; c2]);

% Find maximum c via bisection on [0, c3] such that Cb is subset of 
% {x: Vdot(x) <= 0}, where V(x) = x'*P*x
pvar x1 x2 x3 x4 real;
x = [x1; x2; x3; x4];

% Reduced quadrotor dynamics: dot(x) = f(x) + g(x)*u
% sin(x3) ~= -0.166*x3^3 + x3 approximated
f = [x2; 0; x4; -d0*x3 - d1*x4];
g = [0 0; K_ph*(-0.166*x3^3 + x3) 0; 0 0; 0 n0];
V = x'*P*x;

% Solver option
opts.solver  = 'mosek';
opts.verbose = 0;

% Bisection on c
c_l = 0;
c_h = c3;

while c_h - c_l > bis_tol
    c_m = (c_l + c_h) / 2;

    prog = sosprogram(x);

    % s in Sigma[x]
    [prog, s] = sossosvar(prog, monomials(x, 0:2));
    prog = sosineq(prog, -2*x'*P*(f + g*(u_eq - K*x)) + s*(V - c_m));

    [~, info] = sossolve(prog, opts);
    if info.pinf == 0 && info.dinf == 0 && abs(info.feasratio - 1) <= 0.3
        c_l = c_m;
    else
        c_h = c_m;
    end
end

c = c_l;
fprintf('Final c = %.4f\n', c);