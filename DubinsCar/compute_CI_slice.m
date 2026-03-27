function CI = compute_CI_slice(XA, XB, build_x, k_b, params)
% Compute controlled invariant set C_I on an arbitrary 2D slice.
%
% Inputs:
%   XA, XB   - meshgrid arrays for the two plotted axes
%   build_x  - function handle: x3d = build_x(a, b) builds [x1;x2;x3]
%              e.g. @(a,b)[a;b;0] for x1-x2 slice with x3=0
%   k_b      - backup controller
%   params   - parameter struct
%
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup set: h_b(x) = c - x'x >= 0

T = params.T;
Nd = params.N_discretize;
c = params.c;
tau_grid = linspace(0, T, Nd+1);

[n_rows, n_cols] = size(XA);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = build_x(XA(i,j), XB(i,j));
        
        [~, phi_b] = ode45(@(tt,xx) fcl_backup(xx, k_b), tau_grid, x, params.ode_opts);
        in_CI = 1;
        for kk = 1:size(phi_b,1)
            p = phi_b(kk,:)';
            h_val = (p(1)-1.5)^2 + p(2)^2 + p(3)^2 - 0.5^2;
            if h_val < 0
                in_CI = 0; break;
            end
        end
        
        if in_CI
            p_T = phi_b(end,:)';
            if (c - p_T'*p_T) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end
end

function dxdt = fcl_backup(x, k_b)
[f, g] = dubins_fg(x);
dxdt = f + g*k_b(x);
end
