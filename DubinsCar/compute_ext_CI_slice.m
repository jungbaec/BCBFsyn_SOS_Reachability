function CI = compute_ext_CI_slice(XA, XB, build_x, k_b, k_BRS, params)
% Compute extended controlled invariant set C_I^e on an arbitrary 2D slice.
%
% Inputs:
%   XA, XB   - meshgrid arrays for the two plotted axes
%   build_x  - function handle: x3d = build_x(a, b) builds [x1;x2;x3]
%              e.g. @(a,b)[a;b;0] for x1-x2 slice with x3=0
%   k_b      - backup controller
%   k_BRS    - BRS controller: u = k_BRS(tau, x)
%   params   - parameter struct
%
% Extended backup policy:
%   if h_b(x) >= 0:  k_b(x)
%   else:            k_BRS(tau, x)

T = params.T;
Nd = params.N_discretize;
c = params.c;
tau_grid = linspace(0, T, Nd+1);

[n_rows, n_cols] = size(XA);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = build_x(XA(i,j), XB(i,j));
        
        [~, phi_e] = ode45(@(tt,xx) fcl_ext(tt, xx, k_b, k_BRS, c), ...
            tau_grid, x, params.ode_opts);
        in_CI = 1;
        for kk = 1:size(phi_e,1)
            p = phi_e(kk,:)';
            h_val = (p(1)-1.5)^2 + p(2)^2 + p(3)^2 - 0.5^2;
            if h_val < 0
                in_CI = 0; break;
            end
        end
        
        if in_CI
            p_T = phi_e(end,:)';
            if (c - p_T'*p_T) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end
end

function dxdt = fcl_ext(tau, x, k_b, k_BRS, c)
[f, g] = dubins_fg(x);
if (c - x'*x) >= 0
    u = k_b(x);
else
    u = k_BRS(tau, x);
end
dxdt = f + g*u;
end
