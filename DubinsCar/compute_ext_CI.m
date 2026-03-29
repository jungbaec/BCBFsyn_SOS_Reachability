function CI = compute_ext_CI(X1, X2, X3, k_b, k_BRS, params)
% Compute extended controlled invariant set C_I^e on a 3D grid.
%
% Inputs:
%   X1, X2, X3 - 3D meshgrid arrays
%   k_b        - backup controller
%   k_BRS      - BRS controller: u = k_BRS(tau, x)
%   params     - parameter struct
%
% Output:
%   CI - 3D array, 1 if point is in C_I^e, 0 otherwise
%
% Extended backup policy:
%   if h_b(x) >= 0:  k_b(x)
%   else:            k_BRS(tau, x)

T = params.T;
Nd = params.N_discretize;
c = params.c;
tau_grid = linspace(0, T, Nd+1);

[n1, n2, n3] = size(X1);
CI = zeros(n1, n2, n3);

for i = 1:n1
    for j = 1:n2
        for k = 1:n3
            x = [X1(i,j,k); X2(i,j,k); X3(i,j,k)];
            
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
            
            CI(i,j,k) = in_CI;
        end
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
