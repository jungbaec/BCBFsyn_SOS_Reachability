function CI = compute_ext_CI(X1, X2, X3, k_b, k_BRS, h_b, h_BRS, params)
% Compute extended controlled invariant set C_I^e on a 3D grid.
% "Previous" formulation: Omega^V_{0,gamma} as backup set
%
% Inputs:
%   k_b    - Original backup controller (function handle)
%   k_BRS  - Time-invariant BRS controller (function handle)
%   h_b    - Original backup set (function handle): for switching
%   h_BRS  - BRS backup set (function handle): gam - V(0,x) >= 0
%
% Extended backup controller k_e(x):
%   if h_b(x) >= 0:  k_b(x)
%   else:            k_BRS(x)

T = params.T;
Nd = params.N_discretize;
tau_grid = linspace(0, T, Nd+1);

[n1, n2, n3] = size(X1);
CI = zeros(n1, n2, n3);

for i = 1:n1
    for j = 1:n2
        for k = 1:n3
            x = [X1(i,j,k); X2(i,j,k); X3(i,j,k)];
            
            [~, phi_e] = ode45(@(tt,xx) fcl_ext(xx, k_b, k_BRS, h_b), ...
                tau_grid, x, params.ode_opts);
            in_CI = 1;
            for kk = 1:size(phi_e,1)
                p = phi_e(kk,:)';
                h_val = (p(1)-1.5)^2 + p(2)^2 + p(3)^2 - 0.5^2;
                if h_val < 0
                    in_CI = 0; break;
                end
            end
            
            % Terminal: phi_e(T) in Omega^V_{0,gam}
            if in_CI
                p_T = phi_e(end,:)';
                if h_BRS(p_T) < 0
                    in_CI = 0;
                end
            end
            
            CI(i,j,k) = in_CI;
        end
    end
end
end

function dxdt = fcl_ext(x, k_b, k_BRS, h_b)
[f, g] = dubins_fg(x);
if h_b(x) >= 0
    u = k_b(x);
else
    u = k_BRS(x);
end
dxdt = f + g*u;
end
