function CI = compute_ext_CI_slice(X_a, X_b, slice_dims, ...
    k_b, k_BRS, h_b, h_BRS, params)
% Compute extended controlled invariant set C_I^e on a 2D slice grid.
%
% slice_dims: [da, db], indices of the two varying dimensions
% Non-varying dimensions are fixed at 0.
%
% Extended backup controller k_e(x):
%   if h_b(x) >= 0:  k_b(x)
%   else:            k_BRS(x)

T = params.T;
Nd = params.N_discretize;
tau_grid = linspace(0, T, Nd+1);
bounds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];

[n1, n2] = size(X_a);
CI = zeros(n1, n2);

for i = 1:n1
    for j = 1:n2
        x = zeros(4,1);
        x(slice_dims(1)) = X_a(i,j);
        x(slice_dims(2)) = X_b(i,j);
        
        [~, phi_e] = ode45(@(tt,xx) fcl_ext(xx, k_b, k_BRS, h_b), ...
            tau_grid, x, params.ode_opts);
        in_CI = 1;
        
        for kk = 1:size(phi_e,1)
            p = phi_e(kk,:)';
            if any(abs(p) > bounds)
                in_CI = 0; break;
            end
        end
        
        if in_CI
            p_T = phi_e(end,:)';
            if h_BRS(p_T) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end
end

function dxdt = fcl_ext(x, k_b, k_BRS, h_b)
[f, g] = quadrotor_fg(x);
if h_b(x) >= 0
    u = k_b(x);
else
    u = k_BRS(x);
end
dxdt = f + g*u;
end
