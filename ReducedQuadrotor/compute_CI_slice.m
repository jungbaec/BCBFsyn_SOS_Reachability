function CI = compute_CI_slice(X_a, X_b, slice_dims, k_b, params)
% Compute controlled invariant set C_I on a 2D slice grid.
%
% slice_dims: [da, db], indices of the two varying dimensions
% Non-varying dimensions are fixed at 0.

T = params.T;
Nd = params.N_discretize;
c = params.c;
P = params.P;
tau_grid = linspace(0, T, Nd+1);
bounds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];

[n1, n2] = size(X_a);
CI = zeros(n1, n2);

for i = 1:n1
    for j = 1:n2
        x = zeros(4,1);
        x(slice_dims(1)) = X_a(i,j);
        x(slice_dims(2)) = X_b(i,j);
        
        [~, phi_b] = ode45(@(tt,xx) fcl_backup(xx, k_b), ...
            tau_grid, x, params.ode_opts);
        in_CI = 1;
        
        for kk = 1:size(phi_b,1)
            p = phi_b(kk,:)';
            if any(abs(p) > bounds)
                in_CI = 0; break;
            end
        end
        
        if in_CI
            p_T = phi_b(end,:)';
            if (c - p_T'*P*p_T) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end
end

function dxdt = fcl_backup(x, k_b)
[f, g] = quadrotor_fg(x);
dxdt = f + g*k_b(x);
end
