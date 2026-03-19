function CI = compute_TV_CI(X1, X2, k_b_TV, h_b, params)
% C_I on x1-x2 slice (x3=0), time-varying k_b_TV

T = params.T;
Nd = params.N_discretize;
tau_grid = linspace(0, T, Nd+1);

[n_rows, n_cols] = size(X1);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = [X1(i,j); X2(i,j); 0];
        
        [~, phi_b] = ode45(@(tt,xx) fcl_TV_backup(tt, xx, k_b_TV), tau_grid, x, params.ode_opts);
        in_CI = 1;
        for k = 1:size(phi_b,1)
            p = phi_b(k,:)';
            h_val = (p(1)-1.5)^2 + p(2)^2 + p(3)^2 - 0.5^2;
            if h_val < 0
                in_CI = 0; break;
            end
        end
        
        if in_CI && h_b(phi_b(end,:)') < 0
            in_CI = 0;
        end
        
        CI(i,j) = in_CI;
    end
end
end

function dxdt = fcl_TV_backup(tau, x, k_b_TV)
[f, g] = dubins_fg(x);
dxdt = f + g*k_b_TV(tau, x);
end
