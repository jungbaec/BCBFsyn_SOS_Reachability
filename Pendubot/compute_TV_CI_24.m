function CI = compute_TV_CI_24(X2, X4, k_b_TV, h_b, params)
% C_I on x2-x4 slice (x1=0, x3=0), time-varying k_b_TV

T = params.T;
Nd = params.N_discretize;
bds = [params.x1_b; params.x2_b; params.x3_b; params.x4_b];

[n_rows, n_cols] = size(X1);
CI = zeros(n_rows, n_cols);

tau_grid = linspace(0, T, Nd+1);

for i = 1:n_rows
    for j = 1:n_cols
        x = [0; X2(i,j); 0; X4(i,j)];
        
        % Integrate backup flow (ode45)
        [~, phi_b] = ode45(@(tt,xx) fcl_TV_backup(tt, xx, k_b_TV), tau_grid, x, params.ode_opts);
        in_CI = 1;
        for k = 1:size(phi_b,1)
            if any(bds.^2 - phi_b(k,:)'.^2 < 0)
                in_CI = 0; 
                break;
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
[f, g] = pendubot_fg(x);
dxdt = f + g*k_b_TV(tau, x);
end
