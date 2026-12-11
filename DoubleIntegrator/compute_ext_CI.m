function CI = compute_ext_CI(X1, X2, k_BRS, h_BRS, params)
% Extended implicit safe set C_I^e for the double integrator
%
% Inputs:
%   k_BRS  - extended backup controller k_e(x) = sat_U(k(x)) (function handle)
%   h_BRS  - enlarged backup set (function handle): gam - V(0,x) >= 0

T = params.T;
Nd = params.N_discretize;
Delta = T/Nd;

[n_rows, n_cols] = size(X1);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = [X1(i,j); X2(i,j)];
        phi_e = x;
        in_CI = 1;
        
        for k = 1:Nd+1
            if phi_e(1) > 0
                in_CI = 0;
                break;
            end
            
            if k <= Nd
                k_e = k_BRS(phi_e);
                phi_e = phi_e + Delta*[phi_e(2); k_e];
            end
        end
        
        % Terminal: phi_e(T) in Omega^V_{0,gam}
        if in_CI
            if h_BRS(phi_e) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end
end
