function CI = compute_ext_CI(X1, X2, k_b, k_BRS, h_b, h_BRS, params)
% Extended C_I^e for double integrator — "Previous" formulation
%
% Inputs:
%   k_b      - Original backup controller (function handle)
%   k_b_BRS  - Time-invariant BRS controller (function handle)
%   h_b      - Original backup set (function handle): for switching
%   h_b_BRS  - BRS backup set (function handle): gam - V(0,x) >= 0
%
% Extended backup controller k_e(x)
%   if h_b(x) >= 0:  k_b(x)
%   else:            k_b_BRS(x)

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
                if h_b(phi_e) >= 0
                    k_e = k_b(phi_e);
                else
                    k_e = k_BRS(phi_e);
                end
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
