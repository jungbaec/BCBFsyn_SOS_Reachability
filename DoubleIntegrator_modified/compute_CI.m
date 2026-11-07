function CI = compute_CI(X1, X2, k_b, h_b, params)
% Controlled invariant set for original backup set
%
% Inputs:
%   k_b  - Backup controller (function handle)
%   h_b  - Backup set constraint (function handle): h_b(x) >= 0

T = params.T;
Nd = params.N_discretize;
Delta = T/Nd;

[n_rows, n_cols] = size(X1);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = [X1(i,j); X2(i,j)];
        phi_b = x;
        in_CI = 1;
        
        for k = 1:Nd+1
            if phi_b(1) > 0
                in_CI = 0;
                break;
            end
            
            if k <= Nd
                u_b = k_b(phi_b);
                phi_b = phi_b + Delta*[phi_b(2); u_b];
            end
        end
        
        % Check backup set at terminal time
        if in_CI
            if h_b(phi_b) < 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end

end
