function CI = compute_CI_orig(X1, X2, params)
% Controlled invariant set for ORIGINAL backup set (split constraints)
%
% Backup set: C_B = {x : -x1 >= 0, -x2 >= 0}
% Backup controller: k_b = -1

T = params.T;
Nd = params.N_discretize;
Delta = T/Nd;

k_b = -1;

[n_rows, n_cols] = size(X1);
CI = zeros(n_rows, n_cols);

for i = 1:n_rows
    for j = 1:n_cols
        x = [X1(i,j); X2(i,j)];
        phi_b = x;
        in_CI = 1;
        
        % Forward integrate backup flow and check constraints
        for k = 1:Nd+1
            % Check h(phi_b) = -phi_b(1) >= 0
            if phi_b(1) > 0
                in_CI = 0;
                break;
            end
            
            % Integrate 
            if k <= Nd
                phi_b = phi_b + Delta*[phi_b(2); k_b];
            end
        end
        
        % Check backup set at terminal time
        if in_CI
            if phi_b(1) > 0 || phi_b(2) > 0
                in_CI = 0;
            end
        end
        
        CI(i,j) = in_CI;
    end
end

end