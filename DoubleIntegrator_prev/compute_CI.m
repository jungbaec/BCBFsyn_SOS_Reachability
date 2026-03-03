function CI = compute_CI(X1, X2, k_b, h_b, params)
%
% The controlled invariant set C_I is defined as:
%   C_I = {x : h(phi_b(tau, x)) >= 0 for all tau in [0,T], and h_b(phi_b(T, x)) >= 0}
%
% where phi_b is the flow under backup controller k_b.
%
% Inputs:
%   X1, X2    - Grid 
%   k_b       - Backup controller (function handle)
%   h_b       - Backup set constraint h_b(x) >= 0 (function handle)
%   params    - Parameters struct
%
% Output:
%   CI        - Binary matrix (1 if in C_I, 0 otherwise)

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
        
        % Forward integrate backup flow and check constraints
        for k = 1:Nd+1
            % Check h(phi_b) = -phi_b(1) >= 0
            if phi_b(1) > 0
                in_CI = 0;
                break;
            end
            
            % Integrate 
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