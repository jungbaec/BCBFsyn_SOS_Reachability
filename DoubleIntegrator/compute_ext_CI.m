function CI = compute_ext_CI(X1, X2, k_BRS, params)
% Extended C_I^e for double integrator
%
% Backup set: C_B = {x : -x1 >= 0, -x2 >= 0} (handled internally)
% Backup controller: k_b = -1
%
% Extended backup controller k_e(tau, x): (Here, 0 <= tau <= T <= T1)
%   if x in C_B:  k_b
%   else:         k_BRS(tau, x)
%
% C_I^e = {x : phi_e(tau) in C_S for tau in [0,T], and phi_e(T) in C_B}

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
            tau_k = (k-1) * Delta;
            
            % Check h(phi_b) = -phi_b(1) >= 0
            if phi_b(1) > 0
                in_CI = 0;
                break;
            end
            
            % Integrate with extended backup controller
            if k <= Nd
                if phi_b(1) <= 0 && phi_b(2) <= 0
                    k_e = k_b;
                else
                    k_e = k_BRS(tau_k, phi_b);
                end
                phi_b = phi_b + Delta*[phi_b(2); k_e];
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
