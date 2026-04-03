function CI = compute_CI(X1, X2, X3, k_b, params)
% Compute controlled invariant set C_I on a 3D grid.
%
% Inputs:
%   X1, X2, X3 - 3D meshgrid arrays
%   k_b        - backup controller
%   params     - parameter struct
%
% Output:
%   CI - 3D array, 1 if point is in C_I, 0 otherwise
%
% Safe set: h(x) = (x1-1.5)^2 + x2^2 + x3^2 - 0.25 >= 0
% Backup set: h_b(x) = c - x'x >= 0

T = params.T;
Nd = params.N_discretize;
c = params.c;
tau_grid = linspace(0, T, Nd+1);

[n1, n2, n3] = size(X1);
CI = zeros(n1, n2, n3);

for i = 1:n1
    for j = 1:n2
        for k = 1:n3
            x = [X1(i,j,k); X2(i,j,k); X3(i,j,k)];
            
            [~, phi_b] = ode45(@(tt,xx) fcl_backup(xx, k_b), tau_grid, x, params.ode_opts);
            in_CI = 1;
            for kk = 1:size(phi_b,1)
                p = phi_b(kk,:)';
                h_val = (p(1)-1.5)^2 + p(2)^2 + p(3)^2 - 0.5^2;
                if h_val < 0
                    in_CI = 0; break;
                end
            end
            
            if in_CI
                p_T = phi_b(end,:)';
                if (c - p_T'*p_T) < 0
                    in_CI = 0;
                end
            end
            
            CI(i,j,k) = in_CI;
        end
    end
end
end

function dxdt = fcl_backup(x, k_b)
[f, g] = dubins_fg(x);
dxdt = f + g*k_b(x);
end
