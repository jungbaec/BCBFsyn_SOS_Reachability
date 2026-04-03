function eval_fn = build_TV_k_evaluator(k_poly, u_min, u_max)
% Convert SOSTOOLS pvar polynomial k(t,x1,x2) into a fast numeric
% evaluation function.
%
% Usage:
%   eval_fn = build_TV_k_evaluator(k_poly, u_min, u_max);
%   u = eval_fn(t_val, x_vec);  % x_vec = [x1; x2]

target_vars = {'t', 'x1', 'x2'};
[coeffs, degs] = extract_poly(k_poly, target_vars);

eval_fn = @(t_val, x_vec) sat(eval_mono([t_val; x_vec(:)], coeffs, degs), u_min, u_max);
end

function u = sat(u_raw, u_min, u_max)
u = max(u_min, min(u_max, u_raw));
end

function val = eval_mono(v, coeffs, degs)
mono_vals = prod(v' .^ degs, 2);
val = coeffs' * mono_vals;
end

function [coeffs, degs_out] = extract_poly(p, target_vars)
coeffs_raw = p.coefficient;
degmat_raw = p.degmat;
varnames   = p.varname;

n_terms  = length(coeffs_raw);
n_target = length(target_vars);
degs_out = zeros(n_terms, n_target);

for k = 1:length(varnames)
    for j = 1:n_target
        if strcmp(varnames{k}, target_vars{j})
            degs_out(:, j) = degmat_raw(:, k);
            break;
        end
    end
end

coeffs = coeffs_raw(:);
end
