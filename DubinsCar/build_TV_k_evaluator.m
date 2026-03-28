function eval_fn = build_TV_k_evaluator(k1_poly, k2_poly, u_min, u_max)
% Convert SOSTOOLS pvar polynomials k1(t,x), k2(t,x) into a fast
% numeric evaluation function.
%
% Usage:
%   eval_fn = build_TV_k_evaluator(k1_poly, k2_poly);
%   u = eval_fn(t_val, x_vec);  % x_vec = [x1; x2; x3]
%
% Extracts monomial coefficients once from pvar fields, then evaluates
% via numeric array operations — orders of magnitude faster than subs().

target_vars = {'t', 'x1', 'x2', 'x3'};

[c1, d1] = extract_poly(k1_poly, target_vars);
[c2, d2] = extract_poly(k2_poly, target_vars);

eval_fn = @(t_val, x_vec) sat([eval_mono([t_val; x_vec(:)], c1, d1); eval_mono([t_val; x_vec(:)], c2, d2)], u_min, u_max);
end

function u = sat(u_raw, u_min, u_max)
u = max(u_min, min(u_max, u_raw));
end

function val = eval_mono(v, coeffs, degs)
mono_vals = prod(v' .^ degs, 2);
val = coeffs' * mono_vals;
end

function [coeffs, degs_out] = extract_poly(p, target_vars)
% Extract coefficients and reorder degree matrix to match target_vars.
% Uses pvar object fields: .coefficient, .degmat, .varname

coeffs_raw = p.coefficient;
degmat_raw = p.degmat;
varnames   = p.varname;   % cell array of char

n_terms = length(coeffs_raw);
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
