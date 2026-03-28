function eval_fn = build_V_evaluator(V_poly)
% Convert SOSTOOLS pvar polynomial V(t,x) into a fast numeric
% evaluation function at t=0.
%
% Usage:
%   eval_fn = build_V_evaluator(V_poly);
%   val = eval_fn(x_vec);  % x_vec = [x1; x2; x3]
%
% Substitutes t=0 once (symbolic), then extracts coefficients for
% pure numeric evaluation.

pvar t;

% Substitute t=0 once (only symbolic operation)
V_at_0 = subs(V_poly, t, 0);

target_vars = {'x1', 'x2', 'x3'};
[coeffs, degs] = extract_poly(V_at_0, target_vars);

eval_fn = @(x_vec) eval_mono(x_vec(:), coeffs, degs);
end

function val = eval_mono(v, coeffs, degs)
mono_vals = prod(v' .^ degs, 2);
val = coeffs' * mono_vals;
end

function [coeffs, degs_out] = extract_poly(p, target_vars)
% Extract coefficients and reorder degree matrix to match target_vars.

coeffs_raw = p.coefficient;
degmat_raw = p.degmat;
varnames   = p.varname;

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
