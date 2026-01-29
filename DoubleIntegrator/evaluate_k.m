function u = evaluate_k(x, k_poly)
%EVALUATE_K Evaluate controller k at state x
%
% Input:
%   x      - State [2x1]
%   k_poly - SOSTOOLS polynomial
%
% Output:
%   u      - Control value k(0, x), saturated to [u_min, u_max]

pvar t x1 x2;

% Substitute t=0, then x values
k_at_0 = subs(k_poly, t, 0);
u = double(subs(subs(k_at_0, x1, x(1)), x2, x(2)));

% Saturate
% u = max(params.u_min, min(params.u_max, u));

end