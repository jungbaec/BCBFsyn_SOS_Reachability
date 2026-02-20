function u = evaluate_TV_k(t_eval, x, k_poly)
% Evaluate controller k at time t_eval, state x
%
% Input:
%   t_eval - time
%   x      - State 
%   k_poly - SOSTOOLS polynomial
%
% Output:
%   u      - Control value k(t, x)

pvar t x1 x2;

% Substitute t, x values
k_at_t = subs(k_poly, t, t_eval);
u = double(subs(subs(k_at_t, x1, x(1)), x2, x(2)));

end