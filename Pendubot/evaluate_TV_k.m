function u = evaluate_TV_k(t_eval, x, k_poly)
% Evaluate controller k at time t_eval, state x
% Input: t_eval, x (4x1), k_poly - SOSTOOLS polynomial
% Output: u = k(t, x)

pvar t x1 x2 x3 x4;
k_at_t = subs(k_poly, t, t_eval);
u = double(subs(subs(subs(subs(k_at_t, x1, x(1)), x2, x(2)), x3, x(3)), x4, x(4)));
end
