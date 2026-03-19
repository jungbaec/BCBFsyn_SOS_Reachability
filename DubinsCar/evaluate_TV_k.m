function u = evaluate_TV_k(t_eval, x, k1_poly, k2_poly)
% Evaluate controller [k1; k2] at time t_eval, state x (3D)

pvar t x1 x2 x3;
k1_at_t = subs(k1_poly, t, t_eval);
k2_at_t = subs(k2_poly, t, t_eval);
u1 = double(subs(subs(subs(k1_at_t, x1, x(1)), x2, x(2)), x3, x(3)));
u2 = double(subs(subs(subs(k2_at_t, x1, x(1)), x2, x(2)), x3, x(3)));
u = [u1; u2];
end
