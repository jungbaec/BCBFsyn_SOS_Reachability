function v = evaluate_V(x, V_poly)
% Evaluate storage function V at state x (3D)

pvar t x1 x2 x3;
V_at_0 = subs(V_poly, t, 0);
v = double(subs(subs(subs(V_at_0, x1, x(1)), x2, x(2)), x3, x(3)));
end
