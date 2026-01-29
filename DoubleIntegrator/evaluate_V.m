function v = evaluate_V(x, V_poly)
% Evaluate storage function V at state x
%
% Input:
%   x      - State [2x1]
%   V_poly - SOSTOOLS polynomial
%
% Output:
%   v      - Value V(0, x) 

pvar t x1 x2;

% Substitute t=0, then x values
V_at_0 = subs(V_poly, t, 0);
v = double(subs(subs(V_at_0, x1, x(1)), x2, x(2)));

end

