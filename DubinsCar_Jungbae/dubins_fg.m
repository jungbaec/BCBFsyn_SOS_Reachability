function [f, g] = dubins_fg(x)
% Dubin's car polynomial dynamics (Yin et al. 2021 Sec 5.1)
% x = [x1; x2; x3], dot(x) = f(x) + g(x)*u, u = [u1; u2] in [-1,1]^2
%
% x1_dot = u1
% x2_dot = u2
% x3_dot = x2*u1 - x1*u2

x1 = x(1); x2 = x(2); x3 = x(3);

f = [0; 0; 0];
g = [1 0; 0 1; x2 -x1];
end
