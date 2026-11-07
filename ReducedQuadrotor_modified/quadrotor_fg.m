function [f, g] = quadrotor_fg(x)
% Reduced quadrotor polynomial dynamics (Yin et al. 2021 Sec V-D)
% Vertical states (x2, x4 in original) removed.
%
% State: x = [x1; x2; x3; x4]
%   x1 = horizontal position (m)
%   x2 = horizontal velocity (m/s)
%   x3 = roll angle (rad)
%   x4 = roll velocity (rad/s)
%
% dot(x) = f(x) + g(x)*u,  u = [u1; u2]
%
% Dynamics:
%   x1_dot = x2
%   x2_dot = u1 * K * p(x3)     [p = poly approx of sin]
%   x3_dot = x4
%   x4_dot = -d0*x3 - d1*x4 + n0*u2
%
% Parameters from Yin et al. 2021:
%   K = 0.89/1.4,  d0 = 70,  d1 = 17,  n0 = 55,  gn = 9.8
%   sin(x3) ~ -0.166*x3^3 + x3

K_ph  = 0.89/1.4;
d0 = 70;
d1 = 17;
n0 = 55;

x1 = x(1); x2 = x(2); x3 = x(3); x4 = x(4);

f = [x2; 0; x4; -d0*x3 - d1*x4];
g = [0 0; K_ph*(-0.166*x3^3 + x3) 0; 0 0; 0 n0];
end
