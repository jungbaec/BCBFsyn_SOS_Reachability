function in_CI = compute_CI_points(Xs, k_bk, h_term, params)
% Membership of sample points in an implicit controlled invariant set.
% Used for the Monte Carlo volume ratios in Table I.
%
% Xs     - 4 x N sample points
% k_bk   - backup controller used for the flow (function handle)
%          original: k_b,   proposed: k_BRS (= k_e = sat_U(k))
% h_term - terminal set function, terminal set = {x : h_term(x) >= 0}
%          original: h_b,   proposed: h_BRS = gam - V(0,x)
%
% Same membership test as compute_CI_slice / compute_ext_CI_slice:
% the flow stays in the box C_S on the grid over [0,T] and ends in the
% terminal set.

T = params.T;
Nd = params.N_discretize;
tau_grid = linspace(0, T, Nd+1);
bounds = [params.x1_max; params.x2_max; params.x3_max; params.x4_max];

N = size(Xs, 2);
in_CI = false(1, N);

for i = 1:N   % replace by parfor to speed up
    [~, phi] = ode45(@(tt,xx) fcl(xx, k_bk), tau_grid, Xs(:,i), params.ode_opts);
    if all(all(abs(phi') <= bounds)) && h_term(phi(end,:)') >= 0
        in_CI(i) = true;
    end
end
end

function dxdt = fcl(x, k_bk)
[f, g] = quadrotor_fg(x);
dxdt = f + g*k_bk(x);
end
