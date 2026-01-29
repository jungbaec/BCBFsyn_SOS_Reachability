# bCBF_BRS_comparison

Example of Double Integrator in "Safety-Critical Control with Bounded Inputs:  A Closed-Form Solution for Backup Control Barrier Functions".

Input constraint U = [-1, 1], safe set C_S = {x : -x1 >= 0}, backup set C_B = {x : -x1 >= 0, -x2 >= 0}, primary controller k_p = 1, backup controller k_b = -1.

At the beginning, I gave h_b(x) = min(-x1, -x2), but to make SOS optimization problem. h_b must be polynomial. Thus, I solved this by looking at C_B = {x: -x1 >= 0} and {x: -x2 >= 0}.

This code is not the final one. I would appreciate for any feedback.
