# bCBF_BRS_comparison

Example of Double Integrator in "Safety-Critical Control with Bounded Inputs:  A Closed-Form Solution for Backup Control Barrier Functions".

Input constraint U = [-1, 1], safe set C_S = {x : -x1 >= 0}, backup set C_B = {x : -x1 >= 0, -x2 >= 0}, primary controller k_p = 1, backup controller k_b = -1.

At the beginning, I gave h_b(x) = min(-x1, -x2), but to make SOS optimization problem. h_b must be polynomial. Thus, I solved this by looking at C_B = {x: -x1 >= 0} and {x: -x2 >= 0}.

Now the code at least works. I would appreciate for any feedback.

# Note: In this example, C_B is not the closed region, so exactly comparing the area of backup set(C_B) and controlled invariant set(C_I) between original v.s. BRS is not clear, but at least you can see how the code works.

# It would be also good to make code with another example with more complex dynamics (e.g., quadrotor...) (but with original C_B as closed region example!), but before that, I want to get some feedback.
