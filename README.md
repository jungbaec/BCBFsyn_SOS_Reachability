# bCBF_BRS_comparison

1) Example of Double Integrator in "Safety-Critical Control with Bounded Inputs:  A Closed-Form Solution for Backup Control Barrier Functions".

Input constraint U = [-1, 1], safe set C_S = {x : -x1 >= 0}, backup set C_B = {x : -x1 >= 0, -x2 >= 0}, primary controller k_p = 1, backup controller k_b = -1.

# Update (2/19): Revised the code to use the time-varying controller as corresponding backup controller of BRS (as a backup set).

# Update (3/3): Updated the overleaf document (main.tex) and also updated the corresponding codes. Previous works on double integrator is seperated in DoubleIntegrator_prev folder.

# Update (3/6): Updated the pendubot simulation codes. This need to be double checked.
# Update (3/7): Updated the double integrator codes and plots to add different initial point case.(previous: x_0 = [-2; 0.5], additional: x_0 = [-2.5; -0.5])


