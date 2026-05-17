# bCBF_BRS_comparison

1) Example of Double Integrator in "Safety-Critical Control with Bounded Inputs:  A Closed-Form Solution for Backup Control Barrier Functions".

Input constraint U = [-1, 1], safe set C_S = {x : -x1 >= 0}, backup set C_B = {x : -x1 >= 0, -x2 >= 0}, primary controller k_p = 1, backup controller k_b = -1.

2) Example of Dubin's car example with obstacle in Section 5.1.1 of "Backward reachability for polynomial systems on a finite horizon”. (Arxiv version)
3) Quadrotor example in Section V-D of "Backward reachability for polynomial systems on a finite horizon” (TAC version)

# Update (3/12): Updated the pendubot codes to use the mosek. To use the mosek as SDP solver and to not get error by calling MATLAB quadprog, there might be some several ways, but what I did is to ensure MATLAB builtin quadprog is used over MOSEK's version to avoid shadowing. Execute below in MATLAB command window:
addpath(fullfile(matlabroot,'toolbox','optim','optim'), '-begin');
rehash;
# Update (3/19): Uploaded the dubin's car codes. Added terminal condition on computing BRS via SOS when V-step is infeasible. Changed gamma-step bisection to use the previous gamma value since second iteration.
# Update (3/25): Revised the code based on the idea what Shima suggested in the draft. Previous work on using BRS (approximation) as a backup set with double integrator is sperated in DoubleIntegrator_prev folder. 
# Update (3/26~): Keep revising... (3/27): Revised dubin's car code. Removed titles from plots
# Update (4/2): Seperated the code based on Shima's suggestion and what I was originally intended. Dubin's car need more work on to find valid V^0 (because now the SOS optimization problem itself become more hard to solve with additional constraints.)
# Update (4/9): Added flows on doubleintegrator plots. Updated ReducedQuadrotor example.
# Update (4/22): Updated code for better plots.
# Update (5/16): Updated code for better visualization of plots.

