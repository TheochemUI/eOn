eOn builds with rgmin 0.5.0, 0.5.1 and 0.5.2 again. 3.7.0 to 3.9.0 stopped with a compile error there, because they call `rgmin_solver_set_lbfgs_wolfe`, which came with rgmin 0.6.0.
