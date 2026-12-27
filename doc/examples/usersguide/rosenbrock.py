##############################################################################
#
# Copyright (c) 2003-2026 by the esys.escript Group
# https://github.com/LutzGross/esys-escript.github.io
#
# Primary Business: Queensland, Australia
# Licensed under the Apache License, version 2.0
# http://www.apache.org/licenses/LICENSE-2.0
#
##############################################################################

__copyright__ = """Copyright (c) 2003-2026 by the esys.escript Group
https://github.com/LutzGross/esys-escript.github.io
Primary Business: Queensland, Australia"""
__license__ = """Licensed under the Apache License, version 2.0
http://www.apache.org/licenses/LICENSE-2.0"""
__url__ = "https://github.com/LutzGross/esys-escript.github.io"

"""

This example illustrates the use of the esys.escript.minimizers. The example
is minimization of the Rosenbrock function which is commonly used test problem
for optimization:

   F(m) = sum_i 100 * (m[i+1] - m[i]**2)**2 + (1 - m[i])**2

The cost function returns its value as two terms, the 'valley' term
sum_i 100 * (m[i+1] - m[i]**2)**2 and the 'distance' term sum_i (1 - m[i])**2.
The minimizer uses their sum as the value of F and makes the terms available
in the callback function and after the minimization.

The function is minimized with the L-BFGS method (MinimizerLBFGS) and the
nonlinear conjugate gradient method (MinimizerNLCG). The convergence history
of each is plotted into rosenhistory_lbfgs.png and rosenhistory_nlcg.png.

"""


from esys.escript.minimizer import MinimizerLBFGS, MinimizerNLCG, CostFunction
import numpy as np
from scipy.optimize import rosen_der, rosen_hess
import logging
import matplotlib
# For interactive use, you can comment out this line
matplotlib.use('agg')

mylogger = logging.getLogger('esys')
mylogger.setLevel(logging.DEBUG)


# This defines the cost function to be minimized
class RosenFunc(CostFunction):
    def __init__(self, N=4):
        super().__init__()
        self.N = N

    def getDualProduct(self,  m, g):
        """
        returns the dot product of gradient g with solution vector m:
        """
        return np.dot(g, m)

    def getArguments(self, m):
        """
        return precalculated values for current approximation m. Here nothing is returned:
        """
        return None,

    def getValue(self, m, *args):
        """
        returns the value of the cost function as the two terms (valley, distance).
        The minimizer uses their sum as the value of the cost function.
        """
        valley = np.sum(100. * (m[1:] - m[:-1] ** 2) ** 2)
        distance = np.sum((1. - m[:-1]) ** 2)
        return valley, distance

    def getGradient(self, m, *args):
        """
        returns the gradient of the cost function:
        """
        return rosen_der(m)

    def getInverseHessianApproximation(self, r, m, *args, initializeHessian=False):
        """
        returns a vector of an approximation of the Hessian inverse at m for vector r.
        The approximation must be positive definite (PD) so that the search direction
        is a descent direction. The Hessian of the Rosenbrock function is indefinite
        away from the minimum, so it is made PD by replacing its eigenvalues by their
        absolute values (and very small ones by minEigenvalue).
        """
        # here the Hessian is updated in the first iteration step, after a breakdown
        # and in the intervals set by the option initializeHessianInterval
        # (by default never for MinimizerLBFGS and every 10 steps for MinimizerNLCG).
        if initializeHessian:
            minEigenvalue = 1e-8
            eigenvalues, V = np.linalg.eigh(rosen_hess(m))
            self.invH = (V / np.maximum(abs(eigenvalues), minEigenvalue)) @ V.T
        return self.invH.dot(r)

    def getNorm(self, m):
        """
        return the solution of m
        """
        return np.linalg.norm(m, np.inf)

import matplotlib.pyplot as plt

#
# Create an instance of the cost function
#
F = RosenFunc(N=20)
m0 = np.zeros((F.N,))

SUMMARY = []
for name, Minimizer in [('LBFGS', MinimizerLBFGS), ('NLCG', MinimizerNLCG)]:
    print("===== %s =====" % name)
    # ... callback function is used to collect the table of iteration count vs. value of the
    # cost function and its terms. The terms are passed as argument values_m as returned by getValue:
    TABLE = []
    def myCallback(iterCount, m, dm, Fm, grad_Fm, norm_m, args_m, failed, values_m):
        if not failed:
            valley, distance = values_m
            TABLE.append( [ iterCount, Fm, valley, distance ] )
    #
    #... Create an instance of the solver (with default options):
    #
    F.resetStatistics()
    solve = Minimizer(F, iterMax=300, logger=mylogger)
    solve.setTolerance(m_tol=1e-7)
    solve.setCallback(myCallback)
    #... run the solver:
    solve.run(m0)
    m = solve.getResult()
    print("m = ", m)
    print("close to true solution? ", np.allclose(m, np.ones( (F.N, )) ) )
    # the terms of the cost function for the solution and their sum:
    valley, distance = solve.getResultValues()
    print("F(m) = %g (valley term = %g, distance term = %g)" % (solve.getResultValue(), valley, distance))
    # the gradient of the cost function for the solution (no new evaluation needed):
    grad_norm = np.linalg.norm(solve.getResultGradient(), np.inf)
    print("|grad F(m)| = %g" % grad_norm)
    SUMMARY.append([name, TABLE[-1][0], F.Value_calls, solve.getResultValue(), grad_norm])

    # plotting the convergency history of the cost function and its terms:
    plt.figure()
    plt.plot([t[0] for t in TABLE], [t[1] for t in TABLE], '-', label='F(m)')
    plt.plot([t[0] for t in TABLE], [t[2] for t in TABLE], '--', label='valley term')
    plt.plot([t[0] for t in TABLE], [t[3] for t in TABLE], ':', label='distance term')
    plt.title(Minimizer.__name__)
    plt.ylabel('cost function')
    plt.xlabel('iteration count')
    plt.yscale('log')
    plt.legend()
    plt.savefig("rosenhistory_%s.png" % name.lower())
    plt.close()

print("===== Summary =====")
for name, steps, evaluations, value, grad_norm in SUMMARY:
    print("%-6s: %4d iteration steps, %4d cost function evaluations, F(m) = %g, |grad F(m)| = %g" % (name, steps, evaluations, value, grad_norm))
