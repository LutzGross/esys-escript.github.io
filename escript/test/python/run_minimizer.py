
##############################################################################
#
# Copyright (c) 2003-2026 by the esys.escript Group
# https://github.com/LutzGross/esys-escript.github.io
#
# Primary Business: Queensland, Australia
# Licensed under the Apache License, version 2.0
# http://www.apache.org/licenses/LICENSE-2.0
#
# See CREDITS file for contributors and development history
#
##############################################################################





__copyright__="""Copyright (c) 2003-2026 by the esys.escript Group
https://github.com/LutzGross/esys-escript.github.io
Primary Business: Queensland, Australia"""
__license__="""Licensed under the Apache License, version 2.0
http://www.apache.org/licenses/LICENSE-2.0"""
__url__="https://github.com/LutzGross/esys-escript.github.io"

from esys.escript.minimizer import MinimizerLBFGS, MinimizerNLCG, CostFunction, MinimizerException, \
    MinimizerIterationIncurableBreakDown, LineSearch, EvalutedPhi, CostFunction1DEvaluationFactory, \
    LineSearchStepBelowResolutionError
import esys.escriptcore.utestselect as unittest
from esys.escriptcore.testing import *
import sys
import numpy as np

def createTest(p=2, dimension=3, numPoints=30):
    """
    this creates a simple test to find the point with the smallest distance from set of data points
    in the l^{p}-norm
    """
    import numpy as np
    from scipy.optimize import minimize_scalar

    theData = np.random.randint(-10, 10 + 1, size=(dimension, numPoints)).astype(float)
    def F0(x, *args):
        return np.sum(abs(x - theData[args[0], :]) ** p)

    x_true = np.zeros((dimension,))
    for i in range(dimension):
        R = minimize_scalar(F0, args=(i,), tol=1e-10)
        x_true[i] = R.x
    print("p = %g" % p)
    print("data = %s" % np.array_str(theData, precision=15, max_line_width=300))
    print("m_true = %s" % np.array_str(x_true, precision=15))
    return p, theData, x_true

class MinDist(CostFunction):
        def __init__(self, p=2, data=[], m_true=[]):
            super().__init__()

            self.p=p
            self.data=np.array(data)
            self.m_true = np.array(m_true)
            assert self.m_true.shape[0] == self.data.shape[0]
            self.dimension = self.m_true.shape[0]

        def getDualProduct(self, m, g):
            return np.dot(m, g)

        def getValue(self, m, *args):
            d,n = self.data.shape
            out=0
            for i in range(n):
                out+=np.sum(abs(m-self.data[:,i])**self.p)
            return out

        def getGradient(self, m, *args):
            d, n = self.data.shape
            out=np.zeros((d, ))
            for i in range(n):
                out+=self.p*abs(m-self.data[:,i])**(self.p-1)*np.sign(m-self.data[:,i])
            return out

        def getNorm(self, m):
            return np.linalg.norm(m)

        def getInverseHessianApproximation(self, r, m, *args, initializeHessian=False):
            if initializeHessian :
                d, n = self.data.shape
                self.h=np.zeros((d, ))
                for i in range(n):
                    self.h+=abs(m-self.data[:,i])**(self.p-2) #*self.p*(self.p-1)
            s = np.linalg.solve(np.diag(self.h), r)
            return s

class MinDistTerms(MinDist):
        """
        MinDist returning the cost function value as two terms (first and second
        half of the data points) whose sum is the value of MinDist.
        """
        def __init__(self, asGenerator=False, **kwargs):
            super().__init__(**kwargs)
            self.asGenerator = asGenerator

        def getTerms(self, m):
            d, n = self.data.shape
            terms = [0., 0.]
            for i in range(n):
                terms[2 * i // n] += np.sum(abs(m - self.data[:, i]) ** self.p)
            return terms

        def getValue(self, m, *args):
            terms = self.getTerms(m)
            if self.asGenerator:
                return (t for t in terms)
            return tuple(terms)

class Quadratic(CostFunction):
        """
        F(m) = 1/2 |A m - d|^2 + mu/2 |m|^2 with value terms (misfit, regularization)
        """
        def __init__(self, mu=0.1):
            super().__init__()
            rng = np.random.default_rng(1234)
            self.A = rng.normal(size=(8, 5))
            self.d = rng.normal(size=8)
            self.mu = mu
            self.m_true = np.linalg.solve(self.A.T @ self.A + mu * np.eye(5), self.A.T @ self.d)

        def getDualProduct(self, m, g):
            return np.dot(m, g)

        def getNorm(self, m):
            return np.linalg.norm(m)

        def getValue(self, m, *args):
            return 0.5 * np.sum((self.A @ m - self.d) ** 2), 0.5 * self.mu * np.sum(m ** 2)

        def getGradient(self, m, *args):
            return self.A.T @ (self.A @ m - self.d) + self.mu * m

class QuadraticWithArguments(Quadratic):
        """
        Quadratic whose arguments are the residual A m - d, used by value and gradient
        """
        def getArguments(self, m):
            return (self.A @ m - self.d,)

        def getValue(self, m, *args):
            return 0.5 * np.sum(args[0] ** 2), 0.5 * self.mu * np.sum(m ** 2)

        def getGradient(self, m, *args):
            return self.A.T @ args[0] + self.mu * m

class QuadraticBadPreconditioner(Quadratic):
        """
        Quadratic whose inverse Hessian approximation is negative definite, so the
        search direction is an ascent direction and the line search fails:
        if alwaysBad is False only until it is initialized for the second time
        (a breakdown the restart cures), otherwise always (an incurable breakdown).
        """
        def __init__(self, alwaysBad=False):
            super().__init__()
            self.alwaysBad = alwaysBad
            self.numInitializations = 0

        def getInverseHessianApproximation(self, r, m, *args, initializeHessian=True):
            if initializeHessian:
                self.numInitializations += 1
            if self.alwaysBad or self.numInitializations < 2:
                return -r
            return r

class QuadraticCountInitializations(Quadratic):
        """
        Quadratic counting the initializations of its inverse Hessian approximation
        (the identity)
        """
        def __init__(self):
            super().__init__()
            self.numInitializations = 0

        def getInverseHessianApproximation(self, r, m, *args, initializeHessian=True):
            if initializeHessian:
                self.numInitializations += 1
            return r

class Distance(CostFunction):
        """
        F(m) = 1/2 |m - c|^2: with the default inverse Hessian approximation (the
        identity) the search direction p = c - m is the exact step to the minimum.
        """
        def __init__(self, c):
            super().__init__()
            self.c = np.array(c)

        def getDualProduct(self, m, g):
            return np.dot(m, g)

        def getNorm(self, m):
            return np.linalg.norm(m)

        def getValue(self, m, *args):
            return 0.5 * np.sum((m - self.c) ** 2)

        def getGradient(self, m, *args):
            return m - self.c

class Test_LineSearch(unittest.TestCase):
    def testStepBelowResolution(self):
        """
        the optimal step alpha=1 is below alphaMin: the line search cannot find a step
        with sufficient decrease and reports a step below the resolution
        """
        F = Distance(c=np.ones((3,)))
        m = F.c - 1e-6
        p = F.c - m
        phi_0 = EvalutedPhi(CostFunction1DEvaluationFactory(m, p, costfunction=F), alpha=0.)
        ls = LineSearch()
        ls.setOptions(alphaMin=100.)
        self.assertRaises(LineSearchStepBelowResolutionError, ls.run, phi_0, 200.)

class CommonMinimizerTests(object):
        """
        tests for all minimizers (restart after a breakdown, initialization of
        the inverse Hessian approximation), mixed into the test classes of the
        minimizers which set MINIMIZER
        """
        MINIMIZER = None

        def testBreakDownRestart(self):
            F = QuadraticBadPreconditioner(alwaysBad=False)
            solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
            # count only the initializations at the start and after the breakdown:
            solve.setOptions(initializeHessianInterval=None)
            solve.run(np.zeros((5,)))
            self.assertEqual(F.numInitializations, 2)
            self.assertTrue(np.allclose(solve.getResult(), F.m_true, rtol=1e-5))

        def testInitializeHessianInterval(self):
            """
            with option initializeHessianInterval=n the inverse Hessian approximation
            is initialized in the first step and then after every n steps.
            """
            for interval in (None, 1, 3):
                F = QuadraticCountInitializations()
                solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
                solve.setOptions(initializeHessianInterval=interval)
                self.assertEqual(solve.getOptions()['initializeHessianInterval'], interval)
                STEPS = []
                solve.setCallback(lambda iterCount, **kwargs: STEPS.append(iterCount))
                solve.run(np.zeros((5,)))
                self.assertTrue(np.allclose(solve.getResult(), F.m_true, rtol=1e-5))
                numSteps = STEPS[-1]
                if interval is None:
                    self.assertEqual(F.numInitializations, 1)
                else:
                    self.assertEqual(F.numInitializations, 1 + (numSteps - 1) // interval)

        def testExactStep(self):
            """
            the first step hits the minimum exactly, so the next search direction
            is zero, which is convergence and not an error
            """
            F = Quadratic(mu=0.)
            F.A = np.eye(5)
            F.m_true = F.d[:5].copy()
            F.d = F.m_true.copy()
            solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
            solve.run(np.zeros((5,)))
            self.assertTrue(np.allclose(solve.getResult(), F.m_true))

        def testStepBelowResolution(self):
            """
            the initial guess is so close to the minimum that the step to the minimum
            is below relAlphaMin*|m|: converged if relAlphaMin <= m_tol, otherwise
            an incurable breakdown.
            """
            c = np.array([1., 2., 3., 4., 5.])
            m0 = c * (1 + 1e-10)
            F = Distance(c)
            solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
            solve.setOptions(relAlphaMin=1e-8)
            solve.run(m0)
            self.assertTrue(np.allclose(solve.getResult(), c, rtol=1e-9))
            solve = self.MINIMIZER(F, m_tol=1e-9, grad_tol=None, iterMax=100)
            solve.setOptions(relAlphaMin=1e-8)
            self.assertRaises(MinimizerIterationIncurableBreakDown, solve.run, m0)

        def testResultArgumentsAndGradient(self):
            """
            getResultArguments and getResultGradient return the arguments and the
            gradient of the cost function for the result, as passed to the callback
            in the last iteration step
            """
            F = QuadraticWithArguments()
            solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
            self.assertIsNone(solve.getResultArguments())
            self.assertIsNone(solve.getResultGradient())
            LAST = {}
            def CB(iterCount, m, dm, Fm, grad_Fm, norm_m, args_m, failed):
                LAST.update(m=m, args_m=args_m, grad_Fm=grad_Fm)
            solve.setCallback(CB)
            solve.run(np.zeros((5,)))
            m = solve.getResult()
            self.assertTrue(np.allclose(m, F.m_true, rtol=1e-5))
            args = solve.getResultArguments()
            self.assertIsInstance(args, tuple)
            self.assertEqual(len(args), 1)
            self.assertTrue(np.allclose(args[0], F.A @ m - F.d))
            grad = solve.getResultGradient()
            self.assertTrue(np.allclose(grad, F.getGradient(m, *F.getArguments(m))))
            self.assertTrue(np.linalg.norm(grad) < 1e-5)
            self.assertIs(LAST['m'], m)
            self.assertIs(LAST['args_m'], args)
            self.assertIs(LAST['grad_Fm'], grad)

        def testIncurableBreakDown(self):
            F = QuadraticBadPreconditioner(alwaysBad=True)
            solve = self.MINIMIZER(F, m_tol=1e-6, grad_tol=None, iterMax=100)
            solve.setOptions(initializeHessianInterval=None)
            self.assertRaises(MinimizerIterationIncurableBreakDown, solve.run, np.zeros((5,)))
            self.assertEqual(F.numInitializations, 2)

class Test_MinimizerBFGS(CommonMinimizerTests, unittest.TestCase):
    MINIMIZER = MinimizerLBFGS

    TEST1 = { 'p' : 2.5,
              'data': [[  5.,    3.,   -2.,   -8.,    0.,  -10.,   -3.,    8.,   -7.,    1.,   -7.,    4.,    1.,   10.,  -10.,   -1.,    3.,    6.,   -7.,    3.,    9.,    0.,    2.,   -8.,    4.,    7.,    1.,    4.,    5.,   -7., ],
                     [  2.,   -2.,    3.,   10.,    2.,   -3.,   -2.,   -9.,  -10.,   -8.,    4.,   10.,   -6.,    3.,   -3.,    9.,   -2.,   -6.,   -6.,    8.,    5.,    9.,   -9.,    7.,    6.,    3.,    6.,    5.,    8.,   -1., ],
                     [  9.,    8.,    5.,    9.,   -8.,    5.,    7.,    7.,   -2.,    4.,   -5.,   -5.,  -10.,    3.,   -7.,    9.,    2.,   -1.,   -3.,   -4.,    3.,   -3.,    9.,   10.,  -10.,   -5.,    0.,   -9.,    6.,    4., ]] ,
             'm_true' : [-0.101614684980357,  0.884081483782368,  0.759171570197073] }

    TEST2 = {'p' : 5,
            'data': [[-3., -10.,   7.,   3., -10., -5., 6., -1.,  10., -7.,  6., -1.,  6., 8., -8., 3., 3., -3., -2., -1., 10., -7., 6.,  5.,  1.,  0.,  8.,  5., -1., 8.],
                        [9., -7., -1., 3., 7., 7., -10., -2., -7., 5., -7., -3., -6., -2., -8.,  10., 4., 2., -10., -1., 10., 2., -7., -7., -10., -5., 0., -4., 3.,  10.],
                        [-4.,  5., -3., -1., 7., -4., 1., -4., -3., 8., -7., -3., -5., 0., -7., -1., 1., -5., 4., 10., 0., -4., 7., 3., -5., 4., -6., -1., -8., 5.]],
            'm_true':  [0.349084852003848, -0.144257203323146,  0.388851745831033] }

    TEST3 = { 'p':  9,
            'data': [[7., 2., -8., 9.,  2., 4., -4., 10., 3., 1., -4., 8., -5., -9., -8., 6., 10., -7., -7., 4., -3., -5., 1.,   10.,    1.,  -7.,    6.,    7.,    5.,  -5.],
                    [5.,  - 10.,  - 5.,    3.,  - 10.,    4.,  - 3.,  - 6.,  - 8.,  - 7.,    8.,    4.,  - 3.,    7.,  - 8.,  - 3.,  - 7.,    5.,   10.,    1.,  - 1., 9.,    5.,  - 6.,    8.,  - 3.,    6.,  - 4.,  - 9.,    8.],
                    [-3., 5., 10., 9., 9., 0., 5.,  - 4.,  - 3., 5.,  - 5.,  - 1., 0.,  - 6.,  - 7., 3.,  - 7.,  - 3., 10., 5., 7.,  - 8., 0., 7.,  - 5., 2.,  - 6., 10., 0., 7.]],
            'm_true': [0.756394642236015, -0.210685240100182,  1.315069006925737] }
    def testTEST1(self):
        F = MinDist(**self.TEST1)
        solve = MinimizerLBFGS(F, m_tol=1e-7, grad_tol=None, iterMax=100)
        m0 = np.zeros((F.dimension,))
        solve.run(m0)
        m = solve.getResult()
        self.assertTrue(np.allclose(m, F.m_true))

    def testTEST2(self):
        F = MinDist(**self.TEST2)
        solve = MinimizerLBFGS(F, m_tol=1e-7, grad_tol=None,  iterMax=100)
        m0 = np.zeros((F.dimension,))
        solve.run(m0)
        m = solve.getResult()
        self.assertTrue(np.allclose(m, F.m_true))

    def testTEST3(self):
        F = MinDist(**self.TEST3)
        solve = MinimizerLBFGS(F, m_tol=1e-7, grad_tol=None,  iterMax=100)
        m0 = np.zeros((F.dimension,))
        solve.run(m0)
        m = solve.getResult()
        self.assertTrue(np.allclose(m, F.m_true))

    def testTEST4(self):
        F = MinDist(**self.TEST1)
        solve = MinimizerLBFGS(F, m_tol=1e-10, grad_tol=1e-8, iterMax=100)
        m0 = np.zeros((F.dimension,))
        solve.run(m0)
        m = solve.getResult()
        #print((m-F.m_true)/F.m_true)
        self.assertTrue(np.allclose(m, F.m_true, rtol=1e-3))

    def testOptions(self):
        """
        test for setting options
        """
        F = MinDist(**self.TEST1)
        solve = MinimizerLBFGS(F, m_tol=1e-2, iterMax=23)
        self.assertEqual(solve.getOptions()['m_tol'], 1e-2)
        self.assertEqual(solve.getOptions()['iterMax'], 23)

        solve.setTolerance(m_tol=2., grad_tol=1.)
        solve.setIterMax(iterMax=1234)
        self.assertEqual(solve.getOptions()['m_tol'], 2.)
        self.assertEqual(solve.getOptions()['grad_tol'], 1.)
        self.assertEqual(solve.getOptions()['iterMax'], 1234)
        # test options:
        self.assertRaises(KeyError, solve.setOptions, BOB=-1)

        OPTS={'m_tol' :1,
        'grad_tol' : 2,
        'iterMax' : 3,
        'truncation' : 4,
        'relAlphaMin' : 6,
        'scaleSearchDirection' : 7,
        'initialAlpha' : 8,
        'initializeHessianInterval' : 9}

        solve.setOptions(**OPTS)
        newOPTS=solve.getOptions()
        self.assertTrue('line_search' in newOPTS.keys())
        del newOPTS['line_search']
        self.assertDictEqual(newOPTS, OPTS)

        # linesearch:
        self.assertRaises(KeyError, solve.getLineSearch().setOptions, BOB=-1)
        lsOPTS={
        'phiEpsilon': 1,
        'alphaMin': 3,
        'alphaMax': 4,
        'overStepFactor': 5,
        'iterMax': 6,
        'c1': 7,
        'c2': 8,
        'inter_order': 2,
        'inter_tol': 9,
        'inter_iterMax': 10,
        'alphaOffset': 11,
        'alphaWidthMin': 12,
        'zoom_iterMax': 13,
        'zoom_reductionMin': 0.5
        }
        solve.getLineSearch().setOptions(**lsOPTS)
        newOPTS=solve.getOptions()
        self.assertDictEqual(newOPTS['line_search'], lsOPTS)


        # test of call back is called:
        def CB(iterCount, m, dm, Fm, grad_Fm, norm_m, args_m, failed):
            raise ValueError
        self.assertRaises(TypeError, solve.setCallback, 5)
        solve.setCallback(CB)
        self.assertRaises(ValueError, solve.run, np.zeros((F.dimension,)))

    def testRESTART(self):
        """
        The option restart is deprecated: it is ignored with a warning and the
        minimizer still converges to the correct solution.
        """
        F = MinDist(**self.TEST3)
        solve = MinimizerLBFGS(F, m_tol=1e-7, grad_tol=None, iterMax=200)
        with self.assertWarns(DeprecationWarning):
            solve.setOptions(restart=3)
        self.assertNotIn('restart', solve.getOptions())
        m0 = np.zeros((F.dimension,))
        solve.run(m0)
        m = solve.getResult()
        self.assertTrue(np.allclose(m, F.m_true))

    def testQuadratic(self):
        """
        a quadratic cost function without preconditioner: the cubic interpolation
        in the line search breaks down and must fall back to a lower order.
        """
        F = Quadratic()
        solve = MinimizerLBFGS(F, m_tol=1e-6, grad_tol=None, iterMax=100)
        solve.run(np.zeros((5,)))
        self.assertTrue(np.allclose(solve.getResult(), F.m_true, rtol=1e-5))

    def testValues(self):
        """
        cost function values returned as terms are kept with the total value
        """
        for asGenerator in (False, True):
            F = MinDistTerms(asGenerator=asGenerator, **self.TEST1)
            solve = MinimizerLBFGS(F, m_tol=1e-7, grad_tol=None, iterMax=100)
            HIST = []
            def CB(iterCount, m, dm, Fm, grad_Fm, norm_m, args_m, failed, values_m):
                HIST.append((Fm, values_m))
            solve.setCallback(CB)
            solve.run(np.zeros((F.dimension,)))
            m = solve.getResult()
            self.assertTrue(np.allclose(m, F.m_true))
            values = solve.getResultValues()
            self.assertIsInstance(values, tuple)
            self.assertEqual(len(values), 2)
            self.assertTrue(np.allclose(values, F.getTerms(m)))
            self.assertAlmostEqual(solve.getResultValue(), sum(values))
            self.assertAlmostEqual(F(m), sum(values))
            self.assertTrue(len(HIST) > 1)
            for Fm, values_m in HIST:
                self.assertAlmostEqual(Fm, sum(values_m))
            self.assertIs(HIST[-1][1], values)

    def testCallbackWithKwargs(self):
        """
        values_m is passed to a callback with **kwargs but not to a callback without values_m
        """
        F = Quadratic()
        solve = MinimizerLBFGS(F, m_tol=1e-6, grad_tol=None, iterMax=100)
        KEYS = []
        solve.setCallback(lambda **kwargs: KEYS.append(set(kwargs)))
        solve.run(np.zeros((5,)))
        self.assertIn('values_m', KEYS[0])
        CALLS = []
        solve.setCallback(lambda iterCount, m, dm, Fm, grad_Fm, norm_m, args_m, failed: CALLS.append(iterCount))
        solve.run(np.zeros((5,)))
        self.assertTrue(len(CALLS) > 1)

    def testSetTolerance(self):
        """
        setTolerance changes only the tolerances given
        """
        solve = MinimizerLBFGS(Quadratic(), m_tol=1e-3, grad_tol=1e-5)
        solve.setTolerance(m_tol=1e-6)
        self.assertEqual(solve.getOptions()['grad_tol'], 1e-5)
        solve.setTolerance(grad_tol=None)
        self.assertEqual(solve.getOptions()['m_tol'], 1e-6)
        self.assertIsNone(solve.getOptions()['grad_tol'])

class Test_MinimizerNLCG(CommonMinimizerTests, unittest.TestCase):
    MINIMIZER = MinimizerNLCG

    def testDefaultInitializeHessianInterval(self):
        """
        unlike MinimizerLBFGS, MinimizerNLCG initializes the preconditioner every 10 steps by default
        """
        self.assertEqual(MinimizerNLCG().getOptions()['initializeHessianInterval'], 10)
        self.assertIsNone(MinimizerLBFGS().getOptions()['initializeHessianInterval'])

    def run_test(self, test, **opts):
        F = MinDist(**test)
        solve = MinimizerNLCG(F, iterMax=100, **opts)
        solve.run(np.zeros((F.dimension,)))
        return solve.getResult(), F.m_true

    def testTEST1(self):
        m, m_true = self.run_test(Test_MinimizerBFGS.TEST1, m_tol=1e-7, grad_tol=None)
        self.assertTrue(np.allclose(m, m_true))

    def testTEST2(self):
        m, m_true = self.run_test(Test_MinimizerBFGS.TEST2, m_tol=1e-7, grad_tol=None)
        self.assertTrue(np.allclose(m, m_true))

    def testTEST3(self):
        m, m_true = self.run_test(Test_MinimizerBFGS.TEST3, m_tol=1e-7, grad_tol=None)
        self.assertTrue(np.allclose(m, m_true))

    def testQuadratic(self):
        F = Quadratic()
        solve = MinimizerNLCG(F, m_tol=1e-6, grad_tol=None, iterMax=100)
        solve.run(np.zeros((5,)))
        self.assertTrue(np.allclose(solve.getResult(), F.m_true, rtol=1e-5))
        values = solve.getResultValues()
        self.assertEqual(len(values), 2)
        self.assertAlmostEqual(solve.getResultValue(), sum(values))

if __name__ == '__main__':
    run_tests(__name__, exit_on_failure=True)

