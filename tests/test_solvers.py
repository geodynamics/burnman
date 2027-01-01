import unittest
from util import BurnManTest
import numpy as np

import burnman
from burnman.minerals import SLB_2011
from burnman.optimize.nonlinear_solvers import damped_newton_solve, TerminationCode


class test_solvers(BurnManTest):
    # The following tests are taken from More et al, 1981; doi:10.1145/355934.355936
    # (Testing Unconstrained Optimization Software)
    def test_dns_rosenbrock_1(self):
        F = lambda x: np.array([10.0 * (x[1] - x[0] * x[0]), 1.0 - x[0]])
        J = lambda x: np.array([[-20.0 * x[0], 10.0], [-1.0, 0.0]])

        sol = damped_newton_solve(F, J, guess=np.array([-1.2, 1.0]))
        self.assertArraysAlmostEqual(sol.x, [1.0, 1.0])
        assert sol.success

    def test_dns_rosenbrock_1_w_constraint_violation(self):
        F = lambda x: np.array([10.0 * (x[1] - x[0] * x[0]), 1.0 - x[0]])
        J = lambda x: np.array([[-20.0 * x[0], 10.0], [-1.0, 0.0]])
        C = (np.array([[1.0, 0.0]]), np.array([0.0]))

        sol = damped_newton_solve(
            F, J, guess=np.array([-1.2, 1.0]), linear_constraints=C
        )
        self.assertFloatEqual(sol.x[0], 0.0)
        assert sol.code == TerminationCode.CONSTRAINT_VIOLATION

    def test_dns_rosenbrock_1_w_temporary_constraint_violation(self):
        F = lambda x: np.array([10.0 * (x[1] - x[0] * x[0]), 1.0 - x[0]])
        J = lambda x: np.array([[-20.0 * x[0], 10.0], [-1.0, 0.0]])
        C = (np.array([[1.0, 0.0], [0.0, -1.0]]), np.array([-1.0, -3.0]))
        # Here the solver takes two iterations, the first of which
        # has a full Newton step which violates one of the constraints
        # [1., -3.84]
        sol = damped_newton_solve(
            F, J, guess=np.array([-1.2, 1.0]), linear_constraints=C
        )
        # The solution lies on one of the constraints
        self.assertArraysAlmostEqual(sol.x, [1.0, 1.0])

    def test_dns_freudenstein_roth_2(self):
        F = lambda x: np.array(
            [
                -13.0 + x[0] + ((5.0 - x[1]) * x[1] - 2.0) * x[1],
                -29.0 + x[0] + ((x[1] + 1.0) * x[1] - 14.0) * x[1],
            ]
        )
        J = lambda x: np.array(
            [
                [1.0, (10.0 - 3.0 * x[1]) * x[1] - 2.0],
                [1.0, (3.0 * x[1] + 2.0) * x[1] - 14.0],
            ]
        )

        # sol = damped_newton_solve(F, J, guess=np.array([0.5, -2.])) # does not converge
        sol = damped_newton_solve(F, J, guess=np.array([10.0, 10.0]))
        self.assertArraysAlmostEqual(sol.x, [5.0, 4.0])
        assert sol.success

    def test_dns_powell_badly_scaled_3(self):
        F = lambda x: np.array(
            [1.0e4 * x[0] * x[1] - 1.0, np.exp(-x[0]) + np.exp(-x[1]) - 1.0001]
        )
        J = lambda x: np.array(
            [[1.0e4 * x[1], 1.0e4 * x[0]], [-np.exp(-x[0]), -np.exp(-x[1])]]
        )

        sol = damped_newton_solve(F, J, guess=np.array([0.0, 1.0]))
        self.assertArraysAlmostEqual(sol.x, [1.09815933e-05, 9.10614674])
        assert sol.success

    def test_dns_powell_singular_13(self):
        F = lambda x: np.array(
            [
                x[0] + 10.0 * x[1],
                np.sqrt(5.0) * (x[2] - x[3]),
                np.power(x[1] - 2.0 * x[2], 2.0),
                np.sqrt(10.0) * np.power(x[0] - x[3], 2.0),
            ]
        )
        J = lambda x: np.array(
            [
                [1.0, 10.0, 0.0, 0.0],
                [0.0, 0.0, np.sqrt(5.0), -np.sqrt(5.0)],
                [0.0, 2.0 * x[1] - 4.0 * x[2], 8.0 * x[2] - 4.0 * x[1], 0.0],
                [
                    np.sqrt(10.0) * (2.0 * x[0] - 2.0 * x[3]),
                    0.0,
                    0.0,
                    np.sqrt(10.0) * (2.0 * x[3] - 2.0 * x[0]),
                ],
            ]
        )

        sol = damped_newton_solve(F, J, guess=np.array([3.0, -1.0, 0.0, 1.0]))
        self.assertArraysAlmostEqual(sol.x + 1.0, [1.0, 1.0, 1.0, 1.0])
        assert sol.success

    def test_dns_broyden_tridiagonal_30(self):
        def F(x):
            xpad = np.concatenate(([0.0], x, [0.0]))
            f = np.zeros((len(xpad)))
            for i in range(1, len(xpad) - 1):
                f[i] = (
                    (3.0 - 2.0 * xpad[i]) * xpad[i]
                    - xpad[i - 1]
                    - 2.0 * xpad[i + 1]
                    + 1.0
                )
            return f[1:-1]

        def J(x):
            xpad = np.concatenate(([0.0], x, [0.0]))
            j = np.zeros((len(xpad), len(xpad)))
            for i in range(1, len(xpad) - 1):
                j[i, i - 1] = -1.0
                j[i, i] = 3.0 - 4.0 * xpad[i]
                j[i, i + 1] = -2.0

            return j[1:-1, 1:-1]

        # check convergence for several test cases
        expected_solutions = [
            [-0.28077641],
            [-0.45328926, -0.38540505],
            [-0.52677285, -0.56764891, -0.41031222],
            [-0.55457673, -0.63942044, -0.59070079, -0.41526838],
            [-0.5648284, -0.66627372, -0.66091704, -0.59505005, -0.41620111],
        ]

        for n in range(1, 6):
            guess = -1.0 * np.ones((n))
            sol = damped_newton_solve(F, J, guess=guess)
            self.assertArraysAlmostEqual(sol.x, expected_solutions[n - 1])
            assert sol.success

    # The following tests use the generalised Rosenbrock function:
    # f(x, y) = (a - x)^2 + b(y - x^2)^2
    # solving for f'=0
    def test_dns_rosenbrock_generalised(self):
        a = 1.0
        b = 15.0  # takes >100 iterations for b>16, ~570 iterations for b=100
        # this is a tricky root-finding problem when x0 < 0, because the gradient in the descent valley is very small compared to the gradient at the valley edges. Only very small fractions of a full Newton step can be taken if global convergence is to be guaranteed.

        F = lambda x: np.array(
            [
                2.0 * (x[0] - a) + 4.0 * b * x[0] * (x[0] * x[0] - x[1]),
                2.0 * b * (x[1] - x[0] * x[0]),
            ]
        )

        J = lambda x: np.array(
            [
                [12.0 * b * x[0] * x[0] - 4.0 * b * x[1] + 2.0, -4.0 * b * x[0]],
                [-4.0 * b * x[0], 2.0 * b],
            ]
        )
        guess = np.array([-1, 1.0])
        sol = damped_newton_solve(
            F, J, guess=guess, max_iterations=600, tol=1.0e-15, store_iterates=True
        )

        self.assertArraysAlmostEqual(sol.x, [a, a * a])
        assert sol.success

    def test_dns_rosenbrock_generalised_w_descent_path_constraint(self):
        # Sometimes there are inequality constraints on feasible regions.
        # The damped newton solver uses Lagrangian multipliers to
        # maximize the approach to F=0 (in the L1-norm sense)
        # whilst satisfying all the constraints.
        a = 1.0
        b = 15.0
        F = lambda x: np.array(
            [
                2.0 * (x[0] - a) + 4.0 * b * x[0] * (x[0] * x[0] - x[1]),
                2.0 * b * (x[1] - x[0] * x[0]),
            ]
        )

        J = lambda x: np.array(
            [
                [12.0 * b * x[0] * x[0] - 4.0 * b * x[1] + 2.0, -4.0 * b * x[0]],
                [-4.0 * b * x[0], 2.0 * b],
            ]
        )

        C = (np.array([[0.0, 1.0]]), np.array([-1.1]))

        guess = np.array([-4, -3.0])
        sol = damped_newton_solve(
            F, J, guess=guess, linear_constraints=C, max_iterations=100, tol=1.0e-15
        )

        self.assertArraysAlmostEqual(sol.x, [a, a * a])
        assert sol.success

    def test_dns_rosenbrock_generalised_w_two_descent_path_constraints(self):
        # This test is like the one above, except that there are
        # two successive constraints along which the solver must move
        a = 1.0
        b = 15.0
        F = lambda x: np.array(
            [
                2.0 * (x[0] - a) + 4.0 * b * x[0] * (x[0] * x[0] - x[1]),
                2.0 * b * (x[1] - x[0] * x[0]),
            ]
        )

        J = lambda x: np.array(
            [
                [12.0 * b * x[0] * x[0] - 4.0 * b * x[1] + 2.0, -4.0 * b * x[0]],
                [-4.0 * b * x[0], 2.0 * b],
            ]
        )

        C = (np.array([[0.0, 1.0], [-1.0, 1.0]]), np.array([-1.1, -3.5]))

        guess = np.array([-4, -3.0])
        sol = damped_newton_solve(
            F, J, guess=guess, linear_constraints=C, max_iterations=200, tol=1.0e-15
        )

        self.assertArraysAlmostEqual(sol.x, [a, a * a])
        assert sol.success

    def test_dns_rosenbrock_generalised_w_constraint_violation(self):
        # This test is like the one above, except that there are
        # two successive constraints along which the solver must move
        a = 1.0
        b = 15.0
        F = lambda x: np.array(
            [
                2.0 * (x[0] - a) + 4.0 * b * x[0] * (x[0] * x[0] - x[1]),
                2.0 * b * (x[1] - x[0] * x[0]),
            ]
        )

        J = lambda x: np.array(
            [
                [12.0 * b * x[0] * x[0] - 4.0 * b * x[1] + 2.0, -4.0 * b * x[0]],
                [-4.0 * b * x[0], 2.0 * b],
            ]
        )

        y_max = 0.6
        C = (np.array([[0.0, 1.0]]), np.array([-y_max]))

        guess = np.array([-4, -3.0])
        sol = damped_newton_solve(
            F,
            J,
            guess=guess,
            linear_constraints=C,
            max_iterations=200,
            tol=1.0e-15,
            store_iterates=True,
        )

        self.assertFloatEqual(sol.x[1], y_max)
        assert sol.code == TerminationCode.CONSTRAINT_VIOLATION

    def test_damped_step_along_constraint(self):
        """
        Check that damping permits motion parallel to an active bound.

        Use the linear residual F(x, y) = (x - 1e4, y - 1) with the bounds
        x <= 1e-12 and y <= y_limit.

        A full Newton step from (0, 0) reaches (1e4, 1).
        Fixing the damping factor at 1e-8 gives the trial point
        (1e-4, 1e-8). The bound x <= 1e-12 is reached after 1e-16
        of the full step or 1e-8 of the damped step.

        After one iteration, x must satisfy its bound in both cases.
        With y <= 1, the solver should take the full damped step in y
        to 1e-8. With y <= 5e-9, it should stop at y = 5e-9.
        """
        target = np.array([1.0e4, 1.0])
        for y_limit in (1.0, 5.0e-9):
            with self.subTest(y_limit=y_limit):
                sol = damped_newton_solve(
                    F=lambda x: x - target,
                    J=lambda x: np.eye(2),
                    guess=np.zeros(2),
                    lambda_bounds=lambda dx, x: (1.0e-8, 1.0e-8),
                    linear_constraints=(np.eye(2), np.array([-1.0e-12, -y_limit])),
                    max_iterations=1,
                )
                self.assertLessEqual(sol.x[0], 1.0e-12)
                self.assertAlmostEqual(sol.x[1], min(1.0e-8, y_limit), delta=1.0e-20)

    def test_first_newton_step_near_a_lower_bound(self):
        """
        Check when the solver treats the lower bound x >= 0 as active.

        From (x0, 0), the unconstrained Newton step would end at (-1/8, 1).
        If x0 is within roundoff of zero, the first step should follow the
        bound to (0, 1). For x0 = 1e-10, it should stop where the Newton
        step first meets the bound, at (0, x0 / (x0 + 1/8)).

        Both starting points should converge to (1/8, 1).
        """
        eps = 2.0 * np.finfo(float).eps
        for x0 in (eps / 4.0, 1.0e-10):
            with self.subTest(x0=x0):
                sol = damped_newton_solve(
                    F=lambda x: np.array([x[0] + 0.125 - 0.25 * x[1] ** 2, x[1] - 1.0]),
                    J=lambda x: np.array([[1.0, -0.5 * x[1]], [0.0, 1.0]]),
                    guess=np.array([x0, 0.0]),
                    linear_constraints=(np.array([[-1.0, 0.0]]), np.zeros(1)),
                    store_iterates=True,
                )
                self.assertEqual(sol.code, TerminationCode.SUCCESS)
                self.assertArraysAlmostEqual(sol.x, [0.125, 1.0])
                y = 1.0 if x0 < eps else x0 / (x0 + 0.125)
                self.assertAlmostEqual(sol.iterates.x[1, 0], 0.0, delta=eps)
                self.assertAlmostEqual(sol.iterates.x[1, 1], y, delta=eps)

    def test_uphill_projected_step(self):
        """
        Check that the solver rejects a locally uphill direction.

        At (0, 0), the Newton step for F(x, y) = (x + 2y + 4y^2 - 1, y + 0.5)
        is (2, -0.5). With x <= 0, the projected step is (0, 0.3).
        Along this step, half the squared norm of the simplified Newton
        correction has derivative +0.15 at the origin. Although the norm
        is smaller at (0, 0.3), the solver should stop at the origin.
        """
        sol = damped_newton_solve(
            F=lambda x: np.array([x[0] + 2 * x[1] + 4 * x[1] ** 2 - 1, x[1] + 0.5]),
            J=lambda x: np.array([[1.0, 2 + 8 * x[1]], [0.0, 1.0]]),
            guess=np.zeros(2),
            linear_constraints=(np.array([[1.0, 0.0]]), np.zeros(1)),
        )
        self.assertEqual(sol.code, TerminationCode.CONSTRAINT_VIOLATION)
        self.assertArraysAlmostEqual(sol.x, [0.0, 0.0])

    def test_projected_step_backtracking(self):
        """
        Check that backtracking uses the damping limits of the projected step.

        From (0, 0), the Newton step for F(x, y) = (x + 3y^2 - 1, y - 1)
        is (1, 1). Steps that increase x are limited to 1% of their length.
        The bound x <= 0 projects the step onto (0, 1), where this limit
        no longer applies. The full projected step increases the simplified
        Newton correction norm, so the solver should shorten it to a
        fraction between 0.01 and 1.
        """
        sol = damped_newton_solve(
            F=lambda x: np.array([x[0] + 3 * x[1] ** 2 - 1, x[1] - 1]),
            J=lambda x: np.array([[1.0, 6 * x[1]], [0.0, 1.0]]),
            guess=np.zeros(2),
            lambda_bounds=lambda dx, x: (1.0e-8, 0.01 if dx[0] > 0.0 else 1.0),
            linear_constraints=(np.array([[1.0, 0.0]]), np.zeros(1)),
            max_iterations=1,
        )
        self.assertFloatEqual(sol.x[0], 0.0)
        self.assertGreater(sol.x[1], 0.01)
        self.assertLess(sol.x[1], 1.0)

    def test_small_bound_after_projection(self):
        """
        Check that projection preserves a small, nonzero boundary coordinate.

        For the linear residual F(x, y) = (x - a, y - 1), the full Newton
        step ends at (a, 1). The inequality s * (x - b) <= 0, with s > 0
        and a > b, restricts the first coordinate to x <= b. Projecting
        onto this boundary should give (b, 1) in one iteration.

        From (0, 0), this test projects (1e4, 1) and (1e6, 1)
        onto x = 1e-12 with s = 1. It repeats the latter with s = 1e-9.
        It also projects (3, 1) onto x = 1.2e-15 with s = 1 and s = 1e9.
        Finally, it starts at (-1e4, 0) and projects (1e20, 1)
        onto x = 1e-12 with s = 1.
        """
        for start, target_x, bound, scale in (
            (0.0, 1.0e4, 1.0e-12, 1.0),
            (0.0, 1.0e6, 1.0e-12, 1.0),
            (0.0, 1.0e6, 1.0e-12, 1.0e-9),
            (0.0, 3.0, 1.2e-15, 1.0),
            (0.0, 3.0, 1.2e-15, 1.0e9),
            (-1.0e4, 1.0e20, 1.0e-12, 1.0),
        ):
            with self.subTest(start=start, target_x=target_x, scale=scale):
                target = np.array([target_x, 1.0])
                A = np.array([[scale, 0.0]])
                b = np.array([-scale * bound])
                sol = damped_newton_solve(
                    F=lambda x: x - target,
                    J=lambda x: np.eye(2),
                    guess=np.array([start, 0.0]),
                    max_iterations=1,
                    linear_constraints=(A, b),
                )
                self.assertArraysAlmostEqual(sol.x, [bound, 1.0])

    def test_independently_scaled_bounds(self):
        """
        Check that rescaling either inequality preserves motion along an edge.

        Start at the corner (1, 0) of the region x <= 1 and x + y <= 1.
        The full Newton step for F(x, y) = (x - 3, y + 1) ends at (3, -1),
        violating both inequalities. Projecting onto x = 1 gives (1, -1),
        which satisfies both. The solver should reach this point in one
        iteration even if the two inequalities differ greatly in scale.
        """
        for s, t in (
            (1.0, 1.0),
            (1.0e-8, 1.0e12),
            (1.0e-200, 1.0e200),
            (1.0e200, 1.0e-200),
        ):
            with self.subTest(s=s, t=t):
                A = np.array([[s, 0.0], [t, t]])
                b = np.array([-s, -t])
                sol = damped_newton_solve(
                    F=lambda x: x - np.array([3.0, -1.0]),
                    J=lambda x: np.eye(2),
                    guess=np.array([1.0, 0.0]),
                    max_iterations=1,
                    linear_constraints=(A, b),
                )
                self.assertArraysAlmostEqual(sol.x, [1.0, -1.0])

    def test_constant_inequalities(self):
        """
        Check inequalities whose coefficients are all zero.

        The constant inequalities -1 <= 0 and 0 <= 0 allow the solver to
        reach the root x = 1 from x = 0. The inequality 1e-200 <= 0 is
        impossible for every x and must be rejected before evaluating
        the residual function.
        """
        A = np.zeros((2, 1))
        F = lambda x: x - 1.0
        J = lambda x: np.eye(1)
        sol = damped_newton_solve(
            F, J, guess=np.zeros(1), linear_constraints=(A, np.array([-1.0, 0.0]))
        )
        self.assertEqual(sol.code, TerminationCode.SUCCESS)
        self.assertFloatEqual(sol.x[0], 1.0)
        with self.assertRaisesRegex(ValueError, "constant linear inequality"):
            damped_newton_solve(
                lambda x: self.fail(
                    "Evaluated the residual for an infeasible problem."
                ),
                J,
                guess=np.zeros(1),
                linear_constraints=(A, np.array([0.0, 1.0e-200])),
            )

    def test_projection_crosses_another_bound(self):
        """
        Check that projection respects a bound the original step satisfies.

        Starting at (0, 0), take one Newton step for the linear residual
        F(x, y) = (x - 1e4, y - 1) subject to x <= 0 and y - x <= 5e-10.
        The unconstrained step ends at (1e4, 1), which satisfies the
        second inequality. Projecting onto x = 0 gives (0, 1), which
        violates it.

        The step should end at (0, 5e-10). Every point at which the
        solver evaluates F, including intermediate trial points, must
        satisfy both inequalities to within twice machine precision.
        """
        limit = 5.0e-10
        A = np.array([[1.0, 0.0], [-1.0, 1.0]])
        b = np.array([0.0, -limit])
        evaluations = []

        def F(x):
            evaluations.append(A @ x + b)
            return x - np.array([1.0e4, 1.0])

        sol = damped_newton_solve(
            F=F,
            J=lambda x: np.eye(2),
            guess=np.zeros(2),
            max_iterations=1,
            linear_constraints=(A, b),
        )
        self.assertLess(np.max(evaluations), 2.0 * np.finfo(float).eps)
        self.assertArraysAlmostEqual(sol.x, [0.0, limit])

    def test_projection_at_corner(self):
        """
        Check that the projected Newton step lands at a corner.

        Start at (0, 0) with the linear residual F(x, y) = (x - 1e4, y - 1e4)
        and the bounds x <= 1e-12 and y <= 1e-12. The full Newton step
        ends at (1e4, 1e4). Projecting onto either boundary alone leaves
        the other coordinate at 1e4, so the first constrained step should
        end at the intersection (1e-12, 1e-12).
        """
        target = np.array([1.0e4, 1.0e4])
        bounds = np.array([1.0e-12, 1.0e-12])
        sol = damped_newton_solve(
            F=lambda x: x - target,
            J=lambda x: np.eye(2),
            guess=np.zeros(2),
            max_iterations=1,
            linear_constraints=(np.eye(2), -bounds),
        )
        self.assertArraysAlmostEqual(sol.x, bounds)

    def test_walk_along_oblique_constraint(self):
        """
        Check convergence when the first Newton step crosses an oblique boundary.

        For a point (x, y), define its signed distance from the boundary
        as u = 0.8x + 0.6y and its coordinate along the boundary as
        v = -0.6x + 0.8y. Starting at the origin, solve

            u + 101 (v / 100)^2 = 100
            v = 100

        subject to u <= 0. The unconstrained first step gives (u, v) =
        (100, 100), outside the feasible half-plane. The solver should
        converge to (u, v) = (-1, 100), or (x, y) = (-60.8, 79.4).
        """
        normal = np.array([0.8, 0.6])
        tangent = np.array([-0.6, 0.8])

        def F(x):
            u, v = normal @ x, tangent @ x
            return np.array([u + 101.0 * (v / 100.0) ** 2 - 100.0, v - 100.0])

        def J(x):
            return np.array([normal + 0.0202 * (tangent @ x) * tangent, tangent])

        sol = damped_newton_solve(
            F, J, guess=np.zeros(2), linear_constraints=(normal[None, :], np.zeros(1))
        )
        self.assertEqual(sol.code, TerminationCode.SUCCESS)
        self.assertArraysAlmostEqual(sol.x, 100.0 * tangent - normal)

    def test_dependent_active_constraints(self):
        """
        Check that parallel constraints allow motion along their boundaries.

        Take one Newton step from (0, 0) for the linear residual
        F(x, y) = (x - 1e4, y - 1). Impose x <= 1e-12 and a second
        upper bound on x. The coordinate y is unconstrained.

        If the second bound is also 1e-12, the step should reach
        (1e-12, 1). If it is 2e-12, the two boundary lines have no
        common point. The step must satisfy both inequalities and
        advance in the free direction, giving x <= 1e-12 and y > 0.
        """
        target = np.array([1.0e4, 1.0])
        A = np.array([[1.0, 0.0], [1.0, 0.0]])
        for second_bound in (1.0e-12, 2.0e-12):
            with self.subTest(second_bound=second_bound):
                b = np.array([-1.0e-12, -second_bound])
                sol = damped_newton_solve(
                    F=lambda x: x - target,
                    J=lambda x: np.eye(2),
                    guess=np.zeros(2),
                    max_iterations=1,
                    linear_constraints=(A, b),
                )
                self.assertLess(np.max(A @ sol.x + b), 2.0 * np.finfo(float).eps)
                self.assertGreater(sol.x[1], 0.0)
                if second_bound == 1.0e-12:
                    self.assertArraysAlmostEqual(sol.x, [1.0e-12, 1.0])

    def test_scaled_olivine_endmember_constraints(self):
        """
        Check that scaling an iron fraction limit preserves its effect.

        Equilibrate one mole of SLB_2011 Mg-Fe olivine at 4 GPa and 900 K,
        starting at the maximum allowed iron fraction Fe/(Mg + Fe).
        With a 19% limit, the bulk composition Mg1.8Fe0.2SiO4 requires
        10% iron and should be feasible. With a 50% limit, Mg0.6Fe1.4SiO4
        requires 70% iron and should give a constraint violation.
        """
        for cap, fe, scales, expected in (
            (0.19, 0.10, (1.0, 10.0), TerminationCode.SUCCESS),
            (0.50, 0.70, (1.0, 1.0e-15), TerminationCode.CONSTRAINT_VIOLATION),
        ):
            bulk = {"Mg": 2.0 * (1.0 - fe), "Fe": 2.0 * fe, "Si": 1.0, "O": 4.0}
            for scale in scales:
                with self.subTest(cap=cap, scale=scale):
                    ol = SLB_2011.mg_fe_olivine([1.0 - cap, cap])
                    ol.endmember_constraints = scale * np.array([[cap, cap - 1.0]])
                    assemblage = burnman.Composite([ol], [1.0])
                    sol, _ = burnman.equilibrate(
                        bulk, assemblage, [("P", 4.0e9), ("T", 900.0)]
                    )
                    self.assertEqual(sol.code, expected)
                    self.assertFloatEqual(ol.molar_fractions[1], min(fe, cap))

    def test_olivine_wadsleyite_projected_descent(self):
        """
        Check convergence along the boundary where the olivine amount is zero.

        Equilibrate one mole of Mg1.4Fe0.6SiO4 at 12 GPa and 1600 K using
        SLB_2011 olivine and wadsleyite. Start with iron fractions Fe/(Mg + Fe)
        of 0.50 and 0.51 respectively. For each initial phase proportion,
        the solver should reach 43.881725% olivine and 56.118275% wadsleyite,
        with iron fractions of 0.21544070 and 0.36612120 respectively.
        """
        bulk = {"Mg": 1.4, "Fe": 0.6, "Si": 1.0, "O": 4.0}
        starts = [(f, 0.50) for f in (0.0, 0.01, 0.5, 0.99, 1.0)]
        # A small perturbation can leave a trace of olivine after damping.
        starts.append((0.0, 0.50 - 8.0 * np.finfo(float).eps))
        for f_wad, fe in starts:
            with self.subTest(f_wad=f_wad, fe=fe):
                ol = SLB_2011.mg_fe_olivine([1.0 - fe, fe])
                wad = SLB_2011.mg_fe_wadsleyite([0.99 - fe, fe + 0.01])
                assemblage = burnman.Composite([ol, wad], [1.0 - f_wad, f_wad])
                sol, _ = burnman.equilibrate(
                    bulk, assemblage, [("P", 12.0e9), ("T", 1600.0)]
                )
                self.assertEqual(sol.code, TerminationCode.SUCCESS)
                self.assertArraysAlmostEqual(
                    assemblage.molar_fractions, [0.43881725, 0.56118275]
                )
                self.assertArraysAlmostEqual(
                    [ol.molar_fractions[1], wad.molar_fractions[1]],
                    [0.21544070, 0.36612120],
                )

    def test_olivine_wadsleyite_damped_step(self):
        """
        Check two-phase equilibrium starting with no wadsleyite.

        Equilibrate one mole of MgFeSiO4 at 10.5 GPa and 1600 K using the
        SLB_2011 Mg-Fe olivine and wadsleyite solution models. Initially
        all material is olivine. The starting estimates of the molar iron
        fraction Fe/(Mg + Fe) are 0.50 in olivine and 0.51 in wadsleyite.

        The expected equilibrium mole fractions are 0.47693059 olivine
        and 0.52306941 wadsleyite. The corresponding iron fractions are
        0.38089678 in olivine and 0.60859738 in wadsleyite.
        """
        ol = SLB_2011.mg_fe_olivine([0.50, 0.50])
        wad = SLB_2011.mg_fe_wadsleyite([0.49, 0.51])
        assemblage = burnman.Composite([ol, wad], [1.0, 0.0])
        bulk = {"Mg": 1.0, "Fe": 1.0, "Si": 1.0, "O": 4.0}

        sol, _ = burnman.equilibrate(bulk, assemblage, [("P", 10.5e9), ("T", 1600.0)])

        self.assertEqual(sol.code, TerminationCode.SUCCESS)
        self.assertArraysAlmostEqual(
            assemblage.molar_fractions, [0.47693059, 0.52306941]
        )
        self.assertArraysAlmostEqual(
            [ol.molar_fractions[1], wad.molar_fractions[1]], [0.38089678, 0.60859738]
        )


if __name__ == "__main__":
    unittest.main()
