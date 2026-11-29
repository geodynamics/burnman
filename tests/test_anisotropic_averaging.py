import unittest
from unittest.mock import patch

import numpy as np
from scipy.spatial.transform import Rotation

import burnman
from burnman.classes import anisotropic_averaging_schemes as avg
from burnman.classes.averaging_schemes import self_consistent_function as scalar_ssc
from burnman.classes.anisotropy import (
    CubicMaterial,
    IsotropicMaterial,
    TetragonalMaterial,
)
from burnman.tools.eos import check_eos_consistency
from burnman.utils.anisotropy import (
    contract_stiffnesses,
    voigt_notation_to_stiffness_tensor,
)
from test_anisotropicmineral import make_mineral
from util import BurnManTest


def isotropic_tensor(bulk, shear):
    return IsotropicMaterial(
        1.0, [bulk - 2.0 * shear / 3.0, shear]
    ).isentropic_stiffness_tensor


class SelfConsistent(BurnManTest):
    def test_one_isotropic_phase(self):
        for k, g in [(160.0, 100.0), (160.0e9, 100.0e9)]:
            tensor = isotropic_tensor(k, g)
            self.assertArraysAlmostEqual(
                avg.self_consistent_function([2.0], [tensor]), [k, g], tol=1.0e-12
            )

    def test_isotropic_multiphase_limit(self):
        volumes = [2.0, 3.0, 5.0]
        bulk, shear = [160.0, 80.0, 240.0], [100.0, 30.0, 60.0]
        tensors = [isotropic_tensor(k, g) for k, g in zip(bulk, shear)]
        self.assertArraysAlmostEqual(
            avg.self_consistent_function(volumes, tensors),
            scalar_ssc(volumes, bulk, shear),
            tol=1.0e-9,
        )

    def test_cubic_crystal_equation(self):
        # Independent cubic polynomial, Berryman, equation (40):
        # https://digital.library.unt.edu/ark:/67531/metadc837275/m2/1/high_res_d/1019302.pdf
        for c11, c12, c44 in [
            (168.4, 121.4, 75.4),
            (100.0, 99.0, 60.0),
            (140.0, 80.0, 30.0),
        ]:
            with self.subTest(c11=c11, c12=c12, c44=c44):
                bulk = (c11 + 2.0 * c12) / 3.0
                mu = (c11 - c12) / 2.0
                roots = np.roots(
                    [
                        8.0,
                        9.0 * bulk + 4.0 * mu,
                        -3.0 * c44 * (bulk + 4.0 * mu),
                        -6.0 * c44 * bulk * mu,
                    ]
                )
                expected_shear = next(
                    r.real for r in roots if abs(r.imag) < 1.0e-8 and r.real > 0.0
                )
                tensor = CubicMaterial(1.0, [c11, c12, c44]).isentropic_stiffness_tensor
                self.assertArraysAlmostEqual(
                    avg.self_consistent_function([1.0], [tensor]),
                    [bulk, expected_shear],
                    tol=1.0e-9,
                )

    def test_published_tetragonal_urea(self):
        # Strongly anisotropic tetragonal example from the same paper,
        # Table 5: input stiffnesses and independently tabulated SSC moduli.
        tensor = TetragonalMaterial(
            1.0, [21.7, 8.9, 24.0, 53.2, 6.26, 0.45]
        ).isentropic_stiffness_tensor
        actual = avg.self_consistent_function([1.0], [tensor])
        for value, reference in zip(actual, [16.4761, 3.9137]):
            self.assertAlmostEqual(value, reference, delta=5.1e-5)

    def test_rotation_invariance(self):
        rng = np.random.default_rng(190)
        matrix = rng.normal(size=(6, 6))
        tensor = matrix.T @ matrix + np.eye(6)
        rotation = Rotation.from_rotvec([0.3, -0.7, 0.1]).as_matrix()
        full_tensor = voigt_notation_to_stiffness_tensor(tensor)
        rotated = contract_stiffnesses(
            np.einsum(
                "ia,jb,kc,ld,abcd->ijkl",
                rotation,
                rotation,
                rotation,
                rotation,
                full_tensor,
            )
        )
        self.assertArraysAlmostEqual(
            avg.self_consistent_function([1.0], [rotated]),
            avg.self_consistent_function([1.0], [tensor]),
            tol=1.0e-9,
        )

    def test_volume_units_phase_order_and_absent_phases(self):
        tensors = np.array(
            [
                CubicMaterial(1.0, [168.4, 121.4, 75.4]).isentropic_stiffness_tensor,
                isotropic_tensor(80.0, 30.0),
            ]
        )
        expected = avg.self_consistent_function([2.0, 3.0], tensors)
        self.assertArraysAlmostEqual(
            avg.self_consistent_function([3.0e-6, 2.0e-6], tensors[::-1]),
            expected,
            tol=1.0e-10,
        )
        self.assertArraysAlmostEqual(
            np.array(avg.self_consistent_function([2.0, 3.0], tensors * 1.0e9)) / 1.0e9,
            expected,
            tol=1.0e-10,
        )
        self.assertArraysAlmostEqual(
            avg.self_consistent_function(
                [2.0, 3.0, 0.0], [*tensors, np.full((6, 6), np.nan)]
            ),
            expected,
            tol=1.0e-10,
        )
        self.assertArraysAlmostEqual(
            avg.self_consistent_function(
                [1.0, 1.0, 3.0], [tensors[0], tensors[0], tensors[1]]
            ),
            expected,
            tol=1.0e-10,
        )

    def test_invalid_inputs(self):
        tensor = isotropic_tensor(160.0, 100.0)
        asymmetric = tensor.copy()
        asymmetric[0, 1] += 1.0
        for volumes, tensors in [
            ([], []),
            ([1.0], [np.eye(3)]),
            ([0.0], [tensor]),
            ([-1.0], [tensor]),
            ([np.nan], [tensor]),
            ([np.inf], [tensor]),
            ([1.0], [np.full((6, 6), np.nan)]),
            ([1.0], [-tensor]),
            ([1.0], [np.zeros((6, 6))]),
            ([1.0], [asymmetric]),
            ([1.0], [tensor.astype(complex) + 1.0j]),
        ]:
            with self.subTest(volumes=volumes, tensors=tensors):
                with self.assertRaises(ValueError):
                    avg.self_consistent_function(volumes, tensors)

    def test_scalar_schemes_reject_anisotropic_phases(self):
        rock = burnman.Composite([make_mineral()], [1.0])
        rock.set_state(10.0e9, 1500.0)

        for scheme in (rock.averaging_scheme, "SelfConsistent"):
            rock.set_averaging_scheme(scheme)
            scheme_name = type(rock.averaging_scheme).__name__
            for name in ("K_eff", "G_eff", "v_p", "v_phi", "v_s"):
                with self.subTest(scheme=scheme_name, name=name):
                    with self.assertRaisesRegex(
                        NotImplementedError, "Scalar averaging schemes do not support"
                    ):
                        getattr(rock, name)

    def test_anisotropic_mineral_composite(self):
        mineral = make_mineral()
        rock = burnman.Composite([mineral], [1.0])
        rock.set_averaging_scheme(avg.SelfConsistent())
        for p, t in [(10.0e9, 1500.0), (60.0e9, 1800.0)]:
            rock.set_state(p, t)
            expected = avg.self_consistent_function(
                [1.0], [mineral.isentropic_stiffness_tensor]
            )
            self.assertArraysAlmostEqual(
                [rock.K_eff, rock.G_eff], expected, tol=1.0e-10
            )
            self.assertFloatEqual(
                rock.v_p,
                np.sqrt((rock.K_eff + 4.0 * rock.G_eff / 3.0) / rock.density),
                tol=1.0e-12,
            )
            self.assertFloatEqual(
                rock.v_s, np.sqrt(rock.G_eff / rock.density), tol=1.0e-12
            )
            self.assertTrue(
                check_eos_consistency(rock, P=p, T=t, including_shear_properties=False)
            )
        self.assertMaterialAmountScaling(
            rock, extra_properties=("K_eff", "G_eff", "v_p", "v_s")
        )

    def test_standard_phases_and_scheme_cache(self):
        phases = [
            burnman.minerals.SLB_2024.periclase(),
            burnman.minerals.SLB_2024.mg_perovskite(),
        ]
        rock = burnman.Composite(phases, [0.3, 0.7])
        scheme = avg.SelfConsistent()
        rock.set_averaging_scheme(scheme)
        rock.set_state(120.0e9, 2500.0)
        with patch.object(
            scheme, "average_moduli", wraps=scheme.average_moduli
        ) as solve:
            tensor_result = [rock.K_eff, rock.G_eff]
            self.assertGreater(rock.v_p, rock.v_s)
            self.assertEqual(solve.call_count, 1)
            rock.set_state(80.0e9, 2000.0)
            self.assertGreater(rock.K_eff, 0.0)
            self.assertEqual(solve.call_count, 2)
        rock.set_state(120.0e9, 2500.0)
        rock.set_averaging_scheme("SelfConsistent")
        self.assertArraysAlmostEqual(
            [rock.K_eff, rock.G_eff], tensor_result, tol=1.0e-9
        )

    def test_mixed_anisotropic_and_standard_phases(self):
        crystal, scalar = make_mineral(), burnman.minerals.SLB_2024.periclase()
        rock = burnman.Composite([crystal, scalar], [0.7, 0.3])
        rock.set_averaging_scheme(avg.SelfConsistent())
        rock.set_state(10.0e9, 1500.0)
        expected = avg.self_consistent_function(
            rock.phase_volumes,
            [
                crystal.isentropic_stiffness_tensor,
                isotropic_tensor(scalar.K_S, scalar.G),
            ],
        )
        self.assertArraysAlmostEqual([rock.K_eff, rock.G_eff], expected, tol=1.0e-10)


if __name__ == "__main__":
    unittest.main()
