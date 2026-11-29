# This file is part of BurnMan - a thermoelastic and thermodynamic toolkit
# for the Earth and Planetary Sciences
# Copyright (C) 2012 - 2026 by the BurnMan team, released under the GNU
# GPL v2 or later.

import numpy as np
from scipy.optimize import least_squares


class AveragingScheme:
    """
    Interface for averaging phase stiffness tensors into scalar moduli.

    Phase tensors use engineering Voigt notation, ordered
    (11, 22, 33, 23, 13, 12). Each phase is assumed to have
    a uniform distribution of crystallographic orientations.
    Methods take phase volumes and an array of stiffness
    matrices with shape (n_phases, 6, 6).
    """

    def average_bulk_moduli(self, volumes, stiffness_tensors):
        """
        Returns the effective bulk modulus in the input stiffness units.
        """
        raise NotImplementedError

    def average_shear_moduli(self, volumes, stiffness_tensors):
        """
        Returns the effective shear modulus in the input stiffness units.
        """
        raise NotImplementedError

    def average_moduli(self, volumes, stiffness_tensors):
        """
        Returns the effective bulk and shear moduli as a pair.
        """
        return (
            self.average_bulk_moduli(volumes, stiffness_tensors),
            self.average_shear_moduli(volumes, stiffness_tensors),
        )


class SelfConsistent(AveragingScheme):
    """
    Spherical self-consistent estimate for randomly oriented crystals.

    Each grain is embedded in an unknown effective isotropic medium.
    The properties of that medium are solved for self-consistently,
    on the basis that there is no preferred orientation of the
    constituent grains. The resulting effective moduli are isotropic.

    This method uses the anisotropic properties of each phase.
    If any of the phases do not have anisotropic properties,
    they are treated as isotropic.

    The reference medium has the effective stiffness, as in
    :cite:`Zaoui2002` (Eq. 20).
    See :ref:`ref-spherical-self-consistent-derivation`
    for the equations solved by :func:`self_consistent_function`.
    """

    def average_bulk_moduli(self, volumes, stiffness_tensors):
        """
        Returns the self-consistent bulk modulus.
        """
        return self.average_moduli(volumes, stiffness_tensors)[0]

    def average_shear_moduli(self, volumes, stiffness_tensors):
        """
        Returns the self-consistent shear modulus.
        """
        return self.average_moduli(volumes, stiffness_tensors)[1]

    def average_moduli(self, volumes, stiffness_tensors):
        """
        Solves the coupled bulk and shear equations together.
        """
        return self_consistent_function(volumes, stiffness_tensors)


def self_consistent_function(phase_volume, stiffness_tensors):
    r"""
    Estimate the effective bulk and shear moduli of an aggregate of
    randomly oriented spherical grains, following :cite:`Zaoui2002`.

    See :ref:`ref-spherical-self-consistent-derivation` for the
    derivation and the role of the Reuss and Voigt bounds in the solver.

    :param phase_volume: Finite, nonnegative phase volumes, with positive
        total. Volume fractions are also accepted.
    :type phase_volume: array_like, shape (n_phases,)
    :param stiffness_tensors: Symmetric, positive-definite stiffness
        matrices in engineering Voigt notation (11, 22, 33, 23, 13, 12),
        normally in Pa. Zero-volume phases are ignored. Roundoff in
        matrix symmetry is removed before solving.
    :type stiffness_tensors: array_like, shape (n_phases, 6, 6)
    :returns: Effective bulk and shear moduli :math:`(K,G)`, in the
        input stiffness units.
    :rtype: tuple of floats
    :raises ValueError: For invalid volumes or occupied phase tensors.
    :raises RuntimeError: If the coupled equations cannot be satisfied.
    """
    volumes = np.asarray(phase_volume, dtype=float)
    tensors = np.asarray(stiffness_tensors)
    if volumes.ndim != 1 or volumes.size == 0 or tensors.shape != (volumes.size, 6, 6):
        raise ValueError("Expected phase volumes (n,) and stiffness tensors (n, 6, 6).")
    if not np.all(np.isfinite(volumes)) or np.any(volumes < 0.0):
        raise ValueError("Phase volumes must be finite and nonnegative.")

    # Discard absent phases before checking their stiffnesses.
    occupied = volumes > 0.0
    if not np.any(occupied):
        raise ValueError("At least one phase must have positive volume.")
    volumes, tensors = volumes[occupied], tensors[occupied]
    if not np.isrealobj(tensors) or not np.all(np.isfinite(tensors)):
        raise ValueError("Occupied phase stiffness tensors must be real and finite.")
    tensors = np.asarray(tensors, dtype=float)

    # Solve for moduli in units of the largest stiffness entry
    # so the solver tolerances are independent of the input pressure units.
    fractions = volumes / np.max(volumes)
    fractions /= np.sum(fractions)
    stiffness_scale = np.max(np.abs(tensors))
    if stiffness_scale == 0.0:
        raise ValueError("Occupied phase stiffness tensors must be positive definite.")
    tensors = tensors / stiffness_scale
    transposed = tensors.transpose(0, 2, 1)
    if np.max(np.abs(tensors - transposed)) > 1.0e-10:
        raise ValueError("Occupied phase stiffness tensors must be symmetric.")
    tensors = 0.5 * (tensors + transposed)

    # Convert engineering Voigt stiffnesses to Kelvin notation by scaling
    # the shear rows and columns by sqrt(2).
    shear_factor = np.sqrt(2.0)
    kelvin_factors = np.array([1.0, 1.0, 1.0, shear_factor, shear_factor, shear_factor])
    kelvin_stiffnesses = tensors * (kelvin_factors[:, None] * kelvin_factors[None, :])
    if np.any(np.linalg.eigvalsh(kelvin_stiffnesses) <= 0.0):
        raise ValueError("Occupied phase stiffness tensors must be positive definite.")

    # Volumetric and deviatoric projectors from Zaoui (2002), Eq. (19).
    volumetric_direction = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]) / np.sqrt(3.0)
    volumetric_projector = np.outer(volumetric_direction, volumetric_direction)
    deviatoric_projector = np.eye(6) - volumetric_projector

    def average_isotropic_coefficients(matrices):
        """Return the volume averages of the coefficients along J and D."""
        volumetric = np.einsum(
            "i,nij,j->n", volumetric_direction, matrices, volumetric_direction
        )
        # D = I - J and has rank five, so tr(D M)/5 is its coefficient.
        deviatoric = (np.trace(matrices, axis1=1, axis2=2) - volumetric) / 5.0
        coefficients = np.array([volumetric, deviatoric])
        return fractions @ coefficients.T

    # Zaoui (2002), Eqs. (25) and (26), bound the moduli using the Reuss
    # compliance average and the Voigt stiffness average, respectively.
    # Project onto J and D to obtain the bulk and shear bounds.
    modulus_factors = np.array([3.0, 2.0])
    voigt_bounds = average_isotropic_coefficients(kelvin_stiffnesses) / modulus_factors
    reuss_compliance = average_isotropic_coefficients(np.linalg.inv(kelvin_stiffnesses))
    reuss_bounds = 1.0 / (reuss_compliance * modulus_factors)

    # A modulus with the same upper and lower bounds
    # (i.e., Reuss = Voigt, like for cubic crystals) is already determined.
    # We only fit the free moduli because least_squares requires
    # strictly separated bounds.
    fixed = voigt_bounds - reuss_bounds <= 1.0e-12 * voigt_bounds
    free = ~fixed
    moduli = 0.5 * (reuss_bounds + voigt_bounds)

    def residual(log_free_moduli):
        # The solver works in logarithms of the free moduli to keep them positive.
        trial_moduli = moduli.copy()
        trial_moduli[free] = np.exp(log_free_moduli)
        bulk, shear = trial_moduli

        # The shear shift zeta comes from the spherical polarization tensor
        # derived from Zaoui (2002), Eq. (19).
        zeta = shear * (9.0 * bulk + 8.0 * shear) / (6.0 * (bulk + 2.0 * shear))

        # Rewrite Eq. (18) as A_i = (C_i + P^-1 - C)^-1 P^-1, with
        # P^-1 - C = 4G J + 2 zeta D.
        # Invert the symmetric shifted stiffness for better conditioning
        # near soft crystal modes.
        shifted_stiffnesses = (
            kelvin_stiffnesses
            + 4.0 * shear * volumetric_projector
            + 2.0 * zeta * deviatoric_projector
        )
        shifted_compliance_coefficients = average_isotropic_coefficients(
            np.linalg.inv(shifted_stiffnesses)
        )
        # P^-1 scales the volumetric and deviatoric coefficients separately.
        # Eq. (20) at self-consistency requires the mean A_i to equal J + D,
        # so both coefficients must equal one.
        inverse_polarization_coefficients = np.array(
            [3.0 * bulk + 4.0 * shear, 2.0 * (shear + zeta)]
        )
        return shifted_compliance_coefficients * inverse_polarization_coefficients - 1.0

    if np.any(free):
        solution = least_squares(
            residual,
            np.log(moduli[free]),
            bounds=(np.log(reuss_bounds[free]), np.log(voigt_bounds[free])),
            ftol=1.0e-13,
            xtol=1.0e-13,
            gtol=1.0e-13,
            max_nfev=200,
        )
        if not solution.success or np.max(np.abs(residual(solution.x))) > 1.0e-9:
            raise RuntimeError(
                "Anisotropic self-consistent averaging did not converge."
            )
        moduli[free] = np.exp(solution.x)
    return tuple(float(value * stiffness_scale) for value in moduli)
