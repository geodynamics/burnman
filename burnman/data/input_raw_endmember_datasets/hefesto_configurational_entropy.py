# This file is part of BurnMan - a thermoelastic and thermodynamic toolkit
# for the Earth and Planetary Sciences
# Copyright (C) 2026 by the BurnMan team, released under the GNU GPL v2 or later.

"""Configurational entropy of the endmembers in HeFESTo parameter files."""

from math import fsum, log
import re

from burnman.constants import gas_constant
from burnman.utils.chemistry import dictionarize_formula


def endmember_configurational_entropy(formula):
    """Return the ideal entropy of all mixed sites in J/(mol K)."""
    contributions = []
    # Parentheses identify mixed sites. Separate, ordered sites and the
    # square-bracketed sites that HeFESTo excludes do not contribute.
    for site in re.findall(r"\(([^()]*)\)", formula):
        counts = dictionarize_formula(site.replace("_", "")).values()
        total = sum(counts)
        contributions.extend(count * log(total / count) for count in counts if count)
    return round(gas_constant * fsum(contributions), 10)
