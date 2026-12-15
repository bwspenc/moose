#!/usr/bin/env python3
#* This file is part of the MOOSE framework
#* https://mooseframework.inl.gov
#*
#* All rights reserved, see COPYRIGHT for full restrictions
#* https://github.com/idaholab/moose/blob/master/COPYRIGHT
#*
#* Licensed under LGPL 2.1, please see LICENSE for details
#* https://www.gnu.org/licenses/lgpl-2.1.html

"""Compare the placeholder power-law surrogate with the built-in NEML2 power-law model.

power_law_surrogate.i (TorchScriptCreepSurrogate wrapping the TorchScript placeholder) and
power_law_native.i (PerzynaPlasticFlowRate) solve the same single-element problem. The stress
and temperature are constant, so the creep rate is constant and the strain is

    evm(t) = evm_0 + rate * t,    rate = rate_ref * (stress / stress_ref)^n.

The tests check both outputs against this closed form and against each other.
"""

import csv
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent

# The operating point of the decks and the defaults of make_power_law_surrogate.py.
RATE_REF = 1.0e-2  # (1/s) rate at the reference stress and temperature
STRESS_REF = 250.0  # (MPa) reference von Mises stress
STRESS = 250.0  # (MPa) applied von Mises stress, STRESS in the decks
N = 5.0  # (-) stress exponent
EVM_0 = 1.0e-8  # (-) initial strain, init_ep in the decks
RATE = RATE_REF * (STRESS / STRESS_REF) ** N  # (1/s) closed-form creep rate


def read(name):
    """Read a CSV file into a dict of column name -> list of floats."""
    with open(HERE / name, newline="") as f:
        rows = list(csv.DictReader(f))
    return {key: [float(row[key]) for row in rows] for key in rows[0]}


class TestPowerLawCreep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.surrogate = read("power_law_surrogate_out.csv")
        cls.native = read("power_law_native_out.csv")

    def check_closed_form(self, data, rel_tol):
        # The reported rate is the closed-form rate at every step after the first.
        for rate in data["plastic_strain_rate"][1:]:
            self.assertAlmostEqual(rate / RATE, 1.0, delta=rel_tol)
        # The strain is the closed-form strain at every time.
        for t, evm in zip(data["time"][1:], data["plastic_strain"][1:]):
            self.assertAlmostEqual(evm, EVM_0 + RATE * t, delta=rel_tol * RATE * t + 1e-12)

    def test_surrogate_closed_form(self):
        # The placeholder returns float32, so the tolerance is a few float32 epsilons.
        self.check_closed_form(self.surrogate, 1e-6)

    def test_native_closed_form(self):
        self.check_closed_form(self.native, 1e-9)

    def test_surrogate_matches_native(self):
        self.assertEqual(self.surrogate["time"], self.native["time"])
        for a, b in zip(self.surrogate["plastic_strain"], self.native["plastic_strain"]):
            self.assertAlmostEqual(a, b, delta=1e-6 * max(abs(b), 1e-3))

    def test_placeholder_densities_constant(self):
        # The placeholder returns zero density rates, so the densities stay at their initial values.
        for key, value in (("rhoc", 6.0e12), ("rhow", 1.0e13)):
            for x in self.surrogate[key][1:]:
                self.assertAlmostEqual(x / value, 1.0, delta=1e-9)


if __name__ == "__main__":
    unittest.main()
