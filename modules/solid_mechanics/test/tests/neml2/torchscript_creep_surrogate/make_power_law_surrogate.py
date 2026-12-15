#!/usr/bin/env python3
#* This file is part of the MOOSE framework
#* https://mooseframework.inl.gov
#*
#* All rights reserved, see COPYRIGHT for full restrictions
#* https://github.com/idaholab/moose/blob/master/COPYRIGHT
#*
#* Licensed under LGPL 2.1, please see LICENSE for details
#* https://www.gnu.org/licenses/lgpl-2.1.html

"""Write a placeholder TorchScript creep model for ``TorchScriptCreepSurrogate``.

``TorchScriptCreepSurrogate`` (modules/solid_mechanics/data/neml2/TorchScriptCreepSurrogate.py) loads a
TorchScript file with ``torch.jit.load`` and calls it on a raw input matrix ``X`` of shape
``(N, 6)`` with the columns

    [evm, rhom, rhoi, temperature, vmJ2, flux]
     -     m^-2  m^-2  K            MPa    dpa/s

The module returns a matrix ``Y`` of shape ``(N, 3)`` with the columns

    [devm_dt, drhom_dt, drhoi_dt]
     1/s       m^-2/s    m^-2/s

A trained surrogate behind that interface can be a much more complex model, for example a
mixture of neural networks. This script writes a
stand-in with the same interface, so the NEML2 wiring can be tested without the trained file.
The stand-in is a power-law creep law,

    devm_dt = rate_ref * (vmJ2 / stress_ref)^n * exp(-Q / R * (1 / T - 1 / T_ref)),

with no dependence on the strain, the densities or the flux. The density rates are zero.
The rate is the same as the usual form A * vmJ2^n * exp(-Q / (R T)), written relative to a
reference state so the parameters stay readable. At constant stress and temperature the rate is
constant, so the strain grows as ``evm = evm_0 + devm_dt * t``.

Usage:

    python3 make_power_law_surrogate.py [--out FILE] [--rate-ref R] [--n N] [--Q Q] ...

The default parameters are generic, not fitted to any material.
"""

import argparse
import math
import sys
from pathlib import Path

import torch

#: Universal gas constant (J/mol/K).
GAS_CONSTANT = 8.314462618

#: Column order of the input matrix (the same order as the real surrogate).
INPUT_COLUMNS = ("evm", "rhom", "rhoi", "temperature", "vmJ2", "flux")

#: Column order of the output matrix (the same order as the real surrogate).
OUTPUT_COLUMNS = ("devm_dt", "drhom_dt", "drhoi_dt")

#: Default parameters. Generic values, not fitted to a material.
DEFAULTS = {
    "rate_ref": 1.0e-2,  # creep rate at the reference state (1/s)
    "stress_ref": 250.0,  # reference von Mises stress (MPa)
    "temperature_ref": 1000.0,  # reference temperature (K)
    "n": 5.0,  # stress exponent (-)
    "Q": 3.0e5,  # activation energy (J/mol)
}


class PowerLawCreep(torch.nn.Module):
    """Power-law creep law with the input and output layout of the creep surrogate."""

    def __init__(self, rate_ref, stress_ref, temperature_ref, n, Q):
        super().__init__()
        self.rate_ref = float(rate_ref)
        self.stress_ref = float(stress_ref)
        self.temperature_ref = float(temperature_ref)
        self.n = float(n)
        # Q / R (K), so the exponent below needs no further constants.
        self.activation_temperature = float(Q) / GAS_CONSTANT

    def forward(self, X: torch.Tensor) -> torch.Tensor:
        # The same shape check as the real surrogate.
        if X.dim() != 2 or X.shape[1] != 6:
            raise ValueError("X must have shape (N, 6)")
        # Evaluate in double precision so the float32 result is accurate to rounding.
        X64 = X.to(torch.float64)
        temperature = torch.clamp(X64[:, 3], min=1.0)  # keep 1 / T finite
        stress = torch.clamp(X64[:, 4], min=0.0)  # a negative stress has no meaning here
        arrhenius = torch.exp(
            -self.activation_temperature * (1.0 / temperature - 1.0 / self.temperature_ref)
        )
        rate = self.rate_ref * torch.pow(stress / self.stress_ref, self.n) * arrhenius
        zero = torch.zeros_like(rate)
        return torch.stack([rate, zero, zero], dim=1).to(torch.float32)


def closed_form_rate(stress, temperature, rate_ref, stress_ref, temperature_ref, n, Q):
    """The rate (1/s) the module returns, in plain Python, for use in test scripts."""
    return (
        rate_ref
        * (stress / stress_ref) ** n
        * math.exp(-Q / GAS_CONSTANT * (1.0 / temperature - 1.0 / temperature_ref))
    )


def main(argv=None):
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--out",
        type=Path,
        default=here / "power_law_creep.pt",
        help="the TorchScript file to write",
    )
    parser.add_argument("--rate-ref", type=float, default=DEFAULTS["rate_ref"], help="1/s")
    parser.add_argument("--stress-ref", type=float, default=DEFAULTS["stress_ref"], help="MPa")
    parser.add_argument("--temperature-ref", type=float, default=DEFAULTS["temperature_ref"], help="K")
    parser.add_argument("--n", type=float, default=DEFAULTS["n"], help="stress exponent")
    parser.add_argument("--Q", type=float, default=DEFAULTS["Q"], help="activation energy, J/mol")
    args = parser.parse_args(argv)

    module = PowerLawCreep(
        args.rate_ref, args.stress_ref, args.temperature_ref, args.n, args.Q
    ).eval()
    scripted = torch.jit.script(module)

    # Check the scripted module against the plain Python formula before saving it.
    X = torch.tensor(
        [
            [1e-8, 6.0e12, 1.0e13, 1000.0, 250.0, 6.2e-7],
            [1e-3, 5.0e12, 9.0e12, 850.0, 200.0, 1.0e-7],
            [1e-2, 4.0e12, 1.1e13, 700.0, 100.0, 9.0e-7],
        ]
    )
    Y = scripted(X)
    for row, y in zip(X.tolist(), Y.tolist()):
        expected = closed_form_rate(
            row[4], row[3], args.rate_ref, args.stress_ref, args.temperature_ref, args.n, args.Q
        )
        if not math.isclose(y[0], expected, rel_tol=1e-6) or y[1] != 0.0 or y[2] != 0.0:
            sys.exit(f"Self-check failed for input {row}: got {y}, expected [{expected}, 0, 0]")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    scripted.save(str(args.out))
    print(f"Wrote {args.out}")
    print(
        f"devm_dt = {args.rate_ref:g} * (vmJ2 / {args.stress_ref:g})^{args.n:g}"
        f" * exp(-{args.Q:g} / R * (1 / T - 1 / {args.temperature_ref:g}))"
    )


if __name__ == "__main__":
    main()
