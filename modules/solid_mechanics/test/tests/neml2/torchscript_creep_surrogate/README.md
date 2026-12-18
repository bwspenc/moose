# TorchScript creep surrogate in NEML2

This directory tests `TorchScriptCreepSurrogate`, a NEML2 v3 Python model.
The model is `modules/solid_mechanics/data/neml2/TorchScriptCreepSurrogate.py`.
It wraps any TorchScript file that has the interface below.

- Input: `(N, 6)`, raw `[evm, rhom, rhoi, temperature, vmJ2, flux]`.
  The units are: strain (-), densities (m^-2), K, MPa, dpa/s.
- Output: `(N, 3)`, raw `[devm_dt, drhom_dt, drhoi_dt]` (1/s, m^-2/s, m^-2/s).

The model reads the file named by `model_file_name`.
All input and output scaling happens inside the file.

## Placeholder model

`make_power_law_surrogate.py` writes a power-law creep model with this interface.
The density rates are zero.
A trained model can replace it, because the NEML2 model sees only the interface.
To use a trained model, set `model_file` in `power_law_surrogate_model.i`.
The path is relative to the run directory.

`power_law_native.i` runs the same problem with the built-in NEML2 `PerzynaPlasticFlowRate`.
Both runs write `power_law_out.csv` and are compared with `gold/power_law_out.csv`, which holds the closed-form strain history.
The native model matches the placeholder at the reference temperature only.

Run the tests with `./run_tests --re torchscript_creep` from `modules/solid_mechanics`.

## Requirements

- MOOSE configured with `--with-libtorch` and `--with-neml2`.
- NEML2 and torch from pip with matching versions.
- The cpp-eager route needs libpython loaded in the executable.
