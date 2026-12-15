"""NEML2 v3 model: creep-rate surrogate stored as a TorchScript file.

This model is imported into the embedded cpp-eager interpreter via a NEML2Action
``load`` parameter, which resolves this file on the application's data search
path (the solid mechanics module registers its ``data`` directory, so a deck
references it as ``load = 'neml2/TorchScriptCreepSurrogate.py'``).

It wraps a trained TorchScript surrogate, given by the ``model_file_name`` option.
Any TorchScript module with the interface below works, so a trained network and a
simple analytic placeholder can replace each other (see
``test/tests/neml2/torchscript_creep_surrogate``). This single model produces all
three creep rates.

I/O contract (raw physical units in and out -- ALL normalization is baked inside
the ``.pt``; unlike the old hand-coded C++ this wrapper does no transforms and no
clamps):

- Surrogate input  ``X (N, 6)`` in this column order
  ``[evm, rhom, rhoi, temperature, vmJ2, flux]``
  (evm = equivalent creep strain; rhom = mobile dislocation density; rhoi =
  immobile dislocation density; temperature [K]; vmJ2 = von Mises stress [MPa];
  flux [dpa/s]). The module may require shape ``(N, 6)`` and may cast to float32
  internally.
- Surrogate output ``Y (N, 3)`` in order ``[devm_dt, drhom_dt, drhoi_dt]``
  (physical rates per second).

Density mapping: mobile ``rhom`` <-> ``cell`` dislocation
density, immobile ``rhoi`` <-> ``wall`` dislocation density. So the surrogate's
``drhom_dt`` (output col 1) is reported as ``cell_dislocation_density_rate`` and
``drhoi_dt`` (col 2) as ``wall_dislocation_density_rate``. The existing deck
``cell_*`` / ``wall_*`` option and variable names are kept unchanged.

The first-order chain rule for the implicit radial-return / backward-Euler solve
is supplied by :meth:`~neml2.models.model.Model.request_AD` -- reverse-mode
autodiff straight through the TorchScript module, mirroring the canonical
``SurrogateFlowRate`` fixture. The leaf therefore writes only a value ``forward``
(no ``v=`` branch): ``request_AD`` covers every ``(output, input)`` pair, so
``Model.__call__`` intercepts any ``v`` seed before ``forward`` is reached.

Note: a trained surrogate may amplify float32 noise (for example through a
fractional-power output decode), so comparison tolerances against it can be loose.
"""

from __future__ import annotations

import torch

from neml2.factory import register_neml2_object
from neml2.models.model import Model
from neml2.schema import HitSchema, input, option, output
from neml2.types import Scalar


@register_neml2_object("TorchScriptCreepSurrogate")
class TorchScriptCreepSurrogate(Model):
    """Creep-rate TorchScript surrogate, differentiated by ``request_AD``.

    Six Scalar inputs (equivalent plastic/creep strain, von Mises stress, cell
    (mobile) and wall (immobile) dislocation densities, temperature, flux) and
    three Scalar rate outputs (equivalent plastic strain rate, cell and wall
    dislocation density rates). The trained network maps raw physical inputs to
    raw physical rates; ``request_AD`` (declared in :meth:`__post_init__`)
    supplies the first-order chain rule the composition needs.
    """

    hit = HitSchema(
        input(
            "equivalent_plastic_strain",
            Scalar,
            "The equivalent (creep) plastic strain",
        ),
        input("von_mises_stress", Scalar, "The von Mises stress [MPa]"),
        input(
            "cell_dislocation_density",
            Scalar,
            "The cell (mobile) dislocation density",
        ),
        input(
            "wall_dislocation_density",
            Scalar,
            "The wall (immobile) dislocation density",
        ),
        input("temperature", Scalar, "The temperature [K]"),
        input("flux", Scalar, "The irradiation flux [dpa/s]"),
        output(
            "equivalent_plastic_strain_rate",
            Scalar,
            "The equivalent plastic strain rate [1/s]",
        ),
        output(
            "cell_dislocation_density_rate",
            Scalar,
            "The cell (mobile) dislocation density rate [1/s]",
        ),
        output(
            "wall_dislocation_density_rate",
            Scalar,
            "The wall (immobile) dislocation density rate [1/s]",
        ),
        option(
            "model_file_name", str, "The name of the TorchScript model file", attr="_model_file"
        ),
    )

    # Auto-declared by the schema. ``_model_file`` is the ``.pt`` path (opened by
    # torch.jit.load, resolved relative to the run directory).
    _model_file: str
    # The surrogate is an nn.Module attribute, not a NEML2 parameter.
    _surrogate: torch.jit.ScriptModule

    def __post_init__(self) -> None:
        self._surrogate = torch.jit.load(self._model_file)
        self._surrogate.eval()
        # Auto-derive the first-order chain rule for all (output, input) pairs.
        # The composition chains only the pairs it needs; unused pairs contribute
        # structural zeros, which is harmless.
        self.request_AD()

    def forward(  # type: ignore[override]
        self,
        equivalent_plastic_strain: Scalar,
        von_mises_stress: Scalar,
        cell_dislocation_density: Scalar,
        wall_dislocation_density: Scalar,
        temperature: Scalar,
        flux: Scalar,
        *nl_params: Scalar,
        v=None,
    ):
        # ML-surrogate raw-tensor boundary: the network consumes/produces raw
        # ``torch.Tensor``; unwrap to feed it and re-wrap the result. request_AD
        # differentiates straight through this boundary (the grad-tracking input
        # leaf it swaps in is exactly ``.data``). Columns are assembled in the
        # input order [evm, rhom, rhoi, T, vmJ2, flux] (cell<->rhom, wall<->rhoi).
        cols = torch.broadcast_tensors(
            equivalent_plastic_strain.data,  # evm      # data-ok ML-surrogate boundary
            cell_dislocation_density.data,   # rhom (mobile <-> cell)
            wall_dislocation_density.data,   # rhoi (immobile <-> wall)
            temperature.data,                # temperature [K]
            von_mises_stress.data,           # vmJ2 [MPa]
            flux.data,                       # flux [dpa/s]
        )
        batch_shape = cols[0].shape
        # Flatten leading batch dims to a 2-D (M, 6) to satisfy the .pt's
        # dim()==2 / shape[1]==6 assertion, then restore the batch shape.
        X = torch.stack([c.reshape(-1) for c in cols], dim=1)
        # The surrogate casts to float32 internally and returns float32; NEML2
        # typed algebra is float64, so cast the rates back up.
        y = self._surrogate(X).to(torch.float64)
        return (
            Scalar(y[:, 0].reshape(batch_shape)),  # devm_dt  -> eq. plastic strain rate
            Scalar(y[:, 1].reshape(batch_shape)),  # drhom_dt -> cell (mobile) rate
            Scalar(y[:, 2].reshape(batch_shape)),  # drhoi_dt -> wall (immobile) rate
        )


__all__ = ["TorchScriptCreepSurrogate"]
