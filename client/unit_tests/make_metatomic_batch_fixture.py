#!/usr/bin/env python3
"""Export synthetic anisotropic Metatomic models for batch-path unit tests.

Produces a float64 TorchScript AtomisticModel that exposes:
  - energy (per-system or per-atom): anisotropic quadratic potential
  - non_conservative_force (per-atom): anisotropic force intentionally
    different from -dE/dr so autograd fallbacks fail loudly
  - energy_uncertainty (per-atom): anisotropic positive per-atom uncertainty
    distinct across atoms and systems
"""

from __future__ import annotations

import argparse
from typing import Dict, List, Optional

import torch
import metatensor.torch as mts
from metatensor.torch import Labels, TensorBlock, TensorMap
import metatomic.torch as mta
from metatomic.torch import AtomisticModel, ModelMetadata, ModelOutput, System


class AnisotropicBatchTestModel(torch.nn.Module):
    def __init__(self, per_atom_energy: bool, permute_samples: bool) -> None:
        super().__init__()
        self.per_atom_energy = per_atom_energy
        self.permute_samples = permute_samples

    def forward(
        self,
        systems: List[System],
        outputs: Dict[str, ModelOutput],
        selected_atoms: Optional[Labels] = None,
    ) -> Dict[str, TensorMap]:
        if selected_atoms is not None:
            raise NotImplementedError("selected_atoms is not supported")

        device = systems[0].positions.device
        dtype = systems[0].positions.dtype
        n_systems = len(systems)

        sys_atom_rows: List[torch.Tensor] = []
        atom_energies: List[torch.Tensor] = []
        sys_energies: List[torch.Tensor] = []
        nc_forces: List[torch.Tensor] = []
        uncertainties: List[torch.Tensor] = []

        for s_idx, system in enumerate(systems):
            pos = system.positions
            n_atoms = pos.shape[0]
            x = pos[:, 0]
            y = pos[:, 1]
            z = pos[:, 2]

            # Anisotropic quadratic energy: E != E(R r) under generic SO(3) R
            e_atom = 0.5 * x * x + 1.5 * y * y + 3.0 * z * z + 0.1 * x * y
            atom_energies.append(e_atom.reshape(n_atoms, 1))
            sys_energies.append(e_atom.sum().reshape(1, 1))

            # Intentionally distinct from conservative -dE/dr and anisotropic
            fx = -2.5 * x + 0.7
            fy = -4.2 * y - 1.1
            fz = -0.8 * z + 2.3
            nc_forces.append(torch.stack([fx, fy, fz], dim=1).reshape(n_atoms, 3, 1))

            # Distinct positive per-atom uncertainty
            u_atom = (
                0.05 * torch.abs(x) + 0.03 * torch.abs(y) + 0.01 * torch.abs(z) + 0.02
            )
            uncertainties.append(u_atom.reshape(n_atoms, 1))

            s_col = torch.full((n_atoms,), s_idx, dtype=torch.int32, device=device)
            a_col = torch.arange(n_atoms, dtype=torch.int32, device=device)
            sys_atom_rows.append(torch.stack([s_col, a_col], dim=1))

        all_atom_samples_vals = torch.cat(sys_atom_rows, dim=0)
        all_atom_energies = torch.cat(atom_energies, dim=0)
        all_sys_energies = torch.cat(sys_energies, dim=0)
        all_nc_forces = torch.cat(nc_forces, dim=0)
        all_uncertainties = torch.cat(uncertainties, dim=0)
        all_sys_samples_vals = torch.arange(
            n_systems, dtype=torch.int32, device=device
        ).reshape(-1, 1)

        if self.permute_samples:
            atom_perm = torch.arange(
                all_atom_samples_vals.shape[0] - 1,
                -1,
                -1,
                dtype=torch.int64,
                device=device,
            )
            all_atom_samples_vals = all_atom_samples_vals.index_select(0, atom_perm)
            all_atom_energies = all_atom_energies.index_select(0, atom_perm)
            all_nc_forces = all_nc_forces.index_select(0, atom_perm)
            all_uncertainties = all_uncertainties.index_select(0, atom_perm)

            sys_perm = torch.arange(
                n_systems - 1, -1, -1, dtype=torch.int64, device=device
            )
            all_sys_samples_vals = all_sys_samples_vals.index_select(0, sys_perm)
            all_sys_energies = all_sys_energies.index_select(0, sys_perm)

        atom_samples = Labels(["system", "atom"], all_atom_samples_vals)
        sys_samples = Labels(["system"], all_sys_samples_vals)
        keys = Labels("_", torch.zeros((1, 1), dtype=torch.int32, device=device))
        energy_props = Labels(
            "energy", torch.zeros((1, 1), dtype=torch.int32, device=device)
        )
        xyz_comp = Labels(
            "xyz",
            torch.arange(3, dtype=torch.int32, device=device).reshape(-1, 1),
        )
        nc_props = Labels(
            "non_conservative_force",
            torch.zeros((1, 1), dtype=torch.int32, device=device),
        )

        result: Dict[str, TensorMap] = {}
        if "energy" in outputs:
            if self.per_atom_energy or outputs["energy"].sample_kind == "atom":
                e_block = TensorBlock(
                    values=all_atom_energies.to(dtype),
                    samples=atom_samples,
                    components=[],
                    properties=energy_props,
                )
            else:
                e_block = TensorBlock(
                    values=all_sys_energies.to(dtype),
                    samples=sys_samples,
                    components=[],
                    properties=energy_props,
                )
            result["energy"] = TensorMap(keys=keys, blocks=[e_block])

        if "non_conservative_force" in outputs:
            nc_block = TensorBlock(
                values=all_nc_forces.to(dtype),
                samples=atom_samples,
                components=[xyz_comp],
                properties=nc_props,
            )
            result["non_conservative_force"] = TensorMap(keys=keys, blocks=[nc_block])

        if "energy_uncertainty" in outputs:
            u_block = TensorBlock(
                values=all_uncertainties.to(dtype),
                samples=atom_samples,
                components=[],
                properties=energy_props,
            )
            result["energy_uncertainty"] = TensorMap(keys=keys, blocks=[u_block])

        return result


def _make_output(quantity: str, unit: str, sample_kind: str) -> ModelOutput:
    out = ModelOutput(quantity=quantity, unit=unit)
    out.sample_kind = sample_kind
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output", help="Destination .pt file")
    parser.add_argument(
        "--energy-sample-kind",
        choices=("system", "atom"),
        default="system",
    )
    parser.add_argument(
        "--permute-samples",
        action="store_true",
        help="Emit reversed/interleaved (system, atom) sample ordering",
    )
    args = parser.parse_args()

    per_atom = args.energy_sample_kind == "atom"
    outputs = {
        "energy": _make_output("energy", "eV", args.energy_sample_kind),
        "non_conservative_force": _make_output("force", "eV/Angstrom", "atom"),
        "energy_uncertainty": _make_output("energy", "eV", "atom"),
    }
    cap_cls = getattr(mta, "ModelCapabilities", None) or mta.LegacyModelCapabilities
    capabilities = cap_cls(
        outputs=outputs,
        atomic_types=[1],
        interaction_range=0.0,
        length_unit="Angstrom",
        supported_devices=["cpu"],
        dtype="float64",
    )
    metadata = ModelMetadata(
        name="anisotropic-batch-test",
        description="Synthetic anisotropic model for MetatomicPotential batch parity tests",
    )
    wrapper = AtomisticModel(
        AnisotropicBatchTestModel(
            per_atom_energy=per_atom, permute_samples=args.permute_samples
        ).eval(),
        metadata,
        capabilities,
    )
    wrapper.save(args.output)
    _ = mts


if __name__ == "__main__":
    main()
