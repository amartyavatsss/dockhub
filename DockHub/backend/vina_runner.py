import argparse
import json

from vina import Vina


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", required=True)
    parser.add_argument("--ligand", required=True)
    parser.add_argument("--center", nargs=3, type=float, required=True)
    parser.add_argument("--size", nargs=3, type=float, required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    docking = Vina(sf_name="vina", verbosity=0)
    docking.set_receptor(args.receptor)
    docking.set_ligand_from_file(args.ligand)
    docking.compute_vina_maps(center=args.center, box_size=args.size)
    docking.dock(exhaustiveness=8, n_poses=9)
    energies = docking.energies(n_poses=9, energy_range=20)
    docking.write_poses(
        args.output,
        n_poses=9,
        energy_range=20,
        overwrite=True
    )

    print(json.dumps([
        {
            "mode": index,
            "affinity": float(energy[0])
        }
        for index, energy in enumerate(energies, start=1)
    ]))


if __name__ == "__main__":
    main()
