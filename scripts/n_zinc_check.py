#!/usr/bin/env python3
import argparse
import json
import sys

import parmed
from openmm import Platform, Context, LangevinMiddleIntegrator, CustomNonbondedForce
from openmm import unit as u
from openmm import version as openmm_version
from openmm.app import NoCutoff, PME, HBonds, AmberPrmtopFile, AmberInpcrdFile


METHODS = {"PME": PME, "NoCutoff": NoCutoff}
CONSTRAINT_TOLERANCE = 1e-6
PLATFORM_KEYS = ("DeviceName", "DeviceIndex", "Precision", "DeterministicForces", "UseCpuPme")


def build(parm, cutoff_nm, zero_c4, method):
    work = parm
    if zero_c4:
        data = work.parm_data.get("LENNARD_JONES_CCOEF")
        if data is None:
            return None, None
        work.parm_data["LENNARD_JONES_CCOEF"] = [0.0 for _ in data]
    system = work.createSystem(
        nonbondedMethod=METHODS[method],
        nonbondedCutoff=cutoff_nm * u.nanometer,
        constraints=HBonds,
        rigidWater=True,
    )
    return system, work


def platform_record(context):
    platform = context.getPlatform()
    record = {"platform_name": platform.getName(), "openmm_version": openmm_version.version}
    for name in platform.getPropertyNames():
        record[name] = platform.getPropertyValue(context, name)
    return record


def single_point(system, positions, box, platform_name, precision):
    integrator = LangevinMiddleIntegrator(300 * u.kelvin, 1.0 / u.picosecond, 0.002 * u.picoseconds)
    platform = Platform.getPlatformByName(platform_name)
    props = {"Precision": precision} if platform_name in ("CUDA", "OpenCL") else {}
    context = Context(system, integrator, platform, props)
    if box is not None:
        context.setPeriodicBoxVectors(*box)
    context.setPositions(positions)
    before = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    context.applyConstraints(CONSTRAINT_TOLERANCE)
    after = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    info = platform_record(context)
    info["energy_before_constraints_kcal_per_mol"] = before
    info["energy_after_constraints_kcal_per_mol"] = after
    info["constraint_tolerance"] = CONSTRAINT_TOLERANCE
    info["constraints_in_system"] = system.getNumConstraints()
    del context
    del integrator
    return after, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prmtop", required=True)
    ap.add_argument("--inpcrd", required=True)
    ap.add_argument("--cutoff-nm", type=float, required=True)
    ap.add_argument("--nonbonded-method", default="PME", choices=sorted(METHODS))
    ap.add_argument("--platform", default="CUDA")
    ap.add_argument("--precision", default="mixed")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    parm = parmed.load_file(args.prmtop, xyz=args.inpcrd)
    print("prmtop", args.prmtop)
    print("atoms", len(parm.atoms))
    print("residues", len(parm.residues))
    flags = list(parm.parm_data.keys())
    print("has_LENNARD_JONES_CCOEF", "LENNARD_JONES_CCOEF" in flags)
    if "LENNARD_JONES_CCOEF" not in flags:
        print("error c4_section_absent")
        return 2
    c4 = parm.parm_data["LENNARD_JONES_CCOEF"]
    nonzero = [v for v in c4 if abs(v) > 0.0]
    print("c4_entries", len(c4))
    print("c4_nonzero_entries", len(nonzero))
    print("c4_max_abs", max((abs(v) for v in c4), default=0.0))

    zinc_atoms = [a for a in parm.atoms if a.element_name.upper() == "ZN" or a.name.upper() == "ZN"]
    print("zinc_atoms", len(zinc_atoms))
    for atom in zinc_atoms:
        print("zinc_atom", atom.idx, atom.name, atom.type, atom.residue.name, atom.residue.number,
              "charge", atom.charge)

    box = parm.box_vectors
    print("box_vectors_present", box is not None)

    print("nonbonded_method", args.nonbonded_method)
    system, _ = build(parm, args.cutoff_nm, False, args.nonbonded_method)
    force_names = [type(f).__name__ for f in system.getForces()]
    print("force_count", len(force_names))
    for name in force_names:
        print("force", name)
    customs = [f for f in system.getForces() if isinstance(f, CustomNonbondedForce)]
    print("custom_nonbonded_forces", len(customs))
    for force in customs:
        print("custom_energy_expression", force.getEnergyFunction().replace("\n", " "))
    if not customs:
        print("error parmed_createsystem_produced_no_custom_nonbonded_force")
        return 3

    energy_with, info_with = single_point(system, parm.positions, box, args.platform, args.precision)
    print("platform_properties", json.dumps({k: info_with[k] for k in ("platform_name", "openmm_version") + PLATFORM_KEYS if k in info_with}, sort_keys=True))
    print("constraints_in_system", info_with["constraints_in_system"])
    print("energy_with_c4_before_constraints_kcal_per_mol", info_with["energy_before_constraints_kcal_per_mol"])
    print("energy_with_c4_kcal_per_mol", energy_with)

    parm_zero = parmed.load_file(args.prmtop, xyz=args.inpcrd)
    system_zero, _ = build(parm_zero, args.cutoff_nm, True, args.nonbonded_method)
    energy_without, info_without = single_point(system_zero, parm_zero.positions, box, args.platform, args.precision)
    print("energy_c4_zeroed_before_constraints_kcal_per_mol", info_without["energy_before_constraints_kcal_per_mol"])
    print("energy_c4_zeroed_kcal_per_mol", energy_without)
    delta_before = info_with["energy_before_constraints_kcal_per_mol"] - info_without["energy_before_constraints_kcal_per_mol"]
    print("c4_contribution_before_constraints_kcal_per_mol", delta_before)
    delta = energy_with - energy_without
    print("c4_contribution_kcal_per_mol", delta)

    app_custom = None
    app_energy = None
    try:
        prmtop_app = AmberPrmtopFile(args.prmtop)
        inpcrd_app = AmberInpcrdFile(args.inpcrd)
        system_app = prmtop_app.createSystem(
            nonbondedMethod=METHODS[args.nonbonded_method],
            nonbondedCutoff=args.cutoff_nm * u.nanometer,
            constraints=HBonds,
            rigidWater=True,
        )
        app_custom = len([f for f in system_app.getForces() if isinstance(f, CustomNonbondedForce)])
        app_energy, _ = single_point(
            system_app, inpcrd_app.positions,
            inpcrd_app.boxVectors if inpcrd_app.boxVectors is not None else box,
            args.platform, args.precision,
        )
        print("amberprmtopfile_custom_nonbonded_forces", app_custom)
        print("amberprmtopfile_energy_kcal_per_mol", app_energy)
    except Exception as exc:
        print("amberprmtopfile_path_failed", type(exc).__name__, exc)

    ok = abs(delta) > 1e-6
    print("c4_term_active_in_openmm", ok)
    record = {
        "prmtop": args.prmtop,
        "atoms": len(parm.atoms),
        "c4_entries": len(c4),
        "c4_nonzero_entries": len(nonzero),
        "custom_nonbonded_forces_parmed_path": len(customs),
        "energy_with_c4_kcal_per_mol": energy_with,
        "energy_c4_zeroed_kcal_per_mol": energy_without,
        "c4_contribution_kcal_per_mol": delta,
        "amberprmtopfile_custom_nonbonded_forces": app_custom,
        "amberprmtopfile_energy_kcal_per_mol": app_energy,
        "c4_term_active_in_openmm": ok,
        "energy_with_c4_before_constraints_kcal_per_mol": info_with["energy_before_constraints_kcal_per_mol"],
        "energy_c4_zeroed_before_constraints_kcal_per_mol": info_without["energy_before_constraints_kcal_per_mol"],
        "c4_contribution_before_constraints_kcal_per_mol": delta_before,
        "constraint_tolerance": CONSTRAINT_TOLERANCE,
        "constraints_in_system": info_with["constraints_in_system"],
        "platform_properties": info_with,
        "platform": args.platform,
        "precision": args.precision,
        "cutoff_nm": args.cutoff_nm,
        "nonbonded_method": args.nonbonded_method,
    }
    with open(args.out, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", args.out)
    if not ok:
        print("error c4_term_has_no_effect_on_energy")
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
