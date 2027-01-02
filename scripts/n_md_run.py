#!/usr/bin/env python3
import argparse
import json
import math
import os
import sys
import time

import parmed
from openmm import (CustomBondForce, CustomNonbondedForce, LangevinMiddleIntegrator,
                    MonteCarloBarostat, Platform)
from openmm import unit as u
from openmm.app import DCDReporter, HBonds, NoCutoff, PME, Simulation, StateDataReporter

METHODS = {"PME": PME, "NoCutoff": NoCutoff}

PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "NHE",
}
DONOR_ELEMENTS = {"N", "O", "S"}


def normalise_resname(name):
    name = name.upper()
    if name in ("HIS", "HID", "HIE", "HIP"):
        return "HISx"
    if name in ("CYS", "CYM", "CYX"):
        return "CYSx"
    if name in ("ASP", "ASH"):
        return "ASPx"
    if name in ("GLU", "GLH"):
        return "GLUx"
    return name


def element_of(atom):
    name = getattr(atom, "element_name", None)
    if name:
        return name.upper()
    return "".join(ch for ch in atom.name if ch.isalpha())[:1].upper()


def find_donors(parm, cutoff):
    coords = parm.coordinates
    zinc = [a for a in parm.atoms if element_of(a) == "ZN"]
    if len(zinc) != 1:
        return None, None, None, len(zinc)
    zi = zinc[0]
    zx, zy, zz = coords[zi.idx]
    protein = []
    other = []
    for atom in parm.atoms:
        if atom.idx == zi.idx:
            continue
        if element_of(atom) not in DONOR_ELEMENTS:
            continue
        ax, ay, az = coords[atom.idx]
        dist = math.sqrt((ax - zx) ** 2 + (ay - zy) ** 2 + (az - zz) ** 2)
        if dist > cutoff:
            continue
        if atom.residue.name.upper() in PROTEIN_RESNAMES:
            protein.append((dist, atom))
        else:
            other.append((dist, atom))
    protein.sort(key=lambda item: item[0])
    other.sort(key=lambda item: item[0])
    return zi, protein, other, 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prmtop", required=True)
    ap.add_argument("--inpcrd", required=True)
    ap.add_argument("--site", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--production-ns", type=float, required=True)
    ap.add_argument("--timestep-fs", type=float, required=True)
    ap.add_argument("--frame-ps", type=float, required=True)
    ap.add_argument("--hydrogen-mass", type=float, default=0.0)
    ap.add_argument("--restraint-k", type=float, required=True)
    ap.add_argument("--restraint-cutoff", type=float, required=True)
    ap.add_argument("--cutoff-nm", type=float, required=True)
    ap.add_argument("--minimise-steps", type=int, required=True)
    ap.add_argument("--heat-ps", type=float, required=True)
    ap.add_argument("--equilibrate-ps", type=float, required=True)
    ap.add_argument("--temperature", type=float, default=300.0)
    ap.add_argument("--pressure-bar", type=float, default=1.0)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--nonbonded-method", default="PME", choices=sorted(METHODS))
    ap.add_argument("--no-barostat", action="store_true")
    ap.add_argument("--platform", default="CUDA")
    ap.add_argument("--precision", default="mixed")
    ap.add_argument("--no-trajectory", action="store_true")
    args = ap.parse_args()

    outdir = os.path.dirname(args.out_prefix)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    parm = parmed.load_file(args.prmtop, xyz=args.inpcrd)
    print("prmtop", args.prmtop)
    print("inpcrd", args.inpcrd)
    print("atoms", len(parm.atoms))
    print("residues", len(parm.residues))
    print("has_LENNARD_JONES_CCOEF", "LENNARD_JONES_CCOEF" in parm.parm_data)
    if "LENNARD_JONES_CCOEF" not in parm.parm_data:
        print("error c4_section_absent")
        return 2

    with open(args.site) as handle:
        site = json.load(handle)
    expected = sorted(
        (normalise_resname(d["resname"]), d["name"].upper())
        for d in site.get("protein_donors", [])
    )
    print("site_expected_donor_count", len(expected))
    for item in expected:
        print("site_expected_donor", item[0], item[1])

    zinc, protein, other, zinc_count = find_donors(parm, args.restraint_cutoff)
    if zinc is None:
        print("error zinc_atom_count_not_one", zinc_count)
        return 3
    print("zinc_atom_index", zinc.idx, zinc.name, zinc.type, zinc.residue.name)
    print("restraint_cutoff_angstrom", args.restraint_cutoff)
    print("donors_within_cutoff_total", len(protein) + len(other))
    print("listing_before_any_filter")
    for dist, atom in sorted(protein + other, key=lambda item: item[0]):
        print("donor %.3f idx=%d %s %s %s %s protein=%s" % (
            dist, atom.idx, atom.residue.name, atom.residue.number, atom.name,
            element_of(atom), atom.residue.name.upper() in PROTEIN_RESNAMES))
    print("protein_donors_kept", len(protein))
    print("non_protein_donors_excluded", len(other))
    for dist, atom in other:
        print("excluded_from_restraints %.3f idx=%d %s %s %s" % (
            dist, atom.idx, atom.residue.name, atom.residue.number, atom.name))

    found = sorted((normalise_resname(a.residue.name), a.name.upper()) for _, a in protein)
    print("resolved_donor_count", len(found))
    for item in found:
        print("resolved_donor", item[0], item[1])
    if found != expected:
        print("error donor_set_does_not_match_site_file")
        print("expected", expected)
        print("found", found)
        return 4
    print("donor_set_matches_site_file", True)

    hydrogen_mass = args.hydrogen_mass * u.dalton if args.hydrogen_mass > 0 else None
    print("nonbonded_method", args.nonbonded_method)
    system = parm.createSystem(
        nonbondedMethod=METHODS[args.nonbonded_method],
        nonbondedCutoff=args.cutoff_nm * u.nanometer,
        constraints=HBonds,
        rigidWater=True,
        hydrogenMass=hydrogen_mass,
    )
    customs = [f for f in system.getForces() if isinstance(f, CustomNonbondedForce)]
    print("custom_nonbonded_forces", len(customs))
    if not customs:
        print("error no_custom_nonbonded_force_so_12_6_4_is_not_active")
        return 5

    restraint = CustomBondForce("0.5*k*(r-r0)^2")
    restraint.addPerBondParameter("k")
    restraint.addPerBondParameter("r0")
    k_value = args.restraint_k * u.kilocalorie_per_mole / u.angstrom ** 2
    k_md = k_value.value_in_unit(u.kilojoule_per_mole / u.nanometer ** 2)
    for dist, atom in protein:
        restraint.addBond(zinc.idx, atom.idx, [k_md, dist * 0.1])
        print("restraint zinc-%d %s %s %s r0_nm=%.4f k_kj_nm2=%.2f" % (
            atom.idx, atom.residue.name, atom.residue.number, atom.name, dist * 0.1, k_md))
    system.addForce(restraint)
    print("restraints_added", restraint.getNumBonds())

    barostat = None
    if args.no_barostat:
        print("barostat_enabled", False)
    else:
        barostat = MonteCarloBarostat(args.pressure_bar * u.bar, args.temperature * u.kelvin, 25)
        print("barostat_force_index", system.addForce(barostat))
        print("barostat_enabled", True)

    dt = args.timestep_fs * u.femtoseconds
    integrator = LangevinMiddleIntegrator(
        args.temperature * u.kelvin, 1.0 / u.picosecond, dt)
    integrator.setRandomNumberSeed(args.seed)
    platform = Platform.getPlatformByName(args.platform)
    props = {"Precision": args.precision} if args.platform in ("CUDA", "OpenCL") else {}
    sim = Simulation(parm.topology, system, integrator, platform, props)
    sim.context.setPositions(parm.positions)
    if parm.box_vectors is not None:
        sim.context.setPeriodicBoxVectors(*parm.box_vectors)

    print("platform_in_use", sim.context.getPlatform().getName())
    device_info = {}
    for key in sim.context.getPlatform().getPropertyNames():
        value = sim.context.getPlatform().getPropertyValue(sim.context, key)
        device_info[key] = value
        print("platform_property", key, value)

    timings = {}
    t0 = time.perf_counter()
    sim.minimizeEnergy(maxIterations=args.minimise_steps)
    timings["minimise_s"] = time.perf_counter() - t0
    print("minimise_wall_s", timings["minimise_s"])
    print("energy_after_minimise_kcal_per_mol",
          sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
              u.kilocalorie_per_mole))

    steps_per_ps = int(round(1000.0 / args.timestep_fs))
    heat_steps = int(round(args.heat_ps * steps_per_ps))
    equil_steps = int(round(args.equilibrate_ps * steps_per_ps))
    prod_steps = int(round(args.production_ns * 1000.0 * steps_per_ps))
    frame_steps = int(round(args.frame_ps * steps_per_ps))
    print("steps_per_ps", steps_per_ps)
    print("heat_steps", heat_steps)
    print("equilibrate_steps", equil_steps)
    print("production_steps", prod_steps)
    print("frame_interval_steps", frame_steps)

    sim.context.setVelocitiesToTemperature(5 * u.kelvin, args.seed)
    t0 = time.perf_counter()
    stages = 20
    for stage in range(1, stages + 1):
        target = 5.0 + (args.temperature - 5.0) * stage / stages
        integrator.setTemperature(target * u.kelvin)
        if barostat is not None:
            sim.context.setParameter(barostat.Temperature(), target * u.kelvin)
        sim.step(max(1, heat_steps // stages))
    timings["heat_s"] = time.perf_counter() - t0
    print("heat_wall_s", timings["heat_s"])

    t0 = time.perf_counter()
    sim.step(equil_steps)
    timings["equilibrate_s"] = time.perf_counter() - t0
    print("equilibrate_wall_s", timings["equilibrate_s"])

    state_log = "%s_state.csv" % args.out_prefix
    sim.reporters.append(StateDataReporter(
        state_log, frame_steps, step=True, time=True, potentialEnergy=True,
        kineticEnergy=True, totalEnergy=True, temperature=True, volume=True,
        density=True, speed=True, separator=","))
    traj = None
    if not args.no_trajectory:
        traj = "%s.dcd" % args.out_prefix
        sim.reporters.append(DCDReporter(traj, frame_steps))

    t0 = time.perf_counter()
    sim.step(prod_steps)
    timings["production_s"] = time.perf_counter() - t0
    print("production_wall_s", timings["production_s"])

    simulated_ns = prod_steps * args.timestep_fs / 1.0e6
    ns_per_day = simulated_ns / (timings["production_s"] / 86400.0)
    print("production_simulated_ns", simulated_ns)
    print("ns_per_day", ns_per_day)

    final_state = sim.context.getState(getEnergy=True)
    final_energy = final_state.getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    print("final_potential_energy_kcal_per_mol", final_energy)
    print("final_energy_finite", math.isfinite(final_energy))

    rst = "%s.rst7" % args.out_prefix
    sim.saveState("%s.xml" % args.out_prefix)
    positions = sim.context.getState(getPositions=True, enforcePeriodicBox=False).getPositions()
    parm.positions = positions
    parm.save(rst, overwrite=True)
    print("wrote", rst)

    record = {
        "prmtop": args.prmtop,
        "inpcrd": args.inpcrd,
        "atoms": len(parm.atoms),
        "residues": len(parm.residues),
        "platform": sim.context.getPlatform().getName(),
        "platform_properties": device_info,
        "precision": args.precision,
        "timestep_fs": args.timestep_fs,
        "hydrogen_mass_dalton": args.hydrogen_mass,
        "cutoff_nm": args.cutoff_nm,
        "constraints": "HBonds",
        "rigid_water": True,
        "temperature_k": args.temperature,
        "pressure_bar": None if args.no_barostat else args.pressure_bar,
        "nonbonded_method": args.nonbonded_method,
        "seed": args.seed,
        "restraint_k_kcal_per_mol_per_angstrom2": args.restraint_k,
        "restraint_cutoff_angstrom": args.restraint_cutoff,
        "restraints": [
            {
                "resname": a.residue.name, "resnum": a.residue.number, "atom": a.name,
                "r0_angstrom": round(d, 4),
            }
            for d, a in protein
        ],
        "excluded_donors": [
            {
                "resname": a.residue.name, "resnum": a.residue.number, "atom": a.name,
                "distance_angstrom": round(d, 4),
            }
            for d, a in other
        ],
        "custom_nonbonded_forces": len(customs),
        "minimise_steps": args.minimise_steps,
        "heat_ps": args.heat_ps,
        "equilibrate_ps": args.equilibrate_ps,
        "production_ns": simulated_ns,
        "frame_ps": args.frame_ps,
        "frames_written": 0 if args.no_trajectory else prod_steps // frame_steps,
        "wall_seconds": timings,
        "ns_per_day": ns_per_day,
        "final_potential_energy_kcal_per_mol": final_energy,
        "final_energy_finite": math.isfinite(final_energy),
        "trajectory": traj,
        "state_log": state_log,
    }
    with open("%s_run.json" % args.out_prefix, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", "%s_run.json" % args.out_prefix)
    return 0 if math.isfinite(final_energy) else 6


if __name__ == "__main__":
    sys.exit(main())
