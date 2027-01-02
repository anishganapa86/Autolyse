import sys

import numpy as np
from scipy.io import netcdf_file


def read_flag(path, flag):
    values = []
    take = False
    with open(path) as handle:
        for line in handle:
            if line.startswith("%FLAG"):
                if take:
                    break
                take = line.split()[1] == flag
                continue
            if take and not line.startswith("%FORMAT"):
                values.extend(line.split())
    return values


def volumes(lengths, angles):
    cosines = np.cos(np.radians(angles))
    term = (
        1.0
        - cosines[:, 0] ** 2
        - cosines[:, 1] ** 2
        - cosines[:, 2] ** 2
        + 2.0 * cosines[:, 0] * cosines[:, 1] * cosines[:, 2]
    )
    return lengths[:, 0] * lengths[:, 1] * lengths[:, 2] * np.sqrt(np.clip(term, 0.0, None))


def fmt(values):
    return " ".join("%.6f" % float(v) for v in np.ravel(values))


def main():
    if len(sys.argv) != 3:
        print("usage: n_nc_box.py trajectory.nc prmtop")
        return 2
    nc_path = sys.argv[1]
    prmtop_path = sys.argv[2]
    with netcdf_file(nc_path, "r", mmap=False) as nc:
        print("file", nc_path)
        print("variables", " ".join(sorted(nc.variables)))
        conventions = getattr(nc, "Conventions", b"")
        print("conventions", conventions.decode() if isinstance(conventions, bytes) else conventions)
        coordinates = np.array(nc.variables["coordinates"][:], dtype=np.float64)
        frames, atoms = coordinates.shape[0], coordinates.shape[1]
        print("frames", frames)
        print("atoms", atoms)
        print("nonfinite_coordinates", int(np.count_nonzero(~np.isfinite(coordinates))))
        print("coordinate_min", "%.4f" % float(np.nanmin(coordinates)))
        print("coordinate_max", "%.4f" % float(np.nanmax(coordinates)))
        if "time" in nc.variables:
            times = np.array(nc.variables["time"][:], dtype=np.float64)
            print("time_first_last", fmt([times[0], times[-1]]))
        if "cell_lengths" in nc.variables and "cell_angles" in nc.variables:
            lengths = np.array(nc.variables["cell_lengths"][:], dtype=np.float64)
            angles = np.array(nc.variables["cell_angles"][:], dtype=np.float64)
            print("box_frames", lengths.shape[0])
            print("cell_lengths_first", fmt(lengths[0]))
            print("cell_lengths_last", fmt(lengths[-1]))
            print("cell_lengths_min", fmt(lengths.min(axis=0)))
            print("cell_lengths_max", fmt(lengths.max(axis=0)))
            print("cell_angles_first", fmt(angles[0]))
            print("cell_angles_last", fmt(angles[-1]))
            print("cell_angles_min", fmt(angles.min(axis=0)))
            print("cell_angles_max", fmt(angles.max(axis=0)))
            vols = volumes(lengths, angles)
            print("volume_first_min_max", fmt([vols[0], vols.min(), vols.max()]))
            print("nonfinite_box", int(np.count_nonzero(~np.isfinite(lengths))) + int(np.count_nonzero(~np.isfinite(angles))))
        else:
            print("cell_lengths_or_cell_angles absent")
    pointers = read_flag(prmtop_path, "POINTERS")
    box = read_flag(prmtop_path, "BOX_DIMENSIONS")
    print("prmtop", prmtop_path)
    if pointers:
        print("prmtop_natom", pointers[0])
        print("prmtop_ifbox", pointers[27])
        print("atoms_match", int(pointers[0]) == atoms)
    else:
        print("prmtop_pointers absent")
    print("prmtop_box_dimensions", " ".join(box) if box else "absent")
    return 0


sys.exit(main())
