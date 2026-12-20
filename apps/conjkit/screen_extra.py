## @file screen_extra.py
# @brief Convert one continuous SP3 or Earth-centered SPK track to GCRF screening CSV.
# @author Watson
"""Offline nominal states only. Check frame alignment and interpolation error before screening."""

import argparse
import csv
from datetime import datetime
import re
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import CartesianDifferential, CartesianRepresentation, GCRS, ITRS
from astropy.time import Time
from astropy.utils import iers
import spiceypy as spice


## @brief Nanoseconds per SI second.
NS = 1_000_000_000


## @brief Retain decimal nanoseconds before any floating-point time conversion.
# @param value Fixed-point seconds with up to nine decimal places.
def duration(value):
    whole, _, fraction = value.partition(".")
    if not re.fullmatch(r"\d+(\.\d{1,9})?", value):
        raise ValueError("expected nonnegative seconds with at most nine decimal places")
    return int(whole) * NS + int(fraction.ljust(9, "0"))


## @brief Convert a uniform-scale civil label to nanoseconds from that scale's 1970 epoch.
# @param value ISO calendar date and time in TAI or GPS.
def epoch(value):
    calendar, _, fraction = value.partition(".")
    stamp = datetime.strptime(calendar, "%Y-%m-%dT%H:%M:%S")
    delta = stamp - datetime(1970, 1, 1)
    return (delta.days * 86400 + delta.seconds) * NS + duration("0." + (fraction or "0"))


## @brief Convert separate whole and fractional seconds, avoiding a single large float.
# @param ns Integer nanoseconds since 1970-01-01 00:00:00 TAI.
def time_grid(ns):
    seconds, remainder = np.divmod(np.array(ns, dtype=np.int64), NS)
    return Time(seconds, remainder / NS, format="unix_tai", scale="tai")


## @brief Interpret the fixed-width SP3 calendar fields as GPS or TAI, never local UTC.
# @param record SP3 first line or epoch record.
# @param system Time system from the first %c record.
def sp3_epoch(record, system):
    year, month, day, hour, minute, second = record[3:31].split()
    label = f"{year}-{month:0>2}-{day:0>2}T{hour:0>2}:{minute:0>2}:{second:0>11}"
    return epoch(label) + (19 * NS if system == "GPS" else 0)


## @brief Select one satellite, rejecting omitted records, missing components and flagged burns.
# @param path Uncompressed SP3-c or SP3-d file.
# @param satellite Three-character satellite identifier.
# @see https://files.igs.org/pub/data/format/sp3c.txt
def read_sp3(path, satellite):
    lines = path.read_text(encoding="ascii").splitlines()
    if len(lines) < 4 or not re.match(r"^#[cd][PV]", lines[0]) or not lines[1].startswith("##"):
        raise ValueError("expected an uncompressed SP3-c or SP3-d file")
    first = lines[0]
    frame = first[46:51].strip()
    if frame not in {"IGS08", "IGb08", "IGS14", "IGb14", "IGS20", "IGb20", "ITR08", "ITR14", "ITR20"}:
        raise ValueError(f"unsupported SP3 terrestrial realization {frame!r}")
    system = next((line[9:12] for line in lines if line.startswith("%c")), "")
    if system not in {"GPS", "TAI"}:
        raise ValueError(f"unsupported SP3 time system {system!r}, expected GPS or TAI")
    if not re.fullmatch(r"[A-Z]\d\d", satellite):
        raise ValueError("use the three-character SP3 satellite ID, for example G01")
    roster = [line[i:i+3] for line in lines if line.startswith("+ ") for i in range(9, 60, 3)]
    if roster.count(satellite) != 1:
        raise ValueError(f"expected one declaration of {satellite} in the SP3 header")
    start = sp3_epoch(first, system)
    step = duration(lines[1][24:38].strip())
    count = int(first[32:39])
    if count < 2 or step <= 0 or lines[-1].strip() != "EOF":
        raise ValueError("expected at least two regularly spaced epochs and a final EOF")
    modes = "PV" if first[2] == "V" else "P"
    rows = []
    for line in lines[2:-1]:
        if line.startswith("*"):
            if sp3_epoch(line, system) != start + len(rows) * step:
                raise ValueError("SP3 start or cadence mismatch, split discontinuous tracks")
            rows.append([])
        elif line.startswith(("P", "V")) and line[1:4] == satellite:
            if not rows or not modes.startswith(line[0], len(rows[-1]) // 3):
                raise ValueError("misordered or duplicate SP3 state")
            if line[78:79].strip():
                raise ValueError("split SP3 at maneuver flags before conversion")
            if line[79:80].strip():
                raise ValueError("predicted SP3 states are outside this observed-orbit profile")
            factor = 1000.0 if line[0] == "P" else 0.1  # km and dm/s to SI
            fields = [line[i:i+14].strip() for i in (4, 18, 32)]
            if not all(re.fullmatch(r"[-+]?\d+\.\d{6}", x) and float(x) != 0 for x in fields):
                raise ValueError("absent or invalid SP3 component, including a zero sentinel")
            rows[-1].extend(float(x) * factor for x in fields)
        elif rows and line.strip() and not line.startswith(("P", "V", "EP", "EV")):
            raise ValueError("unexpected SP3 data record")
    if len(rows) != count or any(len(row) != 3 * len(modes) for row in rows):
        raise ValueError(f"missing epochs or states for {satellite}")
    print(f"Treating {frame} as ITRS without realization corrections. No covariance.", file=sys.stderr)
    return range(start, start + step * count, step), np.array(rows)


## @brief Rotate terrestrial positions and optional velocities, including the rotating-frame term.
# @param args Parsed SP3 file path and satellite selection.
# @details Keep one second of measured Earth orientation on either side for the velocity stencil.
def convert_sp3(args):
    ns, rows = read_sp3(args.input, args.satellite)
    dates = time_grid(ns)
    eop = iers.IERS_B.open()
    lower, upper = eop["MJD"].value[[0, -1]]
    with iers.earth_orientation_table.set(eop):
        if dates[0].utc.mjd <= lower + 1/86400 or dates[-1].utc.mjd >= upper - 1/86400:
            raise ValueError("SP3 outside measured coverage of the bundled IERS-B table")
        velocity = None
        if rows.shape[1] == 6:
            velocity = CartesianDifferential(rows[:, 3:].T * u.m / u.s)
        xyz = CartesianRepresentation(rows[:, :3].T * u.m, differentials=velocity)
        track = ITRS(xyz, obstime=dates).transform_to(GCRS(obstime=dates))
        states = track.cartesian.xyz.to_value(u.m).T
        if velocity is not None:
            states = np.column_stack((states, track.velocity.d_xyz.to_value(u.m/u.s).T))
    return ns, states


## @brief Select a single directly Earth-centered segment covering every requested instant.
# @param handle Open SPK handle.
# @param target NAIF body identifier.
# @param start First requested TDB instant in seconds past J2000.
# @param stop Last requested TDB instant in seconds past J2000.
# @details Reject overlapping priorities, frame chains and discontinuities between segments.
# @see https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/spkpvn_c.html
def spk_segment(handle, target, start, stop):
    spice.dafbfs(handle)
    selected = None
    while spice.daffna():
        desc = spice.dafgs(5)
        body, center, frame, kind, first, last, _, _ = spice.spkuds(desc)
        if body != target or last < start or first > stop:
            continue
        if center != 399 or frame != 1 or kind >= 100:
            raise ValueError("expected Earth-centered (399) J2000 TDB segment")
        if selected is not None or first > start or last < stop:
            raise ValueError("use one continuous SPK segment with no overlap or gaps")
        selected = desc
    if selected is None:
        raise ValueError("no SPK coverage for this target and interval")
    return selected


## @brief Sample an Earth-relative SPK without light-time or aberration corrections.
# @param args Parsed SPK file path, target, TAI limits and step.
# @details Convert absolute TAI to TDB seconds past J2000. Scale dX/dTDB by dTDB/dTAI.
def convert_spk(args):
    start, stop, step = epoch(args.start_tai), epoch(args.stop_tai), duration(args.step_s)
    if step <= 0 or start >= stop or (stop - start) % step:
        raise ValueError("choose a positive step that divides the positive TAI window exactly")
    if (stop - start) // step > 1_000_000:
        raise ValueError("split requests larger than one million intervals")
    if spice.getfat(str(args.input)) != ("DAF", "SPK"):
        raise ValueError("expected a binary DAF SPK kernel")
    ns = range(start, stop + 1, step)
    t = time_grid(ns)
    et = ((t.tdb.jd1 - 2451545.0) + t.tdb.jd2) * 86400.0
    if not np.all(np.diff(et) > 0):
        raise ValueError("epochs collapse at SPICE binary64 time resolution")
    # Centered slope of the smooth TDB-TT offset. TT and TAI differ by a constant.
    rate = 1 + ((t.tt + 1*u.s).delta_tdb_tt - (t.tt - 1*u.s).delta_tdb_tt) / 2
    handle = spice.dafopr(str(args.input))
    try:
        segment = spk_segment(handle, args.target, et[0], et[-1])
        rows = np.array([spice.spkpvn(handle, segment, when)[1] for when in et])
    finally:
        spice.dafcls(handle)
    rows[:, 3:] *= rate[:, None]
    print("Using provider-confirmed GCRF alignment of SPICE J2000. No covariance.", file=sys.stderr)
    return ns, rows * 1000.0


## @brief Write the complete converted track in the CSV layout accepted by conjkit screen.
# @param argv Optional argument list, defaulting to the command line.
def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    sp3 = commands.add_parser("sp3", help="observed GPS/TAI SP3-c/d with measured Earth orientation")
    sp3.set_defaults(convert=convert_sp3)
    sp3.add_argument("--satellite", required=True, help="SP3 satellite ID, e.g. G01")
    sp3.add_argument("--assume-itrs", action="store_true", required=True,
                     help="accept the named terrestrial realization as ITRS")
    spk = commands.add_parser("spk", help="one continuous, geocentric J2000 SPK segment")
    spk.set_defaults(convert=convert_spk)
    spk.add_argument("--target", type=int, required=True, help="integer NAIF target ID")
    spk.add_argument("--assume-gcrf", action="store_true", required=True,
                     help="confirm the provider's J2000 axes are GCRF-aligned")
    spk.add_argument("--start-tai", required=True, help="TAI, e.g. 2025-01-01T00:00:00")
    spk.add_argument("--stop-tai", required=True, help="inclusive TAI stop")
    spk.add_argument("--step-s", required=True, help="positive sample spacing in SI seconds")
    for command in (sp3, spk):
        command.add_argument("input", type=Path)
        command.add_argument("--out", required=True, type=Path, help="new CSV file")
    args = parser.parse_args(argv)
    iers.conf.auto_download = False
    try:
        ns, values = args.convert(args)
        if not np.isfinite(values).all():
            raise ValueError("nonfinite state after conversion")
        with args.out.open("x", newline="", encoding="ascii") as output:
            writer = csv.writer(output, lineterminator="\n")
            header = ["tai_ns", "x_m", "y_m", "z_m", "vx_mps", "vy_mps", "vz_mps"]
            writer.writerow(header[:values.shape[1] + 1])
            for instant, row in zip(ns, values):
                writer.writerow([instant, *(format(x, ".17g") for x in row)])
    except (ValueError, OSError, OverflowError, spice.utils.exceptions.SpiceyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
