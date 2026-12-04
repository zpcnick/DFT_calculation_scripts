#!/home/zpc/miniconda3/envs/gpaw/bin/python3
"""
Quantum ESPRESSO MSD / diffusion analysis.

Reads a QE MD trajectory (.mdtrj) or an animation file (.axsf / .xyz),
selects atoms (by species or by 1-based index) and computes the mean square
displacement with multiple time origins:

    MSD_i(k) = 1/(N_atoms * N_origins) * sum_t sum_a |r_a(t+k) - r_a(t)|^2

for x, y, z separately and for the total, in A^2, on a time axis in ps.
The table can be used directly for a diffusion-coefficient fit; the script
also prints a quick linear fit:

    3D     : D = slope_tot / 6      (A^2/ps -> *1e-4 cm^2/s)
    1D (x) : D_x = slope_x / 2

Trajectory formats
------------------
.mdtrj (pw.x calculation='md'): one line per frame,
    time_ps  T_target  E_total  + 9 cell values (A) + nat*3 coords (A)
    coordinates are already UNWRAPPED by QE.
.axsf (XCrySDen animation): ANIMSTEPS / PRIMVEC / PRIMCOORD blocks, coordinates
    are usually WRAPPED -- pass --unwrap to make them continuous.  No time
    stamps: --dt (fs/frame) or dt from a neighbouring QE input is used.
.xyz: standard multi-frame XYZ; time taken from a "t=<n> fs" comment if present.

Periodic boundaries
-------------------
MSD over a long lag is only meaningful with continuous coordinates.
.mdtrj : QE writes unwrapped Cartesian positions -> nothing to do.
.axsf / .xyz : coordinates are usually folded into the cell.  The script checks
    every consecutive frame and warns when jumps reach half a cell; --unwrap
    then applies minimum-image unwrapping with the cell of each frame (so
    variable-cell / NPT animations work too).  Use it with --stride 1: after
    subsampling, real motion can exceed half a cell and get folded.

Atom selection
--------------
    --species Li          all Li atoms (needs species labels)
    --species Li,Zr       all Li + all Zr
    --atoms 1,5,17-20     1-based atom indices
    (default: all atoms)

Species labels for .mdtrj come from <prefix>.save/data-file-schema.xml, then
from a neighbouring QE input (ATOMIC_POSITIONS), or from --elems/--structure.

Examples
--------
  # MSD of all atoms, table + D estimate
  qe_msd.py mycalc.mdtrj

  # Li sublattice only, every frame is already given; fit 0.5-3.0 ps
  qe_msd.py mycalc.mdtrj --species Li --fit 0.5:3.0 -o li_msd.dat

  # specific atoms, unwrapped AXSF, plot
  qe_msd.py mycalc.axsf --atoms 1,9-16 --unwrap --dt 0.9676 --plot li.png

  # single-origin MSD (same definition as QE's own <prefix>.msd.dat)
  qe_msd.py mycalc.mdtrj --origin-stride 1000000000 --max-lag-frac 1.0
"""
import argparse
import math
import os
import re
import sys

AU2FS = 0.0483777          # QE dt unit (hbar/Ry) in fs
A2PS_TO_CM2S = 1.0e-4      # 1 A^2/ps = 1e-4 cm^2/s
A2PS_TO_M2S = 1.0e-8       # 1 A^2/ps = 1e-8 m^2/s

ELEMENTS = dict(zip(
    ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
     "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe "
     "Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
     "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg "
     "Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split(),
    range(1, 119)))

try:                                    # optional, only for speed
    import numpy as _np
except ImportError:
    _np = None

WORK_BUDGET = 2.0e7                     # atom*lags budget for the pure-Python path


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def norm_symbol(label):
    """'cl' / 'CL' / 'Cl1' -> 'Cl'."""
    sym = re.sub(r"[^A-Za-z]", "", label)
    if not sym:
        raise KeyError(label)
    sym = sym[0].upper() + sym[1:].lower()
    if sym not in ELEMENTS:
        raise KeyError(label)
    return sym


def parse_elems(spec):
    """'Cl:48 Li:16 Zr:8' -> ['Cl']*48 + ['Li']*16 + ['Zr']*8"""
    out = []
    for part in spec.replace(",", " ").split():
        if ":" not in part:
            raise ValueError(f"bad element spec {part!r}; expected SYMBOL:COUNT")
        sym, n = part.split(":")
        out.extend([sym] * int(n))
    return out


def parse_index_list(spec):
    """'1,5,17-20' -> [1,5,17,18,19,20] (1-based, order kept, dups removed)"""
    out = []
    for part in spec.replace(" ", "").split(","):
        if not part:
            continue
        if "-" in part[1:]:
            lo, hi = part.split("-", 1)
            a, b = int(lo), int(hi)
            if b < a:
                a, b = b, a
            out.extend(range(a, b + 1))
        else:
            out.append(int(part))
    seen = set()
    return [i for i in out if not (i in seen or seen.add(i))]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    if abs(d) < 1e-12:
        raise ValueError("singular cell matrix")
    return [[(m[1][1] * m[2][2] - m[1][2] * m[2][1]) / d,
             (m[0][2] * m[2][1] - m[0][1] * m[2][2]) / d,
             (m[0][1] * m[1][2] - m[0][2] * m[1][1]) / d],
            [(m[1][2] * m[2][0] - m[1][0] * m[2][2]) / d,
             (m[0][0] * m[2][2] - m[0][2] * m[2][0]) / d,
             (m[0][2] * m[1][0] - m[0][0] * m[1][2]) / d],
            [(m[1][0] * m[2][1] - m[1][1] * m[2][0]) / d,
             (m[0][1] * m[2][0] - m[0][0] * m[2][1]) / d,
             (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / d]]


# --------------------------------------------------------------------------- #
# QE metadata
# --------------------------------------------------------------------------- #
def save_xml_path(traj):
    return os.path.splitext(traj)[0] + ".save/data-file-schema.xml"


def read_save_xml(traj):
    """Return (nat, species labels) from <prefix>.save/data-file-schema.xml."""
    path = save_xml_path(traj)
    if not os.path.exists(path):
        return None, []
    with open(path, errors="ignore") as f:
        head = f.read(300000)
    m = re.search(r'<atomic_structure\s+nat="(\d+)"', head)
    nat = int(m.group(1)) if m else None
    names = re.findall(r'atom\s+name="([^"]+)"\s+index="\d+"', head)
    if nat and len(names) >= nat:
        names = names[:nat]
    else:
        names = []
    return nat, names


def read_qe_input(path):
    """Return (cell or None, labels, dt_fs or None) from a QE input file."""
    cell, labels, dt_fs = None, [], None
    lines = open(path, errors="ignore").read().splitlines()
    for i, line in enumerate(lines):
        s = line.split()
        if not s:
            continue
        head = s[0].upper()
        if head == "CELL_PARAMETERS":
            try:
                cell = [list(map(float, lines[i + 1 + k].split()[:3]))
                        for k in range(3)]
            except (IndexError, ValueError):
                cell = None
        elif head == "ATOMIC_POSITIONS":
            for j in range(i + 1, len(lines)):
                t = lines[j].split()
                if not t:
                    break
                if t[0].upper() in ("K_POINTS", "CELL_PARAMETERS", "ATOMIC_SPECIES",
                                    "ATOMIC_VELOCITIES", "ATOMIC_FORCES",
                                    "CONSTRAINTS", "OCCUPATIONS", "HUBBARD"):
                    break
                if len(t) >= 4:
                    labels.append(t[0])
        m = re.search(r"(?<![\w.])dt\s*=\s*([-+]?[\d.]+(?:[EeDd][-+]?\d+)?)", line)
        if m:
            try:
                dt_fs = float(m.group(1).replace("D", "E").replace("d", "e")) * AU2FS
            except ValueError:
                pass
    return cell, labels, dt_fs


def find_qe_input(traj, explicit):
    if explicit:
        return explicit
    stem = os.path.splitext(traj)[0]
    for cand in (stem + ".in", "md.in", "pw.in", "vc-md.in", "vc-relax.in"):
        if os.path.exists(cand):
            return cand
    return None


# --------------------------------------------------------------------------- #
# trajectory readers -- each returns (times_fs, frames, labels_all, nat, cells)
#   frames: list of flat [x1,y1,z1, x2,y2,z2, ...] for the FULL atom set
#   cells : list of 3x3 matrices per frame, or [] when unknown
# --------------------------------------------------------------------------- #
def read_mdtrj(path, nat_hint, cell_hint):
    n_tok = None
    with open(path) as f:
        for line in f:
            tok = line.split()
            if tok:
                n_tok = len(tok)
                break
    if n_tok is None:
        sys.exit(f"error: no data in {path}")

    nat = nat_hint
    has_cell = None
    if cell_hint is not None:
        for flag in (True, False):
            if n_tok == (12 if flag else 3) + 3 * nat:
                has_cell = flag
                break
    if has_cell is None:
        if n_tok == 12 + 3 * nat and n_tok != 3 + 3 * nat:
            has_cell = True
        elif n_tok == 3 + 3 * nat and n_tok != 12 + 3 * nat:
            has_cell = False
        elif n_tok == 12 + 3 * nat:      # ambiguous: QE md always writes the cell
            has_cell = True
        else:
            sys.exit(f"error: {n_tok} values/frame does not fit nat={nat}; "
                     "use --nat / --cell / --no-cell")

    skip = 12 if has_cell else 3
    times, frames, cells = [], [], []
    with open(path) as f:
        for ln, line in enumerate(f, 1):
            tok = line.split()
            if not tok:
                continue
            if len(tok) != n_tok:
                sys.exit(f"error: line {ln} has {len(tok)} values, expected {n_tok}")
            times.append(float(tok[0]))
            if has_cell:
                cells.append([list(map(float, tok[1 + 3 * i: 4 + 3 * i]))
                              for i in range(3)])
            frames.append([float(v) for v in tok[skip:skip + 3 * nat]])
    return times, frames, nat, cells


def read_axsf(path):
    lines = open(path, errors="ignore").read().splitlines()
    cells, frames, labels = [], [], []
    nat = None
    i, nlines = 0, len(lines)
    while i < nlines:
        s = lines[i].split()
        if not s:
            i += 1
            continue
        key = s[0].upper()
        if key == "PRIMVEC":
            try:
                cells.append([list(map(float, lines[i + 1 + k].split()[:3]))
                              for k in range(3)])
            except (IndexError, ValueError):
                sys.exit(f"error: bad PRIMVEC at line {i + 1} of {path}")
            i += 4
            continue
        if key == "PRIMCOORD":
            if i + 1 >= nlines:
                break
            n = int(lines[i + 1].split()[0])
            if nat is None:
                nat = n
            elif n != nat:
                sys.exit(f"error: PRIMCOORD atom count {n} != {nat} in {path}")
            flat, labs = [], []
            for j in range(n):
                t = lines[i + 2 + j].split()
                if len(t) < 4:
                    sys.exit(f"error: short coordinate line {i + 3 + j} in {path}")
                labs.append(t[0])
                flat.extend((float(t[1]), float(t[2]), float(t[3])))
            if not labels:
                labels = labs
            frames.append(flat)
            i += 2 + n
            continue
        i += 1
    if not frames:
        sys.exit(f"error: no PRIMCOORD blocks found in {path}")
    if nat is None:
        nat = len(frames[0]) // 3
    return frames, labels, nat, cells


def read_xyz(path):
    lines = open(path, errors="ignore").read().splitlines()
    frames, labels, times_c = [], [], []
    nat = None
    i, nlines = 0, len(lines)
    while i < nlines:
        if not lines[i].strip():
            i += 1
            continue
        try:
            n = int(lines[i].split()[0])
        except (ValueError, IndexError):
            break
        if i + 1 >= nlines:
            break
        comment = lines[i + 1]
        if nat is None:
            nat = n
        elif n != nat:
            sys.exit(f"error: atom count changes inside {path} ({nat} -> {n})")
        flat, labs = [], []
        for j in range(i + 2, min(i + 2 + n, nlines)):
            t = lines[j].split()
            if len(t) < 4:
                sys.exit(f"error: short coordinate line {j + 1} in {path}")
            labs.append(t[0])
            flat.extend((float(t[1]), float(t[2]), float(t[3])))
        if not labels:
            labels = labs
        m = re.search(r"t\s*=\s*([-+]?[\d.]+)\s*fs", comment)
        times_c.append(float(m.group(1)) if m else None)
        frames.append(flat)
        i += 2 + n
    if not frames:
        sys.exit(f"error: no frames in {path}")
    return frames, labels, nat, [], times_c


# --------------------------------------------------------------------------- #
# MSD kernels
# --------------------------------------------------------------------------- #
def msd_numpy(X, kmax, stride, per_atom_at):
    n, N, _ = X.shape
    rows, per = [], None
    for k in range(kmax + 1):
        # origins 0, stride, 2*stride, ... ; slices stay views (no fancy-index copy)
        m_orig = (n - k + stride - 1) // stride
        d = X[k:k + m_orig * stride:stride] - X[0:m_orig * stride:stride]
        m = (d * d).mean(axis=(0, 1))
        rows.append((float(m[0]), float(m[1]), float(m[2]),
                     float(m[0] + m[1] + m[2]), m_orig))
        if per_atom_at is not None and k == per_atom_at:
            per = (d * d).mean(axis=0)          # (N, 3)
    return rows, per


def msd_python(frames, kmax, stride, N, per_atom_at):
    n = len(frames)
    rows, per = [], None
    for k in range(kmax + 1):
        sx = sy = sz = 0.0
        cnt = 0
        acc = [0.0] * (3 * N) if (per_atom_at is not None and k == per_atom_at) else None
        for t in range(0, n - k, stride):
            a, b = frames[t], frames[t + k]
            cnt += 1
            for j in range(0, 3 * N, 3):
                dx = b[j] - a[j]
                dy = b[j + 1] - a[j + 1]
                dz = b[j + 2] - a[j + 2]
                sx += dx * dx
                sy += dy * dy
                sz += dz * dz
                if acc is not None:
                    acc[j] += dx * dx
                    acc[j + 1] += dy * dy
                    acc[j + 2] += dz * dz
        den = float(N * cnt)
        rows.append((sx / den, sy / den, sz / den, (sx + sy + sz) / den, cnt))
        if acc is not None:
            per = [[acc[3 * i] / cnt, acc[3 * i + 1] / cnt, acc[3 * i + 2] / cnt]
                   for i in range(N)]
    return rows, per


def unwrap(frames, N, cells):
    """Minimum-image unwrap of flat coordinate frames (constant or per-frame cell)."""
    if not cells:
        sys.exit("error: --unwrap needs the unit cell, which this file does not have")
    constant = len(cells) == 1
    prev = frames[0][:]
    out = [prev[:]]
    inv = inv3(cells[0])
    for t in range(1, len(frames)):
        raw = frames[t]
        if not constant:
            cell = cells[t] if t < len(cells) else cells[-1]
            inv = inv3(cell)
        cur = [0.0] * (3 * N)
        for j in range(0, 3 * N, 3):
            dx = raw[j] - prev[j]
            dy = raw[j + 1] - prev[j + 1]
            dz = raw[j + 2] - prev[j + 2]
            # f = d . inv(cell);  remove round(f) lattice translations
            fx = dx * inv[0][0] + dy * inv[1][0] + dz * inv[2][0]
            fy = dx * inv[0][1] + dy * inv[1][1] + dz * inv[2][1]
            fz = dx * inv[0][2] + dy * inv[1][2] + dz * inv[2][2]
            cell = cells[0] if constant else (cells[t] if t < len(cells) else cells[-1])
            dx -= round(fx) * cell[0][0] + round(fy) * cell[1][0] + round(fz) * cell[2][0]
            dy -= round(fx) * cell[0][1] + round(fy) * cell[1][1] + round(fz) * cell[2][1]
            dz -= round(fx) * cell[0][2] + round(fy) * cell[1][2] + round(fz) * cell[2][2]
            cur[j] = prev[j] + dx
            cur[j + 1] = prev[j + 1] + dy
            cur[j + 2] = prev[j + 2] + dz
        out.append(cur)
        prev = cur
    return out


def looks_wrapped(frames, cells, sample=200):
    """True if consecutive frames show jumps larger than half a cell in fraction."""
    if not cells or len(frames) < 2:
        return False
    n = len(frames[0]) // 3
    pairs = min(sample, len(frames) - 1)
    step = max(1, (len(frames) - 1) // pairs)
    bad = tot = 0
    for t in range(0, len(frames) - 1, step):
        cell = cells[t] if t < len(cells) else cells[-1]
        inv = inv3(cell)
        a, b = frames[t], frames[t + 1]
        for j in range(0, 3 * n, 3):
            dx = b[j] - a[j]
            dy = b[j + 1] - a[j + 1]
            dz = b[j + 2] - a[j + 2]
            fx = dx * inv[0][0] + dy * inv[1][0] + dz * inv[2][0]
            fy = dx * inv[0][1] + dy * inv[1][1] + dz * inv[2][1]
            fz = dx * inv[0][2] + dy * inv[1][2] + dz * inv[2][2]
            tot += 1
            if max(abs(fx), abs(fy), abs(fz)) > 0.6:
                bad += 1
    return tot > 0 and bad > 0.001 * tot


def linfit(xs, ys):
    n = len(xs)
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    if n < 2 or abs(den) < 1e-30:
        return None
    slope = (n * sxy - sx * sy) / den
    icept = (sy - slope * sx) / n
    ybar = sy / n
    sst = sum((y - ybar) ** 2 for y in ys)
    sse = sum((y - (slope * x + icept)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - sse / sst if sst > 0 else float("nan")
    return slope, icept, r2


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description="QE MD (.mdtrj / .axsf / .xyz) mean square displacement",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__.split("Examples")[1] if "Examples" in __doc__ else None)
    ap.add_argument("traj", help="trajectory: .mdtrj, .axsf or .xyz")
    ap.add_argument("-f", "--format", choices=("auto", "mdtrj", "axsf", "xyz"),
                    default="auto")

    g = ap.add_argument_group("atom selection")
    g.add_argument("-s","--species", help="all atoms of these species, e.g. Li or Li,Zr")
    g.add_argument("-a","--atoms", help="1-based indices, e.g. 1,5,17-20")
    g.add_argument("--structure", help="QE input file to take element labels from")
    g.add_argument("--elems", help='block labels, e.g. "Cl:48 Li:16 Zr:8"')
    g.add_argument("--nat", type=int, help="force the atom count")
    g.add_argument("--cell", dest="cell", action="store_true",
                   help="mdtrj frames carry the 9 cell values")
    g.add_argument("--no-cell", dest="cell", action="store_false",
                   help="mdtrj frames carry no cell")
    ap.set_defaults(cell=None)
    g.add_argument("--list-atoms", action="store_true",
                   help="print the atom index / species table and exit")

    g = ap.add_argument_group("frames and time")
    g.add_argument("--start-frame", type=int, default=1, help="first frame (1-based)")
    g.add_argument("--end-frame", type=int, default=0, help="last frame (0 = all)")
    g.add_argument("--stride", type=int, default=1, help="use every Nth frame")
    g.add_argument("--time-unit", choices=("ps", "fs", "au"), default="ps",
                   help="unit of mdtrj column 1 (default ps)")
    g.add_argument("--dt", type=float,
                   help="timestep in fs/frame for files without timestamps")
    g.add_argument("--keep-duplicates", action="store_true",
                   help="keep frames whose timestamp repeats (QE writes frame 1 twice)")
    g.add_argument("--unwrap", action="store_true",
                   help="minimum-image unwrap with the unit cell (for wrapped files)")

    g = ap.add_argument_group("MSD")
    g.add_argument("--max-lag-frac", type=float, default=0.25,
                   help="largest lag as a fraction of the trajectory (default 0.25)")
    g.add_argument("--max-lag-ps", type=float,
                   help="largest lag in ps (overrides --max-lag-frac)")
    g.add_argument("--origin-stride", type=int, default=0,
                   help="use every Nth frame as a time origin (0 = auto)")

    g = ap.add_argument_group("output")
    g.add_argument("-o", "--out", help="MSD table (default <stem>_msd.dat, '-' = stdout)")
    g.add_argument("--fit",
                   help="fit window in ps, 'A:B' (default: upper half of the lag range)")
    g.add_argument("--no-fit", action="store_true", help="skip the linear fit")
    g.add_argument("--per-atom", help="write per-atom MSD at the largest lag to this file")
    g.add_argument("--plot", help="write a PNG of MSD(t) (needs matplotlib)")
    g.add_argument("-q", "--quiet", action="store_true")
    a = ap.parse_args()

    if not os.path.exists(a.traj):
        sys.exit(f"error: {a.traj} not found")
    if a.stride < 1:
        sys.exit("error: --stride must be >= 1")

    # ------------------------------------------------------------------ format
    fmt = a.format
    if fmt == "auto":
        ext = os.path.splitext(a.traj)[1].lower()
        fmt = {".mdtrj": "mdtrj", ".axsf": "axsf", ".xyz": "xyz"}.get(ext)
        if fmt is None:
            sys.exit(f"error: unknown extension {ext!r}; use --format")
    if fmt == "xyz" and a.format == "auto":
        pass  # .xyz also carries explicit timestamps when produced by qe_md_traj.py

    # ------------------------------------------------------------------ labels
    qe_in = find_qe_input(a.traj, a.structure)
    in_cell, in_labels, in_dt = (None, [], None)
    if qe_in:
        in_cell, in_labels, in_dt = read_qe_input(qe_in)

    xml_nat, xml_labels = read_save_xml(a.traj)

    labels_all, label_src = [], ""
    if a.elems:
        try:
            labels_all = parse_elems(a.elems)
        except ValueError as e:
            sys.exit(f"error: {e}")
        label_src = "--elems"
    elif in_labels:
        labels_all = in_labels
        label_src = qe_in
    elif xml_labels and fmt == "mdtrj":
        labels_all = xml_labels
        label_src = save_xml_path(a.traj)
    elif xml_labels:
        labels_all = xml_labels
        label_src = save_xml_path(a.traj)

    # ------------------------------------------------------------------ read
    times = None
    cells = []
    if fmt == "mdtrj":
        nat = a.nat or xml_nat or (len(labels_all) if labels_all else None)
        if nat is None:
            sys.exit("error: cannot determine nat; use --nat or --elems")
        if labels_all and len(labels_all) != nat:
            sys.exit(f"error: {len(labels_all)} labels but nat={nat}")
        raw_t, frames, nat, cells = read_mdtrj(a.traj, nat, in_cell)
        tconv = {"ps": 1.0e3, "fs": 1.0, "au": AU2FS}[a.time_unit]
        times = [t * tconv for t in raw_t]
        if a.unwrap and not a.quiet:
            print("note: QE .mdtrj coordinates are already unwrapped; "
                  "--unwrap is ignored")
    elif fmt == "axsf":
        frames, labels_axsf, nat, cells = read_axsf(a.traj)
        if not labels_all:
            labels_all, label_src = labels_axsf, "AXSF PRIMCOORD symbols"
    else:
        frames, labels_xyz, nat, _, times_c = read_xyz(a.traj)
        if not labels_all:
            labels_all, label_src = labels_xyz, "XYZ atom labels"
        if all(t is not None for t in times_c):
            times = [t for t in times_c]
        elif any(t is not None for t in times_c):
            sys.exit("error: some XYZ frames have 't=.. fs' and others do not")

    if a.nat and a.nat != nat:
        sys.exit(f"error: --nat {a.nat} != {nat} atoms found in {a.traj}")
    if labels_all and len(labels_all) != nat:
        sys.exit(f"error: {len(labels_all)} labels but nat={nat}")

    # ------------------------------------------------------------- frame range
    n_all = len(frames)
    first = max(1, a.start_frame)
    last = a.end_frame if a.end_frame else n_all
    last = min(last, n_all)
    if first > last:
        sys.exit(f"error: --start-frame {first} > --end-frame {last}")
    sel_frames = list(range(first - 1, last))
    if a.stride > 1:
        sel_frames = sel_frames[::a.stride]

    if times is not None:
        times = [times[i] for i in sel_frames]
        dt_report = None
        if len(times) > 1:
            diffs = [times[i + 1] - times[i] for i in range(len(times) - 1)]
            uniq = {round(d, 6) for d in diffs}
            dt_report = (min(uniq), max(uniq)) if len(uniq) > 1 else uniq.pop()
    else:
        dt_fs = a.dt or in_dt
        if dt_fs is None:
            print("warning: no timestamps and no --dt / QE 'dt': time axis is in "
                  "frame units (dt=1 fs) -- pass --dt for a real time axis")
            dt_fs = 1.0
        times = [i * dt_fs for i in range(len(sel_frames))]
        dt_report = dt_fs
    frames = [frames[i] for i in sel_frames]
    if cells:
        cells = [cells[0]] if len(cells) == 1 else [cells[min(i, len(cells) - 1)]
                                                    for i in sel_frames]

    # ------------------------------------------------------------ dedupe times
    dropped = 0
    if not a.keep_duplicates:
        t_keep, f_keep = [], []
        prev = None
        for t, f in zip(times, frames):
            if prev is not None and abs(t - prev) < 1e-9:
                dropped += 1
                continue
            prev = t
            t_keep.append(t)
            f_keep.append(f)
        times, frames = t_keep, f_keep
    if len(frames) < 3:
        sys.exit("error: fewer than 3 frames left after --start/--end/--stride/dedup")

    # ---------------------------------------------------------------- selection
    if a.species and a.atoms:
        sys.exit("error: use either --species or --atoms, not both")
    if a.species:
        if not labels_all:
            sys.exit("error: --species needs element labels; pass --structure, "
                     "--elems, or run inside the QE job directory")
        try:
            want = {norm_symbol(s) for s in a.species.replace(",", " ").split()}
            normed = [norm_symbol(l) for l in labels_all]
        except KeyError as e:
            sys.exit(f"error: unknown element symbol {e.args[0]!r} "
                     f"(species in this file: "
                     f"{', '.join(sorted(set(labels_all)))}; --list-atoms to see all)")
        idx = [i for i, s in enumerate(normed) if s in want]
        missing = want - set(normed)
        if missing:
            sys.exit("error: species not present: " + ", ".join(sorted(missing))
                     + " (found: " + ", ".join(sorted(set(normed))) + ")")
    elif a.atoms:
        idx = [i - 1 for i in parse_index_list(a.atoms)]
        bad = [i + 1 for i in idx if i < 0 or i >= nat]
        if bad:
            sys.exit(f"error: atom index out of range 1..{nat}: {bad}")
    else:
        idx = list(range(nat))

    if a.list_atoms:
        print(f"{len(idx)} selected atoms of {nat} in {a.traj}"
              + (f"  (labels from {label_src})" if labels_all else ""))
        print(f"{'idx':>5}  {'species':<8} {'x':>12} {'y':>12} {'z':>12}")
        for i in idx:
            lab = labels_all[i] if labels_all else "?"
            x, y, z = frames[0][3 * i:3 * i + 3]
            print(f"{i + 1:5d}  {lab:<8} {x:12.5f} {y:12.5f} {z:12.5f}")
        return

    # keep only the selected atoms, as flat coordinate lists
    frames = [[v for i in idx for v in f[3 * i:3 * i + 3]] for f in frames]
    N = len(idx)

    # ------------------------------------------------------------------- unwrap
    if a.unwrap:
        frames = unwrap(frames, N, cells)
    elif fmt != "mdtrj" and looks_wrapped(frames, cells):
        print("warning: coordinates look WRAPPED (jumps larger than half the cell "
              "between consecutive frames).\n"
              "         MSD/D will be inflated -- rerun with --unwrap"
              + (" AND --stride 1 (unwrapping subsampled frames can fold real "
                 "motion)" if a.stride > 1 else ""))

    # ---------------------------------------------------------------- lag range
    t0 = times[0]
    tmax = times[-1] - t0
    if tmax <= 0:
        sys.exit("error: trajectory has no time span")
    if a.max_lag_ps is not None:
        kmax = max(1, min(len(frames) - 1,
                          int(math.floor(a.max_lag_ps * 1000.0
                                         / max(times[1] - times[0], 1e-9)))))
        kmax = min(kmax, len(frames) - 1)
        while kmax > 1 and times[kmax] - t0 > a.max_lag_ps * 1000.0 + 1e-6:
            kmax -= 1
    else:
        kmax = int(round(a.max_lag_frac * (len(frames) - 1)))
        kmax = max(1, min(kmax, len(frames) - 1))
    n_lags = kmax + 1

    # ---------------------------------------------------------- origin sampling
    stride = a.origin_stride
    auto_stride = False
    if stride <= 0:
        if _np is not None:
            stride = 1
        else:
            # work ~ average #origins * #lags * N atoms
            work = (len(frames) - 0.5 * kmax) * n_lags * N
            stride = max(1, int(math.ceil(work / WORK_BUDGET)))
            auto_stride = stride > 1

    per_atom_at = kmax if a.per_atom else None
    if _np is not None:
        X = _np.asarray(frames, dtype=float).reshape(len(frames), N, 3)
        rows, per = msd_numpy(X, kmax, stride, per_atom_at)
    else:
        rows, per = msd_python(frames, kmax, stride, N, per_atom_at)

    # ------------------------------------------------------------------ output
    out = a.out or (os.path.splitext(a.traj)[0] + "_msd.dat")
    comp = " ".join(f"{s}:{sum(1 for i in idx if norm_symbol(labels_all[i]) == s)}"
                    for s in dict.fromkeys(norm_symbol(labels_all[i]) for i in idx)) \
        if labels_all else f"{N} atoms"
    header = [
        "qe_msd.py -- Quantum ESPRESSO mean square displacement",
        f"input        : {os.path.abspath(a.traj)}",
        f"format       : {fmt}" + (f"   labels from {label_src}" if labels_all else ""),
        f"selection    : {comp}   ({N} of {nat} atoms"
        + (f", indices {idx[0] + 1}..{idx[-1] + 1}" if len(idx) > 1 else
           f", index {idx[0] + 1}") + ")"
        + ("   [unwrapped]" if a.unwrap else ""),
        f"frames       : {len(frames)} selected (start {first}, end {last}, stride "
        f"{a.stride}" + (f", {dropped} duplicate timestamp(s) dropped"
                         if dropped else "") + ")",
        f"time         : {times[0]:.4f} .. {times[-1]:.4f} fs "
        f"({times[0] / 1000:.4f} .. {times[-1] / 1000:.4f} ps)"
        + (f", dt {dt_report} fs" if isinstance(dt_report, float) else ""),
        f"lag range    : {kmax} frames, 0 .. {(times[kmax] - t0) / 1000:.4f} ps",
        f"origins      : every {stride} frame(s), about "
        f"{int(round((len(frames) - 0.5 * kmax) / stride))} per lag"
        + ("  (auto-reduced: numpy not installed)" if auto_stride else "")
        + ("  [single origin t=0]" if stride >= len(frames) else ""),
        "columns      : time_ps time_fs msd_x msd_y msd_z msd_tot n_origins   [A^2]",
    ]

    lines = []
    for k, (mx, my, mz, mt, cnt) in enumerate(rows):
        tl = (times[k] - t0)
        lines.append(f"{tl / 1000.0:12.6f} {tl:14.4f} {mx:14.8e} {my:14.8e} "
                     f"{mz:14.8e} {mt:14.8e} {cnt:9d}")
    text = "\n".join("# " + h for h in header) + "\n" + "\n".join(lines) + "\n"
    if out == "-":
        sys.stdout.write(text)
    else:
        with open(out, "w") as fo:
            fo.write(text)

    # -------------------------------------------------------------------- fit
    fit_info = None
    if not a.no_fit:
        if a.fit:
            try:
                fa, fb = (float(v) for v in a.fit.split(":"))
            except ValueError:
                sys.exit("error: --fit expects 'A:B' in ps")
        else:
            fa, fb = 0.5 * (times[kmax] - t0) / 1000.0, (times[kmax] - t0) / 1000.0
        sel = [(i, rows[i]) for i in range(n_lags)
               if fa <= (times[i] - t0) / 1000.0 <= fb]
        if len(sel) < 3:
            print(f"warning: only {len(sel)} points in fit window {fa}:{fb} ps; "
                  "fit skipped")
        else:
            xs = [(times[i] - t0) / 1000.0 for i, _ in sel]
            fits = {}
            for name, col in (("x", 0), ("y", 1), ("z", 2), ("tot", 3)):
                fits[name] = linfit(xs, [r[col] for _, r in sel])
            fit_info = (fa, fb, len(sel), fits)

    # ------------------------------------------------------------------ report
    if not a.quiet:
        print("\n".join(header))
        print(f"written      : {out}" if out != "-" else "")
        if fit_info:
            fa, fb, nfit, fits = fit_info
            print(f"\nfit window   : {fa:.4f} .. {fb:.4f} ps ({nfit} points)"
                  "   MSD = slope*t + intercept")
            for name in ("tot", "x", "y", "z"):
                slope, icept, r2 = fits[name]
                d3 = slope / 6.0
                d1 = slope / 2.0
                tag = "D_3D=slope/6" if name == "tot" else f"D_{name}=slope/2"
                print(f"  {name:3s} : slope {slope:12.6g} A^2/ps  intercept "
                      f"{icept:10.4g}  R2 {r2:6.4f}   {tag:12s} "
                      f"{d3 if name == 'tot' else d1:.6g} A^2/ps = "
                      f"{(d3 if name == 'tot' else d1) * A2PS_TO_CM2S:.4g} cm^2/s"
                      f" = {(d3 if name == 'tot' else d1) * A2PS_TO_M2S:.4g} m^2/s")
        if not _np:
            print("\nnote: numpy is not importable here -- pure-Python kernels used "
                  "(same numbers, slower).")

    # -------------------------------------------------------------- per-atom
    if a.per_atom and per is not None:
        with open(a.per_atom, "w") as fo:
            fo.write(f"# per-atom MSD at lag {kmax} frames "
                     f"({(times[kmax] - t0) / 1000:.4f} ps), N_origins per atom\n")
            fo.write("# idx  species        msd_x        msd_y        msd_z"
                     "        msd_tot   [A^2]\n")
            for j, i in enumerate(idx):
                lab = norm_symbol(labels_all[i]) if labels_all else "?"
                mx, my, mz = per[j]
                fo.write(f"{i + 1:5d}  {lab:<8} {mx:12.6e} {my:12.6e} "
                         f"{mz:12.6e} {mx + my + mz:12.6e}\n")
        if not a.quiet:
            print(f"per-atom MSD : {a.per_atom}")

    # ------------------------------------------------------------------- plot
    if a.plot:
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            sys.exit("error: --plot needs matplotlib (not available in this python)")
        tp = [(times[i] - t0) / 1000.0 for i in range(n_lags)]
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        for name, col, style in (("total", 3, "-"), ("x", 0, "--"),
                                 ("y", 1, ":"), ("z", 2, "-.")):
            axes[0].plot(tp, [r[col] for r in rows], style, label=name)
        axes[0].set_xlabel("t (ps)")
        axes[0].set_ylabel("MSD (A^2)")
        axes[0].set_title("MSD, " + comp)
        axes[0].legend()
        axes[0].grid(alpha=0.3)
        for name, col, style in (("total", 3, "-"), ("x", 0, "--"),
                                 ("y", 1, ":"), ("z", 2, "-.")):
            ys = [max(r[col], 1e-12) for r in rows]
            axes[1].loglog([max(t, 1e-6) for t in tp], ys, style, label=name)
        axes[1].set_xlabel("t (ps)")
        axes[1].set_ylabel("MSD (A^2)")
        axes[1].set_title("log-log (slope 1 = diffusive)")
        axes[1].legend()
        axes[1].grid(alpha=0.3, which="both")
        fig.tight_layout()
        fig.savefig(a.plot, dpi=150)
        if not a.quiet:
            print(f"plot         : {a.plot}")


if __name__ == "__main__":
    main()
