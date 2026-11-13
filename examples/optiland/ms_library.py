"""A metasurface library of any meta-atom and the choice of atoms for a target phase: a port of
engine/include/metasurface/metasurface.hpp to NumPy, vectorized over rays. docs/METASURFACE.md
gives the model; the C++ header's comments the details, which this follows line by line so that
engine/tools/msquery can check it value by value (check_port.py).

Lengths in nm, angles in degrees. A Jones matrix is the last axis of 4: t_ss, t_sp, t_ps, t_pp
(first index out, second in), in the engine's s (z x k; y at theta = 0) and p (k x s), or for a
supercell library in the basis fixed to the grating (Library.supercell). An atom's parameters
are a last axis of one per parameter, in the library's order (Library.names); a library of one
parameter also takes them without that axis.
"""

from __future__ import annotations

import itertools
import re
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

_TOL = 1e-9


@dataclass
class Library:
    hexagonal: bool = False
    # A supercell library (engine/tools/supercell): the design order of a zone of N posts. Its one
    # parameter is 1 / N, its phi the azimuth from the zone's grating vector, folded by the one
    # mirror y -> -y (C1v) into 0..180. load() puts its Jones matrices in a basis fixed to the
    # grating: in, e1 = the grating's y made normal to the incident ray and e2 = k x e1; out, f1
    # and f2 the same for the order's direction.
    supercell: bool = False
    atom: str = "post"                      # the meta-atom (atoms.hpp), or "supercell"
    names: list = field(default_factory=list)  # its parameters, as the columns name them
    # The symmetry its cells share: unchanged by turns of 360 / turns degrees and, if mirror, by
    # the mirror y -> -y (Cn or Cnv).
    turns: int = 4
    mirror: bool = True
    period: float = 0.0
    height: float = 0.0
    n_incident: np.ndarray = field(default_factory=lambda: np.zeros(0))  # per wavelength
    n_exit: np.ndarray = field(default_factory=lambda: np.zeros(0))
    wavelength: np.ndarray = field(default_factory=lambda: np.zeros(0))  # the grids, ascending
    params: list = field(default_factory=list)  # a grid per parameter
    theta: np.ndarray = field(default_factory=lambda: np.zeros(0))
    phi: np.ndarray = field(default_factory=lambda: np.zeros(0))
    data: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 0, 0, 4), complex))  # [w, *params, t, p, 4]

    @property
    def radius(self) -> np.ndarray:
        """The grid of a library of one parameter (a post's radius; a supercell's 1 / N)."""
        return self.params[0]

    @property
    def symmetry(self) -> str:
        return f"C{self.turns}{'v' if self.mirror else ''}"


def azimuth_range(L: Library) -> float:
    """The azimuths a library of this symmetry covers: 0 to this many degrees."""
    return (180.0 if L.mirror else 360.0) / L.turns


def _number(s: str) -> float:
    """A number's leading real part, as std::stod reads it (a complex index: its real part)."""
    m = re.match(r"\s*[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", s)
    if not m:
        raise ValueError(f"not a number: {s!r}")
    return float(m.group(0))


def _numbers(s: str) -> np.ndarray:
    return np.array([_number(item) for item in s.split(",")])


def _find(g: np.ndarray, x: float) -> int:
    hits = np.nonzero(np.abs(g - x) <= _TOL * (1 + abs(x)))[0]
    return int(hits[0]) if hits.size else -1


def _bracket(g: np.ndarray, x: np.ndarray):
    """The bracket of each x in g: index i, the weight f of g[i + 1], and whether x is inside g."""
    x = np.asarray(x, dtype=float)
    tol = _TOL * (1 + np.abs(x))
    if g.size == 1:
        return np.zeros(x.shape, int), np.zeros(x.shape), np.abs(x - g[0]) <= tol
    ok = (x >= g[0] - tol) & (x <= g[-1] + tol)
    i = np.searchsorted(g[1:-1], x, side="left")  # the k of "while x > g[k + 1]: ++k"
    f = np.clip((x - g[i]) / (g[i + 1] - g[i]), 0.0, 1.0)
    return i, f, ok


def blend(a: np.ndarray, b: np.ndarray, f) -> np.ndarray:
    """Between a and b, weight f of b: magnitude and phase each linearly, the phase the shorter way.
    Where one is zero, or they are opposite (b = -a, a sign the symmetry sets), linearly through
    zero. Halves round away from zero, as std::round does."""
    f = np.asarray(f, dtype=float)
    ma, mb = np.abs(a), np.abs(b)
    d = np.angle(b) - np.angle(a)
    u = d / (2 * np.pi)
    d -= 2 * np.pi * np.where(np.abs(u - np.trunc(u)) == 0.5, np.trunc(u) + np.sign(u), np.round(u))
    polar = (ma + f * (mb - ma)) * np.exp(1j * (np.angle(a) + f * d))
    out = np.where((ma == 0) | (mb == 0) | (np.abs(a + b) <= 1e-12 * (ma + mb)), a + f * (b - a), polar)
    out = np.where(f == 0, a, out)
    return np.where(f == 1, b, out)


def _engine_s(d: np.ndarray) -> np.ndarray:
    s = np.cross([0.0, 0.0, 1.0], d)
    n = np.linalg.norm(s, axis=-1, keepdims=True)
    return np.where(n**2 > 1e-24, s / np.where(n > 0, n, 1), [0.0, 1.0, 0.0])


def _normal_to(d: np.ndarray, y=(0.0, 1.0, 0.0)) -> np.ndarray:
    """y made normal to d, unit."""
    y = np.asarray(y, dtype=float)
    v = y - np.sum(y * d, axis=-1, keepdims=True) * d
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _dot(a, b):
    return np.sum(a * b, axis=-1)


def _to_grating_basis(L: Library) -> None:
    """The Jones matrices from the engine's s and p (and the order's) into the grating-fixed basis.
    Rows whose order is evanescent stay as they are (zero)."""
    deg = np.pi / 180
    inverse_n = L.params[0]
    for w in range(L.wavelength.size):
        ni, ne = L.n_incident[w], L.n_exit[w]
        for r in range(inverse_n.size):
            for t in range(L.theta.size):
                th = L.theta[t] * deg
                for p in range(L.phi.size):
                    ph = L.phi[p] * deg
                    k = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
                    tx = (ni * k[0] + L.wavelength[w] * inverse_n[r] / L.period) / ne
                    ty = ni * k[1] / ne
                    if tx * tx + ty * ty >= 1:
                        continue
                    d = np.array([tx, ty, np.sqrt(1 - tx * tx - ty * ty)])
                    s, s1 = _engine_s(k), _engine_s(d)
                    pk, p1 = np.cross(k, s), np.cross(d, s1)
                    e1, f1 = _normal_to(k), _normal_to(d)
                    e2, f2 = np.cross(k, e1), np.cross(d, f1)
                    M = np.array([[s @ e1, s @ e2], [pk @ e1, pk @ e2]])  # engine in <- fixed in
                    Q = np.array([[f1 @ s1, f1 @ p1], [f2 @ s1, f2 @ p1]])  # fixed out <- engine out
                    J = L.data[w, r, t, p].reshape(2, 2)
                    L.data[w, r, t, p] = (Q @ J @ M).reshape(4)


def _fill_phi(L: Library, seen: np.ndarray) -> None:
    """Each missing azimuth filled from those on either side, at the same wavelength, width and theta.
    Every (wavelength, width, theta) needs phi 0 and 180."""
    P = L.phi.size
    data, seen = L.data.reshape(-1, P, 4), seen.reshape(-1, P)
    for base in range(data.shape[0]):
        if not (seen[base, 0] and seen[base, P - 1]):
            raise ValueError("a supercell width without phi 0 and 180")
        for p in range(1, P - 1):
            if seen[base, p]:
                continue
            a, b = p - 1, p + 1
            while not seen[base, a]:
                a -= 1
            while not seen[base, b]:
                b += 1
            f = (L.phi[p] - L.phi[a]) / (L.phi[b] - L.phi[a])
            data[base, p] = blend(data[base, a], data[base, b], f)


def _parse_symmetry(text: str):
    """(turns, mirror) from Cn or Cnv, or None."""
    m = re.fullmatch(r"C([1-9])(v?)", text)
    return (int(m.group(1)), m.group(2) == "v") if m else None


def load(path: str) -> Library:
    """Reads a library (engine/tools/library in angle mode, or engine/tools/supercell)."""
    lib = Library()
    keys: dict[str, str] = {}
    rows = []
    columns = False
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line[0] == "#":
                if "=" in line:
                    k, v = line[1:].split("=", 1)
                    keys[k.lstrip(" ")] = v
                continue
            if not columns:
                # wavelength, the parameters, theta, phi, ...; a supercell library: posts, wavelength, theta, phi, ...
                lib.supercell = line.startswith("posts,wavelength,theta,phi,")
                angles = line.find(",theta,phi,")
                if lib.supercell:
                    lib.names = ["1/N"]
                elif line.startswith("wavelength,") and angles > 10:
                    lib.names = line[11:angles].split(",")
                else:
                    raise ValueError(f"not a library in angle mode or of supercells: {path}")
                columns = True
                continue
            v = _numbers(line)
            P = len(lib.names)
            if v.size != P + 13:
                raise ValueError(f"a row without {P + 13} numbers: {line}")
            j = v[P + 5::2] + 1j * v[P + 6::2]
            rows.append(((v[1], 1.0 / v[0], v[2], v[3]) if lib.supercell else tuple(v[:P + 3]), j))
    if not columns:
        raise ValueError(f"{path}: no column names")
    for k in ("lattice", "period", "height", "incident", "exit"):
        if k not in keys:
            raise ValueError(f"{path}: the header has no {k}")
    lib.hexagonal = keys["lattice"] == "hexagonal"
    lib.period = _number(keys["period"])
    lib.height = _number(keys["height"])
    lib.atom = "supercell" if lib.supercell else keys.get("atom", "post")
    if "symmetry" in keys:
        sym = _parse_symmetry(keys["symmetry"])
        if sym is None:
            raise ValueError(f"{path}: symmetry is Cn or Cnv: {keys['symmetry']}")
        lib.turns, lib.mirror = sym
    else:
        lib.turns, lib.mirror = (1, True) if lib.supercell else (6, True) if lib.hexagonal else (4, True)
    if not lib.supercell and (6 if lib.hexagonal else 4) % lib.turns != 0:
        raise ValueError(f"{path}: a {keys['lattice']} lattice cannot have the symmetry {keys.get('symmetry')}")
    grids = [[] for _ in range(len(lib.names) + 3)]
    for key, _ in rows:
        for g, x in zip(grids, key):
            if not any(abs(e - x) <= _TOL * (1 + abs(x)) for e in g):
                g.append(x)
    grids = [np.array(sorted(g)) for g in grids]
    lib.wavelength, lib.params, lib.theta, lib.phi = grids[0], grids[1:-2], grids[-2], grids[-1]
    W = lib.wavelength.size
    lib.n_incident, lib.n_exit = _numbers(keys["incident"]), _numbers(keys["exit"])
    if lib.n_incident.size == 1:
        lib.n_incident = np.full(W, lib.n_incident[0])
    if lib.n_exit.size == 1:
        lib.n_exit = np.full(W, lib.n_exit[0])
    if lib.n_incident.size != W or lib.n_exit.size != W:
        raise ValueError(f"{path}: the media's indices do not match the wavelengths")
    shape = tuple(g.size for g in grids)
    n = int(np.prod(shape))
    if len(rows) > n or (not lib.supercell and len(rows) != n):
        raise ValueError(f"{path}: the rows are not a complete grid of wavelength, the parameters, theta and phi")
    lib.data = np.zeros(shape + (4,), complex)
    seen = np.zeros(shape, bool)
    for key, j in rows:
        at = tuple(_find(g, x) for g, x in zip(grids, key))
        if seen[at]:
            raise ValueError(f"{path}: a row appears twice")
        seen[at] = True
        lib.data[at] = j
    if lib.supercell:
        _to_grating_basis(lib)
        _fill_phi(lib, seen)
    fold = azimuth_range(lib)
    if lib.theta[0] != 0:
        raise ValueError(f"{path}: the library needs theta = 0")
    if lib.phi.size > 1 and (lib.phi[0] > 1e-9 or lib.phi[-1] < fold - 1e-9):
        raise ValueError(f"{path}: phi must run from 0 to {int(fold)} degrees for the symmetry {lib.symmetry}")
    return lib


def _atoms(L: Library, q) -> list:
    """The parameters q as one array per parameter (a library of one parameter takes them bare)."""
    q = np.asarray(q, dtype=float)
    P = len(L.params)
    if P == 1 and (q.ndim == 0 or q.shape[-1] != 1):
        q = q[..., None]
    if q.shape[-1] != P:
        raise ValueError(f"the library's atom takes {P} parameters ({', '.join(L.names)})")
    return [q[..., k] for k in range(P)]


def jones(L: Library, w, q, theta, phi):
    """The Jones matrix of the meta-atom with parameters q at wavelength w (nm), for incidence at
    theta from the normal (degrees, in the incident medium) in the plane at azimuth phi from the
    lattice's x axis. Broadcasts its arguments; returns (J [..., 4], ok), ok False where w, a
    parameter or theta is outside the library (J zero there)."""
    qs = _atoms(L, q)
    w, *qs, theta, phi = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (w, *qs, theta, phi)))
    # Fold the azimuth: turns, then a mirror.
    turn = 360.0 / L.turns
    a = np.fmod(phi, turn)
    a = np.where(a < 0, a + turn, a)
    mirrored = (a > turn / 2) & L.mirror
    a = np.where(mirrored, turn - a, a)
    if L.phi.size == 1:
        a = np.full_like(a, L.phi[0])  # a library at one azimuth: taken as it is
    # The grids from the outermost: wavelength, the parameters, theta, phi.
    grids = [L.wavelength, *L.params, L.theta, L.phi]
    lo, hi, f = [], [], []
    ok = np.ones(w.shape, bool)
    for g, x in zip(grids, [w, *qs, theta, a]):
        i, fi, oki = _bracket(g, x)
        lo.append(i)
        hi.append(np.minimum(i + 1, g.size - 1))
        f.append(fi[..., None])
        ok &= oki

    # Blended from the innermost grid out: phi, theta, the last parameter, ..., wavelength.
    def at(d, index):
        if d == len(grids):
            return L.data[tuple(index)]
        return blend(at(d + 1, index + [lo[d]]), at(d + 1, index + [hi[d]]), f[d])

    j = at(0, [])
    j = np.where(mirrored[..., None], j * np.array([1, -1, -1, 1]), j)
    return np.where(ok[..., None], j, 0), ok


def media(L: Library, w):
    """The media's indices at wavelength w (nm), linearly between the library's (the nearest end's
    outside them)."""
    w = np.asarray(w, dtype=float)
    i, f, ok = _bracket(L.wavelength, w)
    i = np.where(ok, i, np.where(w < L.wavelength[0], 0, L.wavelength.size - 1))
    f = np.where(ok, f, 0.0)
    j = np.minimum(i + 1, L.wavelength.size - 1)
    return (L.n_incident[i] + f * (L.n_incident[j] - L.n_incident[i]),
            L.n_exit[i] + f * (L.n_exit[j] - L.n_exit[i]))


_POLARIZATIONS = {"x": (1.0, 0.0), "y": (0.0, 1.0), "x+iy": (np.sqrt(0.5), 1j * np.sqrt(0.5)),
                  "x-iy": (np.sqrt(0.5), -1j * np.sqrt(0.5))}


def parse_channel(text: str):
    """THE DESIGN CHANNEL, "in>out", each x, y, x+iy or x-iy ("y" is "y>y"): the polarization the
    target phase is meant for, in and out, at normal incidence (metasurface.hpp, Channel).
    Returns (in, out, name)."""
    a, _, b = text.partition(">")
    b = b or a
    if a not in _POLARIZATIONS or b not in _POLARIZATIONS:
        raise ValueError(f"not a channel: {text!r} (in>out, each x, y, x+iy or x-iy)")
    return _POLARIZATIONS[a], _POLARIZATIONS[b], f"{a}>{b}"


def channel_amplitude(j: np.ndarray, channel) -> np.ndarray:
    """The channel's amplitude out^H J in, J in x and y: at normal incidence the engine's s is y
    and its p is -x, so J_xx = t_pp, J_xy = -t_ps, J_yx = -t_sp, J_yy = t_ss."""
    cin, cout = channel[0], channel[1]
    J = ((j[..., 3], -j[..., 2]), (-j[..., 1], j[..., 0]))
    a = 0
    for o in range(2):
        for i in range(2):
            a = a + np.conj(cout[o]) * J[o][i] * cin[i]
    return a


def _to_rectangle(x, y, a, b):
    """The distance from (x, y) to the centered rectangle of half sides a, b (0 inside)."""
    return np.hypot(np.maximum(0.0, np.abs(x) - a), np.maximum(0.0, np.abs(y) - b))


def _to_ellipse(x, y, a, b):
    """The distance from (x, y) to the centered ellipse of semi-axes a along x, b along y (0
    inside): the nearest point (a cos t, b sin t) in the first quadrant by bisection on the
    distance's derivative in t, a fixed 200 steps, as metasurface.hpp finds it."""
    x, y = np.abs(x), np.abs(y)
    inside = (x / a) * (x / a) + (y / b) * (y / b) <= 1
    lo, hi = np.zeros(np.broadcast(x, y, a, b).shape), np.full(np.broadcast(x, y, a, b).shape, np.pi / 2)
    for _ in range(200):
        t = 0.5 * (lo + hi)
        neg = x * a * np.sin(t) - y * b * np.cos(t) + (b * b - a * a) * np.sin(t) * np.cos(t) < 0
        lo, hi = np.where(neg, t, lo), np.where(neg, hi, t)
    t = 0.5 * (lo + hi)
    return np.where(inside, 0.0, np.hypot(x - a * np.cos(t), y - b * np.sin(t)))


def _neighbors(period: float, hexagonal: bool) -> list:
    """The neighboring lattice sites, one of each pair +-d."""
    P, h = period, np.sqrt(3.0) / 2
    if hexagonal:
        return [(P, 0.0), (P / 2, P * h), (-P / 2, P * h), (0.0, 2 * P * h), (1.5 * P, P * h), (1.5 * P, -P * h)]
    return [(P, 0.0), (0.0, P), (P, P), (P, -P)]


def smallest_feature(atom: str, q, period: float, hexagonal: bool) -> np.ndarray:
    """THE SMALLEST FEATURE of an atom in its lattice (metasurface.hpp, smallest_feature): the least
    of its solid widths, its openings and its gaps to the copies at the neighboring sites, exactly.
    A stack takes the least over its two layers; an atom of size 0 has none (inf), and so does a
    supercell. q is [..., parameters]; returns [...]."""
    q = np.asarray(q, dtype=float)
    sites = _neighbors(period, hexagonal)
    inf = np.inf

    def round_(r):
        f = 2 * r
        for dx, dy in sites:
            f = np.minimum(f, np.hypot(dx, dy) - 2 * r)
        return np.where(r > 0, f, inf)

    if atom in ("post", "hole"):
        return round_(q[..., 0])
    if atom == "stack":
        return np.minimum(round_(q[..., 0]), round_(q[..., 1]))
    if atom == "ring":
        r, ratio = q[..., 0], q[..., 1]
        f = np.minimum(round_(r), r * (1 - ratio))
        f = np.where(ratio > 0, np.minimum(f, 2 * r * ratio), f)
        return np.where(r > 0, f, inf)
    if atom in ("square", "fin", "ellipse"):
        if atom == "square":
            a = b = q[..., 0] / 2
            angle = np.zeros_like(a)
        elif atom == "fin":
            a, b, angle = q[..., 0] / 2, q[..., 1] / 2, q[..., 2]
        else:
            a, b, angle = q[..., 0], q[..., 1], q[..., 2]
        f = 2 * np.minimum(a, b)
        c, s = np.cos(angle * np.pi / 180), np.sin(angle * np.pi / 180)
        for dx, dy in sites:
            x, y = c * dx + s * dy, -s * dx + c * dy   # into the shape's frame
            with np.errstate(divide="ignore", invalid="ignore"):
                d = _to_ellipse(x, y, 2 * a, 2 * b) if atom == "ellipse" else _to_rectangle(x, y, 2 * a, 2 * b)
            f = np.minimum(f, d)
        return np.where((a > 0) & (b > 0), f, inf)
    if atom == "cross":
        h, a = q[..., 0] / 2, q[..., 1] / 2
        arms = [(h, a), (a, h)]
        f = 2 * a
        for dx, dy in sites:
            for u in arms:
                for v in arms:
                    f = np.minimum(f, _to_rectangle(dx, dy, u[0] + v[0], u[1] + v[1]))
        return np.where(a > 0, f, inf)
    return np.full(q.shape[:-1], inf)


def library_feature(L: Library, q) -> np.ndarray:
    """The smallest feature of the library's atoms q, [..., parameters]."""
    q = np.asarray(q, dtype=float)
    if L.supercell:
        return np.full(q.shape[:-1], np.inf)
    return smallest_feature(L.atom, q, L.period, L.hexagonal)


def candidates(L: Library, min_feature: float = 0.0) -> np.ndarray:
    """The atoms the choice searches: every combination of the parameters on a grid finer than the
    library's (20 steps to an interval for one parameter, 8 for more), the last parameter fastest;
    with min_feature (nm), only those whose smallest feature is at least that. Returns [atoms,
    parameters]."""
    sub = 20 if len(L.params) == 1 else 8
    fine = []
    for g in L.params:
        f = []
        for i in range(g.size):
            last = i + 1 == g.size
            for k in range(1 if last else sub):
                f.append(g[i] + (0.0 if last else (g[i + 1] - g[i]) * k / sub))
        fine.append(f)
    qs = np.array(list(itertools.product(*fine)))
    if min_feature > 0:
        qs = qs[library_feature(L, qs) >= min_feature - 1e-9]
    return qs


def _searched(L: Library, min_feature: float) -> np.ndarray:
    """The candidates within min_feature; none is an error (metasurface.hpp's choice is not ok)."""
    qs = candidates(L, min_feature)
    if qs.shape[0] == 0:
        raise ValueError(f"no atom in the library has a smallest feature of {min_feature:g} nm or more")
    return qs


def amplitudes(L: Library, qs: np.ndarray, w_nm: float, channel: str) -> np.ndarray:
    """The atoms' amplitudes in the channel at normal incidence and wavelength w_nm, scaled so the
    square is the power transmitted (a sqrt(n_exit / n_incident))."""
    ni, ne = media(L, w_nm)
    j, ok = jones(L, w_nm, qs, 0.0, 0.0)
    if not ok.all():
        raise ValueError(f"the wavelength {w_nm:g} nm is not in the library")
    return channel_amplitude(j, parse_channel(channel)) * np.sqrt(ne / ni)


def choose(L: Library, design_nm: float, channel: str = "y>y", bins: int = 3600,
           min_feature: float = 0.0) -> np.ndarray:
    """THE CHOICE OF META-ATOMS. For each of `bins` target phases psi, the atom whose amplitude in
    the design channel at normal incidence and the design wavelength, scaled so its square is the
    power transmitted (a sqrt(n_exit / n_incident)), is nearest e^{i psi}; searching every
    combination of the parameters on a grid finer than the library's (20 steps to an interval for
    one parameter, 8 for more), and with min_feature (nm) only atoms whose smallest feature is at
    least that. Returns the atom's parameters per bin, [bins, parameters]."""
    if L.supercell or not L.params:
        raise ValueError("no choice of atoms from a supercell library")
    qs = _searched(L, min_feature)
    ts = amplitudes(L, qs, design_nm, channel)
    target = np.exp(2j * np.pi * (np.arange(bins) + 0.5) / bins)
    best = np.empty(bins, int)
    for start in range(0, bins, 64):   # in blocks, to keep [bins, atoms] small
        t = target[start:start + 64, None]
        best[start:start + 64] = np.argmin(np.abs(ts[None, :] - t) ** 2, axis=1)
    return qs[best]


def atom_for(choice: np.ndarray, psi) -> np.ndarray:
    """The atom chosen for target phase psi (radians): its parameters, [..., parameters]."""
    bins = choice.shape[0]
    u = np.fmod(np.asarray(psi, dtype=float) / (2 * np.pi), 1.0)
    u = np.where(u < 0, u + 1, u)
    return choice[np.minimum(bins - 1, (u * bins).astype(int))]


def post_for(choice: np.ndarray, psi) -> np.ndarray:
    """A library of one parameter: the post radius (or the one size) for psi."""
    return atom_for(choice, psi)[..., 0]


def choose_pair(L: Library, target_1, target_2, bins: int = 120, min_feature: float = 0.0) -> np.ndarray:
    """THE CHOICE FOR TWO TARGETS, each (wavelength_nm, channel): for each pair of target phases
    (psi_1, psi_2), `bins` steps each, the atom whose scaled amplitudes minimize
    |a_1 - e^{i psi_1}|^2 + |a_2 - e^{i psi_2}|^2 among the candidates choose() searches
    (metasurface.hpp, choose_pair). Returns [bins, bins, parameters], psi_2 fastest."""
    return choose_targets(L, [target_1, target_2], bins, min_feature)


def choose_targets(L: Library, targets, bins: int, min_feature: float = 0.0) -> np.ndarray:
    """THE CHOICE FOR ANY NUMBER OF TARGETS, each (wavelength_nm, channel): for each combination of
    target phases, `bins` steps each, the atom whose scaled amplitudes minimize
    |a_1 - e^{i psi_1}|^2 + ... + |a_K - e^{i psi_K}|^2 among the candidates choose() searches
    (metasurface.hpp, choose_targets). Returns [bins, ..., bins, parameters], the last target's
    phase fastest."""
    if L.supercell or not L.params:
        raise ValueError("no choice of atoms from a supercell library")
    K = len(targets)
    qs = _searched(L, min_feature)
    a = [amplitudes(L, qs, w, ch) for w, ch in targets]
    e = np.exp(2j * np.pi * (np.arange(bins) + 0.5) / bins)
    best = np.empty((bins ** (K - 1), bins), int)
    for o in range(bins ** (K - 1)):
        digits = np.unravel_index(o, (bins,) * (K - 1)) if K > 1 else ()
        head = np.zeros(qs.shape[0])   # the cost of every target but the last, summed in order
        for k in range(K - 1):
            d = a[k] - e[digits[k]]
            head = head + (d.real ** 2 + d.imag ** 2)
        for start in range(0, bins, 16):   # in blocks, to keep [bins, atoms] small
            d = a[K - 1][None, :] - e[start:start + 16, None]
            best[o, start:start + 16] = np.argmin(head[None, :] + (d.real ** 2 + d.imag ** 2), axis=1)
    return qs[best.reshape((bins,) * K)]


def _unpolarized(L: Library, qs: np.ndarray, w_nm: float, theta: float, phi: float = 0.0):
    """The atoms' t_ss and t_pp at this incidence, scaled so the squares are powers: [2, atoms]."""
    ni, ne = media(L, w_nm)
    j, ok = jones(L, w_nm, qs, theta, phi)
    if not ok.all():
        raise ValueError(f"{w_nm:g} nm or {theta:g} degrees is not in the library")
    return np.stack([j[:, 0], j[:, 3]]) * np.sqrt(ne / ni)


def angle_phases(L: Library, choice: np.ndarray, waves_nm, angles) -> np.ndarray:
    """The common phase factor of the choice's design order at each target and angle, [targets,
    angles]: the phase of the average over every combination of target phases of t e^{-i psi}, t
    the atoms' t_ss and t_pp at that angle. A lens does not see a phase common to all its atoms."""
    K, bins = len(waves_nm), choice.shape[0]
    flat = choice.reshape(-1, choice.shape[-1])
    psi = 2 * np.pi * (np.arange(bins) + 0.5) / bins
    grids = np.meshgrid(*([psi] * K), indexing="ij")
    out = np.ones((K, len(angles)), complex)
    for k, w in enumerate(waves_nm):
        undo = np.exp(-1j * grids[k].ravel())
        for i, (theta, _) in enumerate(angles):
            c = np.sum(_unpolarized(L, flat, w, theta) * undo)
            out[k, i] = c / abs(c)
    return out


def choose_targets_angles(L: Library, waves_nm, bins: int, angles, min_feature: float = 0.0,
                          rounds: int = 2) -> np.ndarray:
    """THE CHOICE FOR SEVERAL WAVELENGTHS AND ANGLES, for unpolarized light and atoms that do not
    mix polarizations (round posts and stacks at phi 0): for each combination of target phases, the
    atom minimizing sum over targets k, angles a (theta_deg, weight) and s, p of
    weight |t_{k,a} - c_{k,a} e^{i psi_k}|^2 / 2, with c_{k,a} the choice's own common phase at that
    angle (angle_phases; 1 in the first round, from the previous choice after). Angles 0 with
    weight 1 alone is choose_targets for y>y. Returns [bins, ..., bins, parameters]."""
    if L.supercell or not L.params:
        raise ValueError("no choice of atoms from a supercell library")
    K = len(waves_nm)
    qs = _searched(L, min_feature)
    t = [[_unpolarized(L, qs, w, theta) for theta, _ in angles] for w in waves_nm]   # [k][a] -> [2, atoms]
    weights = np.array([wt for _, wt in angles], float) / sum(wt for _, wt in angles)
    S = [sum(wt * 0.5 * np.sum(np.abs(t[k][i]) ** 2, axis=0) for i, wt in enumerate(weights)) for k in range(K)]
    e = np.exp(2j * np.pi * (np.arange(bins) + 0.5) / bins)
    c = np.ones((K, len(angles)), complex)
    choice = None
    for _ in range(rounds):
        # sum_a,pol w/2 |t - c e|^2 = S - 2 Re(B conj(e)) + const, B = sum_a,pol w/2 t conj(c).
        B = [sum(wt * 0.5 * np.sum(t[k][i], axis=0) * np.conj(c[k, i]) for i, wt in enumerate(weights))
             for k in range(K)]
        best = np.empty((bins ** (K - 1), bins), int)
        for o in range(bins ** (K - 1)):
            digits = np.unravel_index(o, (bins,) * (K - 1)) if K > 1 else ()
            head = np.zeros(qs.shape[0])
            for k in range(K - 1):
                head = head + S[k] - 2 * (B[k] * np.conj(e[digits[k]])).real
            for start in range(0, bins, 16):
                cost = S[K - 1][None, :] - 2 * (B[K - 1][None, :] * np.conj(e[start:start + 16, None])).real
                best[o, start:start + 16] = np.argmin(head[None, :] + cost, axis=1)
        choice = qs[best.reshape((bins,) * K)]
        c = angle_phases(L, choice, waves_nm, angles)
    return choice


def atom_for_targets(choice: np.ndarray, psis) -> np.ndarray:
    """The atom chosen for the target phases psis (radians), one per target."""
    bins = choice.shape[0]

    def b(psi):
        u = np.fmod(np.asarray(psi, dtype=float) / (2 * np.pi), 1.0)
        return np.minimum(bins - 1, (np.where(u < 0, u + 1, u) * bins).astype(int))
    return choice[tuple(b(p) for p in psis)]


def atom_for_pair(choice: np.ndarray, psi_1, psi_2) -> np.ndarray:
    """The atom chosen for the target phases psi_1 and psi_2 (radians)."""
    bins = choice.shape[0]

    def b(psi):
        u = np.fmod(np.asarray(psi, dtype=float) / (2 * np.pi), 1.0)
        return np.minimum(bins - 1, (np.where(u < 0, u + 1, u) * bins).astype(int))
    return choice[b(psi_1), b(psi_2)]


def zone_average(L: Library, choice: np.ndarray, psis=None) -> Library:
    """THE ZONE AVERAGE: the design order of a 2 pi zone of the chosen atoms,
    c_1 = (1 / 2 pi) integral over psi of J(atom(psi)) e^{-i psi}, at each of the library's
    wavelengths, thetas and phis; the whole Jones matrix of the order, whatever the channel.
    Returned as a library of one parameter, 0, so jones() interpolates and folds it as it does the
    atoms. In general, with `psis`, the average of J(choice[b]) e^{-i psis[b]} over b."""
    bins = choice.shape[0]
    if psis is None:
        psis = 2 * np.pi * (np.arange(bins) + 0.5) / bins
    undo = np.exp(-1j * np.asarray(psis)) / bins
    Z = Library(hexagonal=L.hexagonal, atom=L.atom, names=L.names, turns=L.turns, mirror=L.mirror,
                period=L.period, height=L.height, n_incident=L.n_incident, n_exit=L.n_exit,
                wavelength=L.wavelength, params=[np.array([0.0])], theta=L.theta, phi=L.phi)
    Z.data = np.zeros((L.wavelength.size, 1, L.theta.size, L.phi.size, 4), complex)
    for w in range(L.wavelength.size):
        for t in range(L.theta.size):
            for p in range(L.phi.size):
                j, _ = jones(L, L.wavelength[w], choice, L.theta[t], L.phi[p])
                Z.data[w, 0, t, p] = np.sum(j * undo[:, None], axis=0)
    return Z


def zone_average_pair(L: Library, choice: np.ndarray, target: int) -> Library:
    """The design order for target 1 or 2 of a choice for two targets: the average over every pair
    of J(atom(psi_1, psi_2)) e^{-i psi_target} (metasurface.hpp, zone_average)."""
    if target not in (1, 2):
        raise ValueError("the target is 1 or 2")
    return zone_average_targets(L, choice, target)


def zone_average_targets(L: Library, choice: np.ndarray, target: int) -> Library:
    """The design order for target k (1 to K) of a choice for K targets: the average over every
    cell of J(atom) e^{-i psi_k} (metasurface.hpp, zone_average)."""
    K = choice.ndim - 1
    if not 1 <= target <= K:
        raise ValueError(f"the target is 1 to {K}")
    bins = choice.shape[0]
    psi = 2 * np.pi * (np.arange(bins) + 0.5) / bins
    grids = np.meshgrid(*([psi] * K), indexing="ij")
    return zone_average(L, choice.reshape(bins ** K, -1), grids[target - 1].ravel())


def sampling(posts_per_zone) -> np.ndarray:
    """A zone of N posts keeps sinc(pi / N) of the design order's amplitude; fewer than one post per
    zone cannot make the order at all."""
    n = np.asarray(posts_per_zone, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.pi / n
        s = np.where(np.isinf(n), 1.0, np.sin(u) / u)
    return np.where(n > 1, s, 0.0)


# Libraries by file name, loaded once; choices and zone averages by library, design wavelength,
# channel and smallest feature.
@lru_cache(maxsize=None)
def cached_library(path: str) -> Library:
    return load(path)


@lru_cache(maxsize=None)
def cached_choice(path: str, design_nm: float, channel: str = "y>y", min_feature: float = 0.0) -> np.ndarray:
    return choose(cached_library(path), design_nm, channel, min_feature=min_feature)


@lru_cache(maxsize=None)
def cached_zones(path: str, design_nm: float, channel: str = "y>y", min_feature: float = 0.0) -> Library:
    return zone_average(cached_library(path), cached_choice(path, design_nm, channel, min_feature))


# The same for several targets, a tuple of (wavelength_nm, channel).
@lru_cache(maxsize=None)
def cached_targets_choice(path: str, targets: tuple, bins: int, min_feature: float = 0.0) -> np.ndarray:
    return choose_targets(cached_library(path), list(targets), bins, min_feature)


@lru_cache(maxsize=None)
def cached_targets_zones(path: str, targets: tuple, bins: int, target: int, min_feature: float = 0.0) -> Library:
    return zone_average_targets(cached_library(path), cached_targets_choice(path, targets, bins, min_feature), target)
