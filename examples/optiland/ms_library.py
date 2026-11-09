"""A metasurface post library and the choice of posts for a target phase: a port of
engine/include/metasurface/metasurface.hpp to NumPy, vectorized over rays. docs/METASURFACE.md
gives the model; the C++ header's comments the details, which this follows line by line so that
engine/tools/msquery can check it value by value (check_port.py).

Lengths in nm, angles in degrees. A Jones matrix is the last axis of 4: t_ss, t_sp, t_ps, t_pp
(first index out, second in), in the engine's s (z x k; y at theta = 0) and p (k x s), or for a
supercell library in the basis fixed to the grating (Library.supercell).
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

_TOL = 1e-9


@dataclass
class Library:
    hexagonal: bool = False
    # A supercell library (engine/tools/supercell): the design order of a zone of N posts. Its
    # "radius" is 1 / N, its phi the azimuth from the zone's grating vector, folded by the one
    # mirror y -> -y into 0..180. load() puts its Jones matrices in a basis fixed to the grating:
    # in, e1 = the grating's y made normal to the incident ray and e2 = k x e1; out, f1 and f2 the
    # same for the order's direction.
    supercell: bool = False
    period: float = 0.0
    height: float = 0.0
    n_incident: np.ndarray = field(default_factory=lambda: np.zeros(0))  # per wavelength
    n_exit: np.ndarray = field(default_factory=lambda: np.zeros(0))
    wavelength: np.ndarray = field(default_factory=lambda: np.zeros(0))  # the grid, ascending
    radius: np.ndarray = field(default_factory=lambda: np.zeros(0))
    theta: np.ndarray = field(default_factory=lambda: np.zeros(0))
    phi: np.ndarray = field(default_factory=lambda: np.zeros(0))
    data: np.ndarray = field(default_factory=lambda: np.zeros((0, 0, 0, 0, 4), complex))  # [w, r, t, p, 4]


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
    """Between a and b, weight f of b: magnitude and phase each linearly, the phase the shorter way."""
    f = np.asarray(f, dtype=float)
    ma, mb = np.abs(a), np.abs(b)
    d = np.angle(b) - np.angle(a)
    d -= 2 * np.pi * np.round(d / (2 * np.pi))
    polar = (ma + f * (mb - ma)) * np.exp(1j * (np.angle(a) + f * d))
    out = np.where((ma == 0) | (mb == 0), a + f * (b - a), polar)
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
    for w in range(L.wavelength.size):
        ni, ne = L.n_incident[w], L.n_exit[w]
        for r in range(L.radius.size):
            for t in range(L.theta.size):
                th = L.theta[t] * deg
                for p in range(L.phi.size):
                    ph = L.phi[p] * deg
                    k = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
                    tx = (ni * k[0] + L.wavelength[w] * L.radius[r] / L.period) / ne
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
                lib.supercell = line.startswith("posts,wavelength,theta,phi,")
                if not lib.supercell and not line.startswith("wavelength,radius,theta,phi,"):
                    raise ValueError(f"not a library in angle mode or of supercells: {path}")
                columns = True
                continue
            v = _numbers(line)
            if v.size != 14:
                raise ValueError(f"a row without 14 numbers: {line}")
            j = v[6::2] + 1j * v[7::2]
            rows.append(((v[1], 1.0 / v[0], v[2], v[3]) if lib.supercell else tuple(v[:4]), j))
    for k in ("lattice", "period", "height", "incident", "exit"):
        if k not in keys:
            raise ValueError(f"{path}: the header has no {k}")
    lib.hexagonal = keys["lattice"] == "hexagonal"
    lib.period = _number(keys["period"])
    lib.height = _number(keys["height"])
    grids = [[], [], [], []]
    for key, _ in rows:
        for g, x in zip(grids, key):
            if not any(abs(e - x) <= _TOL * (1 + abs(x)) for e in g):
                g.append(x)
    lib.wavelength, lib.radius, lib.theta, lib.phi = (np.array(sorted(g)) for g in grids)
    W = lib.wavelength.size
    lib.n_incident, lib.n_exit = _numbers(keys["incident"]), _numbers(keys["exit"])
    if lib.n_incident.size == 1:
        lib.n_incident = np.full(W, lib.n_incident[0])
    if lib.n_exit.size == 1:
        lib.n_exit = np.full(W, lib.n_exit[0])
    if lib.n_incident.size != W or lib.n_exit.size != W:
        raise ValueError(f"{path}: the media's indices do not match the wavelengths")
    shape = (W, lib.radius.size, lib.theta.size, lib.phi.size)
    n = int(np.prod(shape))
    if len(rows) > n or (not lib.supercell and len(rows) != n):
        raise ValueError(f"{path}: the rows are not a complete grid of wavelength, radius, theta and phi")
    lib.data = np.zeros(shape + (4,), complex)
    seen = np.zeros(shape, bool)
    for (w, r, t, p), j in rows:
        at = (_find(lib.wavelength, w), _find(lib.radius, r), _find(lib.theta, t), _find(lib.phi, p))
        if seen[at]:
            raise ValueError(f"{path}: a row appears twice")
        seen[at] = True
        lib.data[at] = j
    if lib.supercell:
        _to_grating_basis(lib)
        _fill_phi(lib, seen)
    fold = 180 if lib.supercell else 30 if lib.hexagonal else 45
    if lib.theta[0] != 0:
        raise ValueError(f"{path}: the library needs theta = 0")
    if lib.phi.size > 1 and (lib.phi[0] > 1e-9 or lib.phi[-1] < fold - 1e-9):
        raise ValueError(f"{path}: phi must run from 0 to {fold} degrees for this lattice")
    return lib


def jones(L: Library, w, r, theta, phi):
    """The Jones matrix of the post of radius r (nm) at wavelength w (nm), for incidence at theta
    from the normal (degrees, in the incident medium) in the plane at azimuth phi from the
    lattice's x axis. Broadcasts its arguments; returns (J [..., 4], ok), ok False where w, r or
    theta is outside the library (J zero there)."""
    w, r, theta, phi = np.broadcast_arrays(*(np.asarray(a, dtype=float) for a in (w, r, theta, phi)))
    # Fold the azimuth: turns, then a mirror.
    turn = 360.0 if L.supercell else 60.0 if L.hexagonal else 90.0
    a = np.fmod(phi, turn)
    a = np.where(a < 0, a + turn, a)
    mirrored = a > turn / 2
    a = np.where(mirrored, turn - a, a)
    if L.phi.size == 1:
        a = np.full_like(a, L.phi[0])  # a library at one azimuth: taken as it is
    iw, fw, okw = _bracket(L.wavelength, w)
    ir, fr, okr = _bracket(L.radius, r)
    it, ft, okt = _bracket(L.theta, theta)
    ip, fp, okp = _bracket(L.phi, a)
    ok = okw & okr & okt & okp
    w1, r1 = np.minimum(iw + 1, L.wavelength.size - 1), np.minimum(ir + 1, L.radius.size - 1)
    t1, p1 = np.minimum(it + 1, L.theta.size - 1), np.minimum(ip + 1, L.phi.size - 1)
    e = (...,) + (None,)

    def in_phi(w_, r_, t_):
        return blend(L.data[w_, r_, t_, ip], L.data[w_, r_, t_, p1], fp[e])

    def in_theta(w_, r_):
        return blend(in_phi(w_, r_, it), in_phi(w_, r_, t1), ft[e])

    def in_radius(w_):
        return blend(in_theta(w_, ir), in_theta(w_, r1), fr[e])

    j = blend(in_radius(iw), in_radius(w1), fw[e])
    j = np.where(mirrored[e], j * np.array([1, -1, -1, 1]), j)
    return np.where(ok[e], j, 0), ok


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


def choose(L: Library, design_nm: float, bins: int = 3600) -> np.ndarray:
    """THE CHOICE OF POSTS. For each of `bins` target phases psi, the post whose normal-incidence
    transmission at the design wavelength, scaled so its square is the power transmitted
    (t sqrt(n_exit / n_incident)), is nearest e^{i psi}; on a radius grid 20 times finer than the
    library's. Returns the radius per bin."""
    ni, ne = media(L, design_nm)
    rs = []
    for i in range(L.radius.size):
        last = i + 1 == L.radius.size
        sub = 1 if last else 20
        for k in range(sub):
            rs.append(L.radius[i] + (0.0 if last else (L.radius[i + 1] - L.radius[i]) * k / sub))
    rs = np.array(rs)
    j, ok = jones(L, design_nm, rs, 0.0, 0.0)
    if not ok.all():
        raise ValueError("the design wavelength is not in the library")
    ts = j[:, 0] * np.sqrt(ne / ni)
    target = np.exp(2j * np.pi * (np.arange(bins) + 0.5) / bins)
    return rs[np.argmin(np.abs(ts[None, :] - target[:, None]) ** 2, axis=1)]


def post_for(choice: np.ndarray, psi) -> np.ndarray:
    """The radius of the post for target phase psi (radians)."""
    bins = choice.size
    u = np.fmod(np.asarray(psi, dtype=float) / (2 * np.pi), 1.0)
    u = np.where(u < 0, u + 1, u)
    return choice[np.minimum(bins - 1, (u * bins).astype(int))]


def zone_average(L: Library, choice: np.ndarray) -> Library:
    """THE ZONE AVERAGE: the design order of a 2 pi zone of the chosen posts,
    c_1 = (1 / 2 pi) integral over psi of J(post(psi)) e^{-i psi}, at each of the library's
    wavelengths, thetas and phis. Returned as a library of one radius, 0, so jones() interpolates
    and folds it as it does the posts."""
    bins = choice.size
    undo = np.exp(-2j * np.pi * (np.arange(bins) + 0.5) / bins) / bins
    Z = Library(hexagonal=L.hexagonal, period=L.period, height=L.height, n_incident=L.n_incident,
                n_exit=L.n_exit, wavelength=L.wavelength, radius=np.array([0.0]), theta=L.theta,
                phi=L.phi)
    Z.data = np.zeros((L.wavelength.size, 1, L.theta.size, L.phi.size, 4), complex)
    for w in range(L.wavelength.size):
        for t in range(L.theta.size):
            for p in range(L.phi.size):
                j, _ = jones(L, L.wavelength[w], choice, L.theta[t], L.phi[p])
                Z.data[w, 0, t, p] = np.sum(j * undo[:, None], axis=0)
    return Z


def sampling(posts_per_zone) -> np.ndarray:
    """A zone of N posts keeps sinc(pi / N) of the design order's amplitude; fewer than one post per
    zone cannot make the order at all."""
    n = np.asarray(posts_per_zone, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.pi / n
        s = np.where(np.isinf(n), 1.0, np.sin(u) / u)
    return np.where(n > 1, s, 0.0)


# Libraries by file name, loaded once; choices and zone averages by library and design wavelength.
@lru_cache(maxsize=None)
def cached_library(path: str) -> Library:
    return load(path)


@lru_cache(maxsize=None)
def cached_choice(path: str, design_nm: float) -> np.ndarray:
    return choose(cached_library(path), design_nm)


@lru_cache(maxsize=None)
def cached_zones(path: str, design_nm: float) -> Library:
    return zone_average(cached_library(path), cached_choice(path, design_nm))
