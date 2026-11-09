"""The RCWA engine's shared library from Python, through ctypes: no compiler and no package beyond
the standard library. A thin wrapper over engine/include/rcwa/rcwa_c.h, then four examples:

  - a quarter-wave MgF2 layer on glass, against its closed form;
  - a binary grating's diffraction orders;
  - TiO2 posts: the zero order's transmission and phase against post radius;
  - TiO2 fins turned by an angle: the geometric phase, twice the angle.

    python rcwa_ctypes.py [path to rcwa_c.dll, librcwa_c.dylib or librcwa_c.so]

Without a path it looks in engine/build (engine/build/Release on Windows).
"""

from __future__ import annotations

import cmath
import ctypes
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.normpath(os.path.join(HERE, "..", "..", "engine", "build"))


def _find_library() -> str:
    names = {"win32": ["rcwa_c.dll"], "darwin": ["librcwa_c.dylib"]}.get(sys.platform, ["librcwa_c.so"])
    for folder in (os.path.join(BUILD, "Release"), BUILD):
        for name in names:
            path = os.path.join(folder, name)
            if os.path.exists(path):
                return path
    raise FileNotFoundError(f"no {names[0]} in {BUILD}: build the engine first, or give its path")


class Incidence(ctypes.Structure):
    _fields_ = [("wavelength", ctypes.c_double), ("theta_deg", ctypes.c_double), ("phi_deg", ctypes.c_double),
                ("te_re", ctypes.c_double), ("te_im", ctypes.c_double),
                ("tm_re", ctypes.c_double), ("tm_im", ctypes.c_double)]


class Options(ctypes.Structure):
    _fields_ = [("max_order", ctypes.c_int), ("max_order_y", ctypes.c_int), ("laurent_only", ctypes.c_int),
                ("symmetry", ctypes.c_int), ("absorption", ctypes.c_int), ("force_eigen", ctypes.c_int),
                ("orders", ctypes.POINTER(ctypes.c_int)), ("n_orders", ctypes.c_int)]


class Order(ctypes.Structure):
    _fields_ = [("m", ctypes.c_int), ("n", ctypes.c_int), ("R", ctypes.c_double), ("T", ctypes.c_double),
                ("rs_re", ctypes.c_double), ("rs_im", ctypes.c_double),
                ("rp_re", ctypes.c_double), ("rp_im", ctypes.c_double),
                ("ts_re", ctypes.c_double), ("ts_im", ctypes.c_double),
                ("tp_re", ctypes.c_double), ("tp_im", ctypes.c_double)]

    @property
    def ts(self) -> complex:
        return complex(self.ts_re, self.ts_im)

    @property
    def tp(self) -> complex:
        return complex(self.tp_re, self.tp_im)

    @property
    def rs(self) -> complex:
        return complex(self.rs_re, self.rs_im)

    @property
    def rp(self) -> complex:
        return complex(self.rp_re, self.rp_im)


class Engine:
    """The shared library, with Python signatures."""

    def __init__(self, path: str | None = None):
        lib = self.lib = ctypes.CDLL(path or _find_library())
        d, i, p = ctypes.c_double, ctypes.c_int, ctypes.c_void_p
        sig = {
            "rcwa_version": (i, []),
            "rcwa_last_error": (ctypes.c_char_p, []),
            "rcwa_stack_new": (p, [d, d, d, d, d, d]),
            "rcwa_stack_free": (None, [p]),
            "rcwa_stack_add_layer": (i, [p, d, d, d]),
            "rcwa_layer_add_segment": (i, [p, i, d, d, d, d]),
            "rcwa_layer_add_rectangle": (i, [p, i, d, d, d, d, d, d]),
            "rcwa_layer_add_rotated_rectangle": (i, [p, i, d, d, d, d, d, d, d]),
            "rcwa_layer_add_circle": (i, [p, i, d, d, d, d, d]),
            "rcwa_layer_add_ellipse": (i, [p, i, d, d, d, d, d, d, d]),
            "rcwa_layer_add_polygon": (i, [p, i, ctypes.POINTER(d), i, d, d]),
            "rcwa_options_default": (None, [ctypes.POINTER(Options)]),
            "rcwa_solve": (p, [p, ctypes.POINTER(Incidence), ctypes.POINTER(Options)]),
            "rcwa_result_free": (None, [p]),
            "rcwa_result_R": (d, [p]),
            "rcwa_result_T": (d, [p]),
            "rcwa_result_order_count": (i, [p]),
            "rcwa_result_order": (i, [p, i, ctypes.POINTER(Order)]),
            "rcwa_result_find_order": (i, [p, i, i, ctypes.POINTER(Order)]),
        }
        for name, (res, args) in sig.items():
            f = getattr(lib, name)
            f.restype, f.argtypes = res, args

    def error(self) -> str:
        return self.lib.rcwa_last_error().decode()


class Stack:
    """A stack of layers; permittivities as complex numbers, eps = (n + ik)^2."""

    def __init__(self, engine: Engine, period_x: float, period_y: float, eps_incident: complex, eps_exit: complex):
        self.e = engine
        e1, e2 = complex(eps_incident), complex(eps_exit)
        self.h = engine.lib.rcwa_stack_new(period_x, period_y, e1.real, e1.imag, e2.real, e2.imag)
        if not self.h:
            raise ValueError(engine.error())

    def __del__(self):
        if getattr(self, "h", None):
            self.e.lib.rcwa_stack_free(self.h)

    def _ok(self, code: int) -> int:
        if code < 0:
            raise ValueError(self.e.error())
        return code

    def layer(self, thickness: float, eps: complex = 1.0) -> int:
        eps = complex(eps)
        return self._ok(self.e.lib.rcwa_stack_add_layer(self.h, thickness, eps.real, eps.imag))

    def segment(self, layer: int, x0: float, x1: float, eps: complex) -> None:
        eps = complex(eps)
        self._ok(self.e.lib.rcwa_layer_add_segment(self.h, layer, x0, x1, eps.real, eps.imag))

    def rectangle(self, layer: int, cx: float, cy: float, wx: float, wy: float, eps: complex,
                  angle: float = 0.0) -> None:
        """Full widths wx, wy; the wx side turned by angle (degrees) from x."""
        eps = complex(eps)
        self._ok(self.e.lib.rcwa_layer_add_rotated_rectangle(self.h, layer, cx, cy, wx, wy, angle, eps.real, eps.imag))

    def circle(self, layer: int, cx: float, cy: float, r: float, eps: complex) -> None:
        eps = complex(eps)
        self._ok(self.e.lib.rcwa_layer_add_circle(self.h, layer, cx, cy, r, eps.real, eps.imag))

    def ellipse(self, layer: int, cx: float, cy: float, rx: float, ry: float, eps: complex, angle: float = 0.0) -> None:
        """Semi-axes rx, ry; the rx axis turned by angle (degrees) from x."""
        eps = complex(eps)
        self._ok(self.e.lib.rcwa_layer_add_ellipse(self.h, layer, cx, cy, rx, ry, angle, eps.real, eps.imag))

    def polygon(self, layer: int, corners: list[tuple[float, float]], eps: complex) -> None:
        """Corners (x, y) in order around the polygon, either way."""
        eps = complex(eps)
        xy = (ctypes.c_double * (2 * len(corners)))(*[c for p in corners for c in p])
        self._ok(self.e.lib.rcwa_layer_add_polygon(self.h, layer, xy, len(corners), eps.real, eps.imag))

    def solve(self, wavelength: float, theta: float = 0.0, phi: float = 0.0, te: complex = 1.0, tm: complex = 0.0,
              max_order: int = 0, **options) -> tuple[float, float, list[Order]]:
        """R, T and the orders kept."""
        te, tm = complex(te), complex(tm)
        inc = Incidence(wavelength, theta, phi, te.real, te.imag, tm.real, tm.imag)
        opt = Options()
        self.e.lib.rcwa_options_default(ctypes.byref(opt))
        opt.max_order = max_order
        for k, v in options.items():
            setattr(opt, k, int(v))
        r = self.e.lib.rcwa_solve(self.h, ctypes.byref(inc), ctypes.byref(opt))
        if not r:
            raise ValueError(self.e.error())
        try:
            orders = []
            for k in range(self.e.lib.rcwa_result_order_count(r)):
                o = Order()
                self.e.lib.rcwa_result_order(r, k, ctypes.byref(o))
                orders.append(o)
            return self.e.lib.rcwa_result_R(r), self.e.lib.rcwa_result_T(r), orders
        finally:
            self.e.lib.rcwa_result_free(r)


def main() -> None:
    engine = Engine(sys.argv[1] if len(sys.argv) > 1 else None)
    print(f"rcwa_c interface version {engine.lib.rcwa_version()}")

    # A quarter wave of MgF2 (n 1.38) on glass (n 1.52) at 550 nm, normal incidence:
    # R = ((n0 ns - n1^2) / (n0 ns + n1^2))^2.
    s = Stack(engine, 1.0, 0.0, 1.0, 1.52 ** 2)
    s.layer(550 / (4 * 1.38), 1.38 ** 2)
    R, T, _ = s.solve(550)
    exact = ((1.52 - 1.38 ** 2) / (1.52 + 1.38 ** 2)) ** 2
    print(f"\nQuarter-wave MgF2 on glass: R = {R:.10f}, closed form {exact:.10f}, R + T = {R + T:.12f}")

    # A binary grating: silicon nitride lines (n 2.0), 1 um period, 60% fill, 400 nm tall, on glass,
    # at 633 nm and 10 degrees, TE.
    g = Stack(engine, 1000, 0.0, 1.0, 1.46 ** 2)
    line = g.layer(400, 1.0)
    g.segment(line, 0.0, 0.6, 2.0 ** 2)
    R, T, orders = g.solve(633, theta=10, max_order=15)
    print(f"\nBinary grating, 633 nm, 10 deg, TE: R = {R:.4f}, T = {T:.4f}")
    print("  order    R        T")
    for o in orders:
        if o.R > 1e-4 or o.T > 1e-4:
            print(f"  {o.m:+3d}  {o.R:7.4f}  {o.T:7.4f}")

    # TiO2 posts (n 2.4), 700 nm tall, in a 300 nm square lattice on fused silica, light from the
    # glass at 633 nm: the zero order's transmitted power and the phase of its field by radius (a
    # metalens library). The field ratio itself, t_s, is not the power: leaving glass for air,
    # T00 = |t_s|^2 / 1.46.
    print("\nTiO2 posts, 633 nm, from the glass: zero order by radius")
    print("  radius   T00     phase (deg)")
    for r in range(30, 141, 10):
        p = Stack(engine, 300, 300, 1.46 ** 2, 1.0)
        layer = p.layer(700, 1.0)
        p.circle(layer, 150, 150, r, 2.4 ** 2)
        _, _, orders = p.solve(633, max_order=5)
        o = next(o for o in orders if o.m == 0 and o.n == 0)
        print(f"  {r:4d}    {o.T:6.3f}   {math.degrees(cmath.phase(o.ts)):8.1f}")

    # A geometric-phase (Pancharatnam-Berry) metasurface: TiO2 fins 260 by 80 nm, 600 nm tall, in a
    # 400 nm lattice on glass, turned by alpha. Left circular light in, from the glass; the zero
    # order's right circular part picks up a phase of 2 alpha, the fin's turn doubled. At normal
    # incidence the engine's s is y and its p is -x, for the incident and the transmitted wave.
    print("\nTiO2 fins turned by alpha, left circular in: the right circular part of the zero order")
    print("  alpha   power   phase (deg)   phase - 2 alpha")
    first = None
    for alpha in range(0, 181, 30):
        f = Stack(engine, 400, 400, 1.46 ** 2, 1.0)
        layer = f.layer(600, 1.0)
        f.rectangle(layer, 200, 200, 260, 80, 2.4 ** 2, angle=alpha)
        _, _, orders = f.solve(633, te=1j / math.sqrt(2), tm=-1 / math.sqrt(2), max_order=5)  # (x + iy) / sqrt 2
        o = next(o for o in orders if o.m == 0 and o.n == 0)
        ex, ey = -o.tp, o.ts
        right = (ex + 1j * ey) / math.sqrt(2)
        phase = math.degrees(cmath.phase(right))
        first = phase if first is None else first
        excess = (phase - first - 2 * alpha + 180) % 360 - 180
        print(f"  {alpha:4d}    {abs(right) ** 2 / 1.46:6.3f}   {phase:8.1f}      {excess:+6.1f}")


if __name__ == "__main__":
    main()
