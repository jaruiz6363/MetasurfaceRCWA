"""A metasurface surface for Optiland: a target phase realized by posts from an RCWA library
(docs/METASURFACE.md), on a plane.

Optiland's phase surface (PhaseInteractionModel) already deflects each ray by the phase gradient
(the generalized Snell's law) and adds the phase to its path. MetasurfaceInteractionModel keeps
that and replaces what follows it, the coating, by the design order's Jones matrix at the ray's
wavelength and angle of incidence:

- in a polarized trace (PolarizedRays) it multiplies the ray's 3 x 3 field transport by that
  matrix, built in Cartesian components from the library's s and p and the ray's directions;
- in an unpolarized trace it attenuates the ray by the power the matrix transmits, unpolarized.

THE FIELD'S SCALE. The library's matrices are field ratios, like Fresnel's t: the power they
transmit is |t|^2 n_exit cos(out) / (n_incident cos(in)). Optiland's polarized trace takes field
ratios too (its Fresnel coating applies the bare t_s and t_p and the intensity is |E|^2), so the
matrix goes in as it is, referred to the refracted zero order's direction as the zone average has
it (a supercell's, taken at the order's direction, is scaled to that). The unpolarized attenuation
is the power, with that factor.

THE LATTICE. Its x axis is the surface's local x, turned by `lattice_azimuth` (degrees) towards y.
The posts stand on the medium before the surface, as the library has them (its "incident"
medium), and the rays must cross towards +z; others are vignetted, as are rays steeper than the
library's largest theta or outside its wavelengths.

SEVERAL TARGETS. With `targets`, a list of wavelengths (and channels), the atoms are chosen for all
of them together (ms_library.choose_targets), and a ray at one of those wavelengths gets that
target's design order; rays at other wavelengths are vignetted. The phase must then be each
target's own: add_metasurface makes it scale as 1 / wavelength (WavelengthScaledPhase), so every
target focuses where the design wavelength does.

NumPy backend only.
"""

from __future__ import annotations

import os

import numpy as np
from optiland import backend as be
from optiland.interactions.phase_interaction_model import PhaseInteractionModel
from optiland.phase import RadialPhaseProfile
from optiland.phase.base import BasePhaseProfile
from optiland.rays import PolarizedRays

import ms_library as ms

MODES = ("sampled", "continuous", "local", "supercell")


def supercells_beside(library: str) -> str:
    """The supercell library beside a post library: lib.csv -> lib_supercells.csv."""
    root, ext = os.path.splitext(library)
    return root + "_supercells" + ext


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.sum(a * b, axis=-1, keepdims=True)


def _rotate(a: np.ndarray, b: np.ndarray, e: np.ndarray) -> np.ndarray:
    """The rotation taking unit vectors a to b, about a x b, applied to the complex vectors e."""
    axis = np.cross(a, b)
    s = np.linalg.norm(axis, axis=-1, keepdims=True)
    c = _dot(a, b)
    k = axis / np.where(s < 1e-15, 1.0, s)
    out = c * e + s * np.cross(k, e) + (1 - c) * _dot(k, e) * k   # Rodrigues; linear, so complex e
    return np.where(s < 1e-15, e, out)


class WavelengthScaledPhase(BasePhaseProfile):
    """A phase profile given at one wavelength and scaled as 1 / wavelength: the phase of a fixed
    optical path, phi(x, y, w) = profile(x, y) * reference_um / w, so it deflects every wavelength
    alike. What a metasurface corrected at several wavelengths gives each of them."""

    phase_type = "wavelength_scaled"

    def __init__(self, profile: BasePhaseProfile, reference_um: float):
        super().__init__()
        self.profile = profile
        self.reference_um = float(reference_um)

    def get_phase(self, x, y, wavelength=None):
        return self.profile.get_phase(x, y, wavelength) * (self.reference_um / wavelength)

    def get_gradient(self, x, y, wavelength=None):
        scale = self.reference_um / wavelength
        return tuple(g * scale for g in self.profile.get_gradient(x, y, wavelength))

    def get_paraxial_gradient(self, y, wavelength=None):
        return self.profile.get_paraxial_gradient(y, wavelength) * (self.reference_um / wavelength)

    def to_dict(self) -> dict:
        data = super().to_dict()
        data.update({"profile": self.profile.to_dict(), "reference_um": self.reference_um})
        return data

    @classmethod
    def from_dict(cls, data: dict) -> WavelengthScaledPhase:
        return cls(BasePhaseProfile.from_dict(data["profile"]), data["reference_um"])


def _parse_targets(targets) -> tuple:
    """Targets as ((wavelength_nm, channel), ...), from wavelengths in micrometers or
    (wavelength_um, channel) pairs."""
    out = []
    for t in targets:
        w, ch = (t, "y>y") if np.isscalar(t) else t
        out.append((round(float(w) * 1000, 6), ms.parse_channel(ch)[2]))
    return tuple(out)


class MetasurfaceInteractionModel(PhaseInteractionModel):
    """The design order of a metasurface of meta-atoms, for a phase profile on a plane.

    Args:
        library: The library (engine/tools/library, angle mode), of any meta-atom.
        design_um: The design wavelength in micrometers: the atoms realize the phase there.
        mode: How the design order's Jones matrix is found (docs/METASURFACE.md):
            "sampled"    the zone average of the posts, times sinc(pi / N) for the N posts a zone
                         holds where the ray lands;
            "continuous" the zone average alone, as if the posts were continuous;
            "local"      the one atom at the intercept, less the design phase: for a phase that
                         never wraps;
            "supercell"  the zone solved whole (engine/tools/supercell), from `supercells`:
                         round posts only.
        channel: The polarization the phase is meant for, in>out (ms_library.parse_channel):
            "y>y" for posts; "x+iy>x-iy" or "x-iy>x+iy" for fins giving a geometric phase.
        offset: Added to the design phase in choosing the atoms (radians).
        lattice_azimuth: The lattice's x axis from the surface's local x (degrees).
        supercells: The supercell library; by default the one beside `library`.
        targets: Several wavelengths to correct together, in micrometers, or (wavelength, channel)
            pairs; then `design_um` and `channel` are not used, and the mode is "sampled" or
            "continuous", with each target's zone average (ms_library.zone_average_targets).
        bins: With targets, the steps of each target phase in the choice (bins^K cells).
        min_feature: The smallest feature that can be made, in nm (0 for no limit): the choice
            uses only atoms whose narrowest solid part, opening and gap to a neighbor are at least
            this (ms_library.smallest_feature). Not with mode "supercell", whose zones were solved
            from posts chosen without a limit.
    """

    interaction_type = "metasurface"

    def __init__(self, parent_surface, phase_profile, is_reflective=False, library="", design_um=0.633,
                 mode="supercell", channel="y>y", offset=0.0, lattice_azimuth=0.0, supercells=None,
                 targets=None, bins=36, min_feature=0.0, **kwargs):
        if is_reflective:
            raise ValueError("a metasurface here transmits only")
        if mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}, got {mode!r}")
        if kwargs.get("coating") is not None or kwargs.get("bsdf") is not None:
            raise ValueError("the library's matrices include the surface's reflection: no coating or BSDF")
        self.library = os.path.abspath(library)
        self.design_um = float(design_um)
        self.mode = mode
        self.channel = ms.parse_channel(channel)[2]
        self.offset = float(offset)
        self.lattice_azimuth = float(lattice_azimuth)
        self.supercells = os.path.abspath(supercells or supercells_beside(library))
        self.targets = _parse_targets(targets) if targets else ()
        self.bins = int(bins)
        self.min_feature = float(min_feature)
        if self.min_feature > 0 and mode == "supercell":
            raise ValueError('min_feature needs the mode "sampled", "continuous" or "local": the supercells were '
                             'solved from posts chosen without a limit')
        lib = ms.cached_library(self.library)   # fail now, not mid-trace
        if self.targets:
            if mode not in ("sampled", "continuous"):
                raise ValueError('with several targets the mode is "sampled" or "continuous"')
            outside = [w for w, _ in self.targets if not lib.wavelength[0] <= w <= lib.wavelength[-1]]
            if outside:
                raise ValueError(f"targets outside the library's wavelengths: {outside} nm")
        if mode == "supercell":
            if lib.atom != "post":
                raise ValueError(f"supercells are of round posts only; this library is of {lib.atom}s")
            if not ms.cached_library(self.supercells).supercell:
                raise ValueError(f"not a supercell library: {self.supercells}")
        super().__init__(parent_surface, phase_profile, is_reflective, **kwargs)

    # PhaseInteractionModel.interact_real_rays deflects the rays, adds the phase to their path, and
    # then calls this, with the incident directions in L0, M0, N0 and the deflected in L, M, N.
    def _apply_coating_and_bsdf(self, rays, nx, ny, nz):
        to = be.to_numpy
        x, y, w_um = to(rays.x), to(rays.y), to(rays.w)
        din = np.stack([to(rays.L0), to(rays.M0), to(rays.N0)], axis=1)
        dout = np.stack([to(rays.L), to(rays.M), to(rays.N)], axis=1)
        n1 = np.broadcast_to(to(self.parent_surface.material_pre.n(rays.w)), x.shape)
        n2 = np.broadcast_to(to(self.parent_surface.material_post.n(rays.w)), x.shape)
        vs, vp, s, pin, T, ok = self._fields(x, y, w_um, din, dout, n1, n2)
        if isinstance(rays, PolarizedRays):
            transport = vs[:, :, None] * s[:, None, :] + vp[:, :, None] * pin[:, None, :]
            transport = transport + dout[:, :, None] * din[:, None, :]   # the field along k stays along k
            transport[~ok] = np.eye(3)
            rays.p = np.matmul(transport, to(rays.p))   # not be.array, which makes it real
        elif hasattr(rays, "attenuate"):
            rays.attenuate(be.array(T))
        else:   # Optiland 0.6.2
            rays.i = rays.i * be.array(T)
        rays.clip(be.array(~ok))
        return rays

    def _fields(self, x, y, w_um, din, dout, n1, n2):
        """For each ray, the fields leaving for unit s in (vs) and p in (vp), the incident s and p,
        the unpolarized power transmitted, and whether the ray passes."""
        lib = ms.cached_library(self.library)
        w = w_um * 1000.0
        n = x.size
        a = np.radians(self.lattice_azimuth)
        xs, ys, zs = np.array([np.cos(a), np.sin(a), 0.0]), np.array([-np.sin(a), np.cos(a), 0.0]), np.array([0.0, 0.0, 1.0])

        cin = din[:, 2]
        ok = cin > 0
        # The refracted zero order: the library's matrices leave along it.
        mu = (n1 / n2)[:, None]
        tang = din - cin[:, None] * zs
        rad = 1 - (mu[:, 0] ** 2) * np.sum(tang**2, axis=1)
        ok &= rad > 0
        drefr = _unit(mu * tang + np.sqrt(np.maximum(rad, 0))[:, None] * zs)
        sin_i = np.linalg.norm(tang, axis=1)
        theta = np.degrees(np.arctan2(sin_i, cin))
        oblique = sin_i > 1e-12
        azimuth = np.where(oblique, np.degrees(np.arctan2(tang @ ys, tang @ xs)), 0.0)
        s = np.cross(zs, din)   # the engine's s, z x k; the lattice's y along the normal
        s = np.where(oblique[:, None], s / np.where(oblique, sin_i, 1.0)[:, None], ys)
        pin, pout = np.cross(din, s), np.cross(drefr, s)
        ni, ne = ms.media(lib, w)
        cout = np.abs(drefr[:, 2])

        def from_lattice(J):   # a Jones matrix in the zero order's s and p
            return (_rotate(drefr, dout, J[:, 0:1] * s + J[:, 2:3] * pout),
                    _rotate(drefr, dout, J[:, 1:2] * s + J[:, 3:4] * pout))

        vs = np.zeros((n, 3), complex)
        vp = np.zeros((n, 3), complex)
        if self.mode == "local":
            phase = be.to_numpy(self.phase_profile.get_phase(be.array(x), be.array(y), be.array(w_um)))
            choice = ms.cached_choice(self.library, self.design_um * 1000, self.channel, self.min_feature)
            J, good = ms.jones(lib, w, ms.atom_for(choice, phase + self.offset), theta, azimuth)
            ok &= good
            vs, vp = from_lattice(J * np.exp(-1j * (phase + self.offset))[:, None])
        else:
            g = np.stack([be.to_numpy(c) for c in self.phase_profile.get_gradient(be.array(x), be.array(y), be.array(w_um))], axis=1)
            g = g - (g @ zs)[:, None] * zs
            gn = np.linalg.norm(g, axis=1)
            period = lib.period * 1e-6   # nm to mm
            with np.errstate(divide="ignore"):
                N = np.where(gn > 0, 2 * np.pi / np.where(gn > 0, gn, 1) / period, np.inf)
                u = 1 / N
            sc = None
            use_sc = np.zeros(n, bool)
            if self.mode == "supercell":
                sc = ms.cached_library(self.supercells)
                use_sc = gn > 0
            umin = sc.radius[0] if sc is not None else 0.0
            # The zone average: "sampled" and "continuous", and "supercell" beyond its widest zone.
            zone = ~use_sc | (u < umin)
            if zone.any():
                J, good = self._zone_jones(w, theta, azimuth)
                ok &= good | ~zone
                if self.mode == "sampled":
                    J = J * np.where(gn > 0, ms.sampling(N), 1.0)[:, None]
                vs, vp = from_lattice(J)
            if use_sc.any():
                # The zone solved whole, in the basis fixed to the grating (ms_library.Library).
                umax = sc.radius[-1]
                gx = g / np.where(gn > 0, gn, 1)[:, None]
                gy = np.cross(zs, gx)
                az = np.where(oblique, np.degrees(np.arctan2(np.sum(tang * gy, 1), np.sum(tang * gx, 1))), 0.0)
                C, good = ms.jones(sc, w, np.clip(u, umin, umax), theta, az)
                ok &= good | ~use_sc
                C = C * np.where(u > umax, ms.sampling(N) / ms.sampling(1 / umax), 1.0)[:, None]
                e1 = _unit(gy - _dot(gy, din) * din)
                e2 = np.cross(din, e1)
                f1 = _unit(gy - _dot(gy, dout) * dout)
                f2 = np.cross(dout, f1)
                flux = np.sqrt(np.abs(dout[:, 2]) / cout)[:, None]   # its power leaves along dout
                g1 = flux * (C[:, 0:1] * f1 + C[:, 2:3] * f2)
                g2 = flux * (C[:, 1:2] * f1 + C[:, 3:4] * f2)
                cs = _dot(s, e1) * g1 + _dot(s, e2) * g2
                cp = _dot(pin, e1) * g1 + _dot(pin, e2) * g2
                mix = np.where(u >= umin, 1.0, u / umin)[:, None]
                vs = np.where(use_sc[:, None], (1 - mix) * vs + mix * cs, vs)
                vp = np.where(use_sc[:, None], (1 - mix) * vp + mix * cp, vp)
        vs = np.where(ok[:, None], np.nan_to_num(vs), 0)
        vp = np.where(ok[:, None], np.nan_to_num(vp), 0)
        T = 0.5 * (np.sum(np.abs(vs) ** 2, 1) + np.sum(np.abs(vp) ** 2, 1)) * ne * cout / (ni * cin)
        return vs, vp, s, pin, np.where(ok, T, 0.0), ok

    def _zone_jones(self, w, theta, azimuth):
        """The zone average's Jones matrix for each ray: the design wavelength's, or with several
        targets, that of the target at the ray's wavelength (at none: not ok)."""
        if not self.targets:
            Z = ms.cached_zones(self.library, self.design_um * 1000, self.channel, self.min_feature)
            return ms.jones(Z, w, 0.0, theta, azimuth)
        J = np.zeros((w.size, 4), complex)
        good = np.zeros(w.size, bool)
        for k, (wk, _) in enumerate(self.targets):
            at = np.abs(w - wk) < 1e-3
            if at.any():
                Z = ms.cached_targets_zones(self.library, self.targets, self.bins, k + 1, self.min_feature)
                J[at], good[at] = ms.jones(Z, w[at], 0.0, theta[at], azimuth[at])
        return J, good

    def to_dict(self) -> dict:
        data = super().to_dict()
        data.update({"targets": [list(t) for t in self.targets], "bins": self.bins, "min_feature": self.min_feature})
        data.update({"library": self.library, "design_um": self.design_um, "mode": self.mode,
                     "channel": self.channel, "offset": self.offset, "lattice_azimuth": self.lattice_azimuth,
                     "supercells": self.supercells})
        return data


def add_metasurface(optic, library: str, design_um: float, coefficients, norm_radius: float,
                    mode: str = "supercell", channel: str = "y>y", offset: float = 0.0,
                    lattice_azimuth: float = 0.0, supercells: str | None = None, targets=None,
                    bins: int = 36, min_feature: float = 0.0, **surface):
    """Adds a plane metasurface to `optic` (keywords as Optic.surfaces.add: index, thickness,
    material, is_stop, ...). Its design phase is phi = sum A_i rho^(2i) radians, rho = r /
    norm_radius, coefficients = [A_1, A_2, ...]: a diffractive surface's usual form, diffraction
    order 1 (negative A_1 focuses). With `targets` (MetasurfaceInteractionModel), phi is the phase
    at design_um, scaled as 1 / wavelength for each target. Returns the surface."""
    radial = [a / norm_radius ** (2 * (i + 1)) for i, a in enumerate(coefficients)]
    profile = RadialPhaseProfile(coefficients=radial)
    if targets:
        profile = WavelengthScaledPhase(profile, design_um)
    optic.surfaces.add(phase_profile=profile, **surface)
    index = surface.get("index", len(optic.surfaces) - 1)
    target = optic.surfaces[index]
    target.interaction_model = MetasurfaceInteractionModel(
        target, target.interaction_model.phase_profile, False, library=library, design_um=design_um,
        mode=mode, channel=channel, offset=offset, lattice_azimuth=lattice_azimuth, supercells=supercells,
        targets=targets, bins=bins, min_feature=min_feature)
    target.interaction_model.parent_surface = target
    return target
