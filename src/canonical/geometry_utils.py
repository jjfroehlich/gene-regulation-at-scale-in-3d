"""Shared pure-Python 3D geometry, polyline, PCA covariance, and mmCIF atom-site utilities.

Used by canonical procedural geometry, surface asset alignment, animation, and 3D-print modules.
Works identically with pure-Python ``Vec``, 3-tuples, and Blender ``mathutils.Vector``.
"""

from __future__ import annotations

import math
import shlex
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

WATER_COMPS = {"HOH", "WAT", "DOD"}


@dataclass(frozen=True)
class Vec:
    x: float
    y: float
    z: float

    def __add__(self, other: "Vec") -> "Vec":
        return Vec(self.x + other.x, self.y + other.y, self.z + other.z)

    def __sub__(self, other: "Vec") -> "Vec":
        return Vec(self.x - other.x, self.y - other.y, self.z - other.z)

    def __mul__(self, scalar: float) -> "Vec":
        return Vec(self.x * scalar, self.y * scalar, self.z * scalar)

    def __rmul__(self, scalar: float) -> "Vec":
        return self * scalar

    def __neg__(self) -> "Vec":
        return Vec(-self.x, -self.y, -self.z)

    def dot(self, other: "Vec") -> float:
        return self.x * other.x + self.y * other.y + self.z * other.z

    def cross(self, other: "Vec") -> "Vec":
        return Vec(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )

    @property
    def length(self) -> float:
        return math.sqrt(self.x * self.x + self.y * self.y + self.z * self.z)

    def normalized(self) -> "Vec":
        length = self.length
        if length < 1e-12:
            return Vec(1.0, 0.0, 0.0)
        return self * (1.0 / length)

    def lerp(self, other: "Vec", t: float) -> "Vec":
        return self + (other - self) * t

    def to_tuple(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)

    def __iter__(self):
        yield self.x
        yield self.y
        yield self.z


def _to_vec(point) -> Vec:
    if isinstance(point, Vec):
        return point
    return Vec(float(point[0]), float(point[1]), float(point[2]))


class SampledPath:
    """Arc-length parameterized 3D polyline supporting Vec or Blender Vector inputs."""

    def __init__(self, points: Sequence, vector_cls=Vec):
        self._vector_cls = vector_cls
        self.points = [
            p if isinstance(p, vector_cls) else (vector_cls((p[0], p[1], p[2])) if vector_cls is not Vec else _to_vec(p))
            for p in points
        ]
        self.cumulative = [0.0]
        for i in range(1, len(self.points)):
            self.cumulative.append(self.cumulative[-1] + (self.points[i] - self.points[i - 1]).length)
        self.length = self.cumulative[-1] if self.cumulative else 0.0

    def _make(self, x: float, y: float, z: float):
        if self._vector_cls is Vec:
            return Vec(x, y, z)
        return self._vector_cls((x, y, z))

    def point_at_length(self, distance: float):
        if not self.points:
            return self._make(0.0, 0.0, 0.0)
        distance = min(max(distance, 0.0), self.length)
        for i in range(1, len(self.cumulative)):
            if self.cumulative[i] >= distance:
                start = self.points[i - 1]
                end = self.points[i]
                span = self.cumulative[i] - self.cumulative[i - 1]
                t = 0.0 if span == 0 else (distance - self.cumulative[i - 1]) / span
                return start.lerp(end, t)
        return self.points[-1]

    def tangent_at_length(self, distance: float):
        if len(self.points) < 2:
            return self._make(1.0, 0.0, 0.0)
        distance = min(max(distance, 0.0), self.length)
        for i in range(1, len(self.cumulative)):
            if self.cumulative[i] >= distance:
                tangent = self.points[i] - self.points[i - 1]
                return tangent.normalized() if tangent.length else self._make(1.0, 0.0, 0.0)
        tangent = self.points[-1] - self.points[-2]
        return tangent.normalized() if tangent.length else self._make(1.0, 0.0, 0.0)

    def closest_to_xy(self, location: Sequence[float]):
        target_x, target_y = float(location[0]), float(location[1])
        best_i = 0
        best_distance = float("inf")
        for i, point in enumerate(self.points):
            distance = math.hypot(point.x - target_x, point.y - target_y)
            if distance < best_distance:
                best_i = i
                best_distance = distance
        length = self.cumulative[best_i]
        return self.points[best_i], self.tangent_at_length(length), length

    def closest_to_x(self, x: float):
        best_i = min(range(len(self.points)), key=lambda i: abs(self.points[i].x - x))
        length = self.cumulative[best_i]
        return self.points[best_i], self.tangent_at_length(length), length


def polyline_length(points: Sequence) -> float:
    vectors = [_to_vec(point) for point in points]
    return sum((vectors[i] - vectors[i - 1]).length for i in range(1, len(vectors)))


def bounds(points: Sequence) -> dict:
    vectors = [_to_vec(point) for point in points]
    min_x = min(point.x for point in vectors)
    min_y = min(point.y for point in vectors)
    min_z = min(point.z for point in vectors)
    max_x = max(point.x for point in vectors)
    max_y = max(point.y for point in vectors)
    max_z = max(point.z for point in vectors)
    return {
        "min_mm": [min_x, min_y, min_z],
        "max_mm": [max_x, max_y, max_z],
        "bbox_mm": [max_x - min_x, max_y - min_y, max_z - min_z],
    }


def catmull_rom(
    control_points: Sequence[tuple[float, float, float]],
    samples_per_segment: int = 24,
) -> list[tuple[float, float, float]]:
    points = [_to_vec(point) for point in control_points]
    if len(points) < 2:
        return [tuple(p) for p in control_points]
    result: list[tuple[float, float, float]] = []
    for i in range(len(points) - 1):
        p0 = points[max(0, i - 1)]
        p1 = points[i]
        p2 = points[i + 1]
        p3 = points[min(len(points) - 1, i + 2)]
        for j in range(samples_per_segment):
            t = j / samples_per_segment
            t2 = t * t
            t3 = t2 * t
            value = (
                (p1 * 2.0)
                + (p2 - p0) * t
                + (p0 * 2.0 - p1 * 5.0 + p2 * 4.0 - p3) * t2
                + (-p0 + p1 * 3.0 - p2 * 3.0 + p3) * t3
            ) * 0.5
            result.append(value.to_tuple())
    result.append(points[-1].to_tuple())
    return result


def path_frame(tangent) -> tuple:
    """Return an orthonormal (normal, binormal) frame for any Vec or Blender Vector tangent."""
    cls = type(tangent)
    t_norm = tangent.normalized() if tangent.length else (Vec(1.0, 0.0, 0.0) if cls is Vec else cls((1.0, 0.0, 0.0)))
    up = Vec(0.0, 0.0, 1.0) if cls is Vec else cls((0.0, 0.0, 1.0))
    normal = up.cross(t_norm)
    if normal.length < 1e-6:
        up = Vec(0.0, 1.0, 0.0) if cls is Vec else cls((0.0, 1.0, 0.0))
        normal = up.cross(t_norm)
    normal = normal.normalized()
    binormal = t_norm.cross(normal).normalized()
    return normal, binormal


def mean_vec(points: Sequence[Vec]) -> Vec:
    total = Vec(0.0, 0.0, 0.0)
    for point in points:
        total += _to_vec(point)
    return total * (1.0 / max(1, len(points)))


def bbox_center(points: Sequence) -> Vec:
    vectors = [_to_vec(p) for p in points]
    return Vec(
        (min(p.x for p in vectors) + max(p.x for p in vectors)) * 0.5,
        (min(p.y for p in vectors) + max(p.y for p in vectors)) * 0.5,
        (min(p.z for p in vectors) + max(p.z for p in vectors)) * 0.5,
    )


def covariance_axes(points: Sequence, vector_cls=None) -> list[tuple[float, object]]:
    """Compute sorted PCA covariance principal axes (largest variance first) via Jacobi iteration."""
    if not points:
        cls = vector_cls or Vec
        make = (lambda x, y, z: Vec(x, y, z)) if cls is Vec else (lambda x, y, z: cls((x, y, z)))
        return [(0.0, make(1.0, 0.0, 0.0)), (0.0, make(0.0, 1.0, 0.0)), (0.0, make(0.0, 0.0, 1.0))]

    cls = vector_cls or type(points[0])
    vecs = [_to_vec(p) for p in points]
    center = mean_vec(vecs)
    cov = [[0.0, 0.0, 0.0] for _ in range(3)]
    for point in vecs:
        delta = point - center
        vals = (delta.x, delta.y, delta.z)
        for i in range(3):
            for j in range(3):
                cov[i][j] += vals[i] * vals[j]
    inv_n = 1.0 / len(vecs)
    for i in range(3):
        for j in range(3):
            cov[i][j] *= inv_n

    eigenvectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    for _ in range(40):
        p, q = 0, 1
        max_offdiag = abs(cov[0][1])
        for i, j in ((0, 2), (1, 2)):
            if abs(cov[i][j]) > max_offdiag:
                p, q = i, j
                max_offdiag = abs(cov[i][j])
        if max_offdiag < 1e-10:
            break
        app, aqq, apq = cov[p][p], cov[q][q], cov[p][q]
        angle = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c, s = math.cos(angle), math.sin(angle)
        for k in range(3):
            if k in {p, q}:
                continue
            akp, akq = cov[k][p], cov[k][q]
            cov[k][p] = cov[p][k] = c * akp - s * akq
            cov[k][q] = cov[q][k] = s * akp + c * akq
        cov[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        cov[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        cov[p][q] = cov[q][p] = 0.0
        for k in range(3):
            vip, viq = eigenvectors[k][p], eigenvectors[k][q]
            eigenvectors[k][p] = c * vip - s * viq
            eigenvectors[k][q] = s * vip + c * viq

    make = (lambda x, y, z: Vec(x, y, z)) if cls is Vec else (lambda x, y, z: cls((x, y, z)))
    axes = []
    for i in range(3):
        axis = make(eigenvectors[0][i], eigenvectors[1][i], eigenvectors[2][i]).normalized()
        axes.append((cov[i][i], axis))
    return sorted(axes, key=lambda item: item[0], reverse=True)


def parse_atom_site(path: Path) -> list[dict]:
    """Parse non-water model-1 atomic coordinates from an mmCIF ``_atom_site`` loop."""
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms: list[dict] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() != "loop_":
            i += 1
            continue
        i += 1
        cols: list[str] = []
        while i < len(lines) and lines[i].strip().startswith("_"):
            cols.append(lines[i].strip())
            i += 1
        if not cols or not cols[0].startswith("_atom_site."):
            while i < len(lines) and lines[i].strip() not in {"#", "loop_"}:
                i += 1
            continue
        index = {col: n for n, col in enumerate(cols)}
        if not all(c in index for c in ("_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z")):
            continue

        def _val(parts: list[str], *names: str) -> str:
            for name in names:
                n = index.get(name)
                if n is not None and n < len(parts):
                    return parts[n].strip("'\"")
            return ""

        while i < len(lines):
            raw = lines[i].strip()
            if not raw:
                i += 1
                continue
            if raw == "#" or raw == "loop_" or raw.startswith("_"):
                break
            parts = raw.split()
            if len(parts) != len(cols):
                parts = shlex.split(raw)
            if len(parts) >= len(cols):
                comp = _val(parts, "_atom_site.auth_comp_id", "_atom_site.label_comp_id").upper()
                model = _val(parts, "_atom_site.pdbx_PDB_model_num")
                alt = _val(parts, "_atom_site.label_alt_id")
                if comp not in WATER_COMPS and (not model or model in {"1", ".", "?"}) and alt in {"", ".", "?", "A", "1"}:
                    try:
                        atoms.append(
                            {
                                "group": _val(parts, "_atom_site.group_PDB"),
                                "element": _val(parts, "_atom_site.type_symbol").upper(),
                                "atom": _val(parts, "_atom_site.auth_atom_id", "_atom_site.label_atom_id"),
                                "comp": comp,
                                "chain": _val(parts, "_atom_site.auth_asym_id", "_atom_site.label_asym_id"),
                                "seq": _val(parts, "_atom_site.auth_seq_id", "_atom_site.label_seq_id"),
                                "x": float(_val(parts, "_atom_site.Cartn_x")),
                                "y": float(_val(parts, "_atom_site.Cartn_y")),
                                "z": float(_val(parts, "_atom_site.Cartn_z")),
                            }
                        )
                    except ValueError:
                        pass
            i += 1
    return atoms
