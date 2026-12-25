"""Datasheet load-pull tables and source-via inductance for the matching tool (spec §18.1-18.2, M22, D38).

Table text, one row per line (';' or tab or 2+ spaces between columns, '#' comments):

    [power]                                   optional goal headers: [power], [efficiency]
    f ; Zs ; Zl [; P ; G ; eff]               f in MHz unless a unit is given; P in W, G in dB, eff in %
    1840 ; 1.6 - j5.8 ; 3.0 - j1.2 ; 44 ; 19.6 ; 62.6

Zs and Zl are the impedances the board presents to the gate and the drain (looking out of the device),
the convention of LDMOS / GaN datasheets.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np

from ..units import Kind, to_si

MU0 = 4e-7 * math.pi
GOALS = ("power", "efficiency")
GAP_WARN = 1.25                 # f ratio of neighbouring rows above which interpolation is only a guess


class LoadPullError(ValueError):
    pass


def parse_z(text: str) -> complex:
    """'1.6 - j5.8', '1.6-5.8j', '3', 'j2' (any dash character)."""
    if re.search(r"[\d.j]\s+[\d.j]", text.strip().lower()):         # "3 5" must not become 35
        raise LoadPullError(f"cannot read impedance '{text.strip()}' (use e.g. 1.6-j5.8)")
    t = re.sub(r"\s+|ohm|Ω", "", text.strip().lower().translate({0x2212: "-", 0x2013: "-", 0x2014: "-"}))
    t = t.replace(",", ".").replace("i", "j")
    m = re.fullmatch(r"([+-]?\d*\.?\d+(?:e[+-]?\d+)?)?(?:([+-]?)(?:j(\d*\.?\d*)|(\d*\.?\d+)j))?", t)
    if not t or not m or (m.group(1) and m.group(2) == "" and (m.group(3) is not None or m.group(4) is not None)):
        raise LoadPullError(f"cannot read impedance '{text.strip()}' (use e.g. 1.6-j5.8)")
    x = m.group(3) if m.group(3) is not None else m.group(4)
    im = 0.0 if x is None else (float(x) if x else 1.0) * (-1 if m.group(2) == "-" else 1)
    return complex(float(m.group(1) or 0.0), im)


@dataclass
class Row:
    f: float
    zs: complex
    zl: complex
    p: float | None = None          # W
    g: float | None = None          # dB
    eff: float | None = None        # %


@dataclass
class Table:
    rows: dict[str, list[Row]] = field(default_factory=dict)       # goal -> rows sorted by f

    @property
    def goals(self) -> list[str]:
        return [g for g in GOALS if self.rows.get(g)]

    def first(self) -> list[Row]:
        return self.rows[self.goals[0]]


COLUMNS = ("f [MHz]", "Zs [Ω]", "Zl [Ω]", "P [W]", "Gain [dB]", "Eff. [%]")      # the first three are required


def _number(text: str) -> float | None:
    t = text.strip()
    return None if t in ("", "-") else float(t.replace(",", "."))


def cell_error(col: int, text: str) -> str:
    """Why a cell cannot be read ('' = fine; empty cells are judged with their row)."""
    if not text.strip():
        return ""
    try:
        if col == 0:
            if float(to_si(text.strip(), Kind.FREQ)) <= 0:
                return "the frequency must be positive"
        elif col <= 2:
            if parse_z(text).real <= 0:
                return "the real part must be positive"
        else:
            _number(text)
    except ValueError as e:
        return str(e) if col <= 2 else f"'{text.strip()}' is not a number"
    return ""


def split_cells(line: str) -> list[str]:
    return [x.strip() for x in (line.split(";") if ";" in line else re.split(r"\t|\s{2,}", line))]


def split_table(text: str) -> dict[str, list[tuple[str, list[str]]]]:
    """Table text -> goal -> (place for messages, cells) per row, cells not interpreted yet."""
    out: dict[str, list[tuple[str, list[str]]]] = {}
    goal = "power"
    for n, raw in enumerate(text.splitlines(), 1):
        ln = raw.split("#")[0].strip()
        if not ln:
            continue
        if m := re.fullmatch(r"\[(.+)\]", ln):
            key = m.group(1).strip().lower()
            goal = next((g for g in GOALS if g.startswith(key[:3])), None)
            if goal is None:
                raise LoadPullError(f"line {n}: unknown section '{key}' (use [power] or [efficiency])")
            continue
        out.setdefault(goal, []).append((f"line {n}", split_cells(ln)))
    return out


def build_table(cells: dict[str, list[tuple[str, list[str]]]]) -> Table:
    """Table from the cells of split_table or of the GUI grid; rows without any entry are skipped."""
    out: dict[str, list[Row]] = {}
    for goal, rows in cells.items():
        for where, c in rows:
            if not any(x.strip() for x in c):
                continue
            if len(c) < 3 or not all(x.strip() for x in c[:3]):
                raise LoadPullError(f"{where}: need at least f, Zs and Zl")
            for k, x in enumerate(c[:6]):
                if e := cell_error(k, x):
                    raise LoadPullError(f"{where}, {COLUMNS[k].split(' [')[0]}: {e}")
            f = float(to_si(c[0], Kind.FREQ))
            if any(abs(q.f - f) < 1 for q in out.get(goal, [])):
                raise LoadPullError(f"{where}: {f / 1e6:g} MHz appears twice in [{goal}]")
            out.setdefault(goal, []).append(Row(f, parse_z(c[1]), parse_z(c[2]), *[_number(x) for x in c[3:6]]))
    if not out:
        raise LoadPullError("the load-pull table is empty")
    return Table({g: sorted(r, key=lambda q: q.f) for g, r in out.items()})


def parse_table(text: str) -> Table:
    return build_table(split_table(text))


def table_text(cells: dict[str, list[list[str]]]) -> str:
    """Text file of the cells (goal -> rows), readable by parse_table and `gem match --table`."""
    out = ["# " + " ; ".join(COLUMNS), "# Zs, Zl: impedance the board presents to gate / drain"]
    for g in GOALS:
        rows = [r for r in cells.get(g, []) if any(x.strip() for x in r)]
        if rows:
            out.append(f"[{g}]")
        for r in rows:
            r = [x.strip() for x in r]
            while len(r) > 3 and not r[-1]:
                r.pop()
            out.append(" ; ".join(r))
    return "\n".join(out) + "\n"


# ---- interpolation ------------------------------------------------------------------------------------

def _pchip(f, xs, ys):
    from scipy.interpolate import PchipInterpolator
    if len(xs) == 1:
        return np.full(len(f), ys[0], dtype=float)
    f = np.clip(f, xs[0], xs[-1])
    return np.interp(f, xs, ys) if len(xs) == 2 else PchipInterpolator(xs, ys)(f)


def drain_model(f, r, c, l):
    """Load line: R against the output capacitance (conjugate absorbed), minus the lead inductance."""
    w = 2 * np.pi * np.asarray(f, float)
    return 1 / (1 / r - 1j * w * c) - 1j * w * l


def fit_drain(f, z) -> tuple[float, float, float] | None:
    """(R, Cout, Llead) fitted to Zl(f); None with fewer than 4 points or a poor fit."""
    from scipy.optimize import least_squares
    f, z = np.asarray(f, float), np.asarray(z)
    if len(f) < 4:
        return None

    def res(q):
        d = (drain_model(f, q[0], q[1] * 1e-12, q[2] * 1e-9) - z) / np.abs(z)
        return np.r_[d.real, d.imag]
    best = min((least_squares(res, x0, bounds=([0.1, 0, 0], [500, 1000, 5]), loss="soft_l1", f_scale=0.1)
                for x0 in ([np.max(z.real) + 1, 15, .3], [5, 5, .2], [30, 40, .5], [50, 3, 1.0])), key=lambda s: s.cost)
    return (best.x[0], best.x[1] * 1e-12, best.x[2] * 1e-9)


@dataclass
class Targets:
    f: np.ndarray
    zs: np.ndarray
    zl: np.ndarray
    gain_db: np.ndarray | None
    p_w: np.ndarray | None
    eff: np.ndarray | None
    k_drop: tuple[float, float]             # power drop = k * mismatch loss, (low, high)
    notes: list[tuple[str, str]] = field(default_factory=list)      # (level, text)


def targets(tab: Table, f: np.ndarray, mix: float = 0.0) -> Targets:
    """Interpolated board impedances over f. mix: 0 = maximum power load, 1 = maximum efficiency load
    (blend of the reflection coefficients). Raises outside the table's frequency range."""
    f = np.atleast_1d(np.asarray(f, float))
    notes: list[tuple[str, str]] = []
    use = tab.goals if len(tab.goals) == 2 and 0 < mix < 1 else (
        ["efficiency"] if mix >= 1 and "efficiency" in tab.goals else [tab.goals[0]])
    if mix > 0 and "efficiency" not in tab.goals:
        notes.append(("warning", "no [efficiency] rows in the table: the maximum-power loads are used"))
    got = {}
    for g in use:
        rows = tab.rows[g]
        xs = np.array([r.f for r in rows])
        if f[0] < xs[0] * (1 - 1e-6) or f[-1] > xs[-1] * (1 + 1e-6):
            raise LoadPullError(f"band {f[0] / 1e6:g}-{f[-1] / 1e6:g} MHz is outside the [{g}] table "
                                f"({xs[0] / 1e6:g}-{xs[-1] / 1e6:g} MHz): no extrapolation")
        zs, zl = np.array([r.zs for r in rows]), np.array([r.zl for r in rows])
        cz = lambda z: _pchip(f, xs, z.real) + 1j * _pchip(f, xs, z.imag)                # noqa: E731
        z_l = cz(zl)
        gaps = [(a, b) for a, b in zip(xs[:-1], xs[1:]) if b / a > GAP_WARN
                and np.any((f > a * 1.02) & (f < b / 1.02))]
        for a, b in gaps:
            msg = (f"[{g}] no data between {a / 1e6:g} and {b / 1e6:g} MHz: the target impedances there are "
                   f"a guess")
            q = fit_drain(xs, zl)
            if q:
                inside = (f > a) & (f < b)
                # model shape plus the pchip-interpolated residual, so the table rows stay exact
                z_l = np.where(inside, drain_model(f, *q) + cz(zl - drain_model(xs, *q)), z_l)
                msg += f" (Zl from a load-line model: {q[0]:.1f} ohm, {q[1] * 1e12:.1f} pF, {q[2] * 1e9:.2f} nH)"
            notes.append(("warning", msg))
        opt = lambda k: (_pchip(f, xs, np.array([getattr(r, k) for r in rows], float))   # noqa: E731
                         if all(getattr(r, k) is not None for r in rows) else None)
        got[g] = (cz(zs), z_l, opt("g"), opt("p"), opt("eff"))
    if len(got) == 1:
        zs, zl, gn, pw, ef = next(iter(got.values()))
    else:
        a, b = got["power"], got["efficiency"]
        z0 = np.abs(a[1])
        ga, gb = (a[1] - z0) / (a[1] + z0), (b[1] - z0) / (b[1] + z0)
        gm = (1 - mix) * ga + mix * gb
        zl = z0 * (1 + gm) / (1 - gm)
        zs = (1 - mix) * a[0] + mix * b[0]
        gn, pw, ef = [None if u is None or v is None else (1 - mix) * u + mix * v for u, v in zip(a[2:], b[2:])]
    return Targets(f, zs, zl, gn, pw, ef, drop_factor(tab), notes)


def mismatch(z, target) -> np.ndarray:
    """|Gamma| between an impedance presented to the device and the wanted one (0 = as wanted)."""
    return np.abs((z - target) / (z + np.conj(target)))


def loss_db(g) -> np.ndarray:
    return -10 * np.log10(np.maximum(1 - np.asarray(g) ** 2, 1e-12))


def drop_factor(tab: Table) -> tuple[float, float]:
    """Range of (output power drop) / (mismatch loss) between the table's power and efficiency loads;
    (1, 3) when it cannot be calibrated."""
    if len(tab.goals) < 2:
        return 1.0, 3.0
    ks = []
    for a in tab.rows["power"]:
        for b in tab.rows["efficiency"]:
            if abs(a.f - b.f) < 1 and a.p and b.p and a.p > b.p:
                ml = float(loss_db(mismatch(b.zl, a.zl)))
                if ml > 0.1:
                    ks.append(10 * math.log10(a.p / b.p) / ml)
    return (max(1.0, min(ks)), max(ks)) if ks else (1.0, 3.0)


# ---- source vias ----------------------------------------------------------------------------------------

def _grid(n: int, rows: int | None) -> tuple[int, int]:
    """(rows along the current, vias per row) of n vias; near-square by default."""
    rows = rows or max(1, round(math.sqrt(n)))
    return rows, math.ceil(n / rows)


def _positions(n, pitch, rows):
    r, c = _grid(n, rows)
    out = []
    for i in range(r):
        m = min(c, n - len(out))
        out += [((i - (r - 1) / 2) * pitch, (k - (m - 1) / 2) * pitch) for k in range(m)]
    return np.array(out)


def shared_inductance(n: int, d: float, h: float, pitch: float | None = None, rows: int | None = None) -> float:
    """Upper bound: all vias in parallel at the same voltage (Goldfarb-Pucel self inductance, mutual
    inductance of parallel filaments)."""
    from ..circuit.models import via_inductance
    xy = _positions(n, pitch or 2 * d, rows)
    r = np.hypot(*(xy[:, None, :] - xy[None, :, :]).transpose(2, 0, 1))
    r[np.diag_indices(len(xy))] = 1.0
    q = np.sqrt(h * h + r * r)
    m = MU0 / (2 * math.pi) * (h * np.log((h + q) / r) - q + r)
    m[np.diag_indices(len(xy))] = via_inductance(h, d)
    return float(1 / np.linalg.inv(m).sum())


def plate_inductance(n: int, d: float, h: float, pitch: float | None = None, rows: int | None = None,
                     width: float | None = None) -> float:
    """Lower bound: transfer inductance between the gate and the drain side of a source pad `width` wide
    over the ground plane (sheet inductance mu0 h, insulating edges) with the vias as shorting posts;
    the fields fringing around the pad are not included."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve
    pitch = pitch or 2 * d
    xy = _positions(n, pitch, rows)
    w = width or _grid(n, rows)[1] * pitch
    span = np.ptp(xy[:, 0]) + 1.2 * w + 2 * d
    c = max(min(d / 6, pitch / 12), math.sqrt(span * w / 60000))
    nx, ny = max(int(span / c), 4) + 1, max(int(w / c), 4) + 1
    x, y = np.linspace(-span / 2, span / 2, nx), np.linspace(-w / 2, w / 2, ny)
    ex, ey = np.ones(nx), np.ones(ny)
    ex[[0, -1]] = ey[[0, -1]] = 0.5
    rx = (x[1] - x[0]) / (y[1] - y[0])
    idx = np.arange(nx * ny).reshape(nx, ny)
    a = np.r_[idx[:-1].ravel(), idx[:, :-1].ravel()]
    b = np.r_[idx[1:].ravel(), idx[:, 1:].ravel()]
    g = np.r_[np.tile(ey / rx, nx - 1), np.repeat(ex * rx, ny - 1)]
    k = sp.csr_matrix((np.r_[-g, -g], (np.r_[a, b], np.r_[b, a])), (nx * ny, nx * ny))
    k = k - sp.diags(np.asarray(k.sum(axis=1)).ravel())
    gx, gy = np.meshgrid(x, y, indexing="ij")
    post = np.zeros((nx, ny), dtype=bool)
    for px, py in xy:
        r2 = (gx - px) ** 2 + (gy - py) ** 2
        post |= r2 <= max((d / 2) ** 2, float(r2.min())) * 1.0001
    cur = np.zeros((nx, ny))
    cur[0] = ey / ey.sum()
    free = np.where(~post.ravel())[0]
    v = np.zeros(nx * ny)
    v[free] = spsolve(k[free][:, free].tocsc(), cur.ravel()[free])
    return MU0 * h * float((v.reshape(nx, ny)[-1] * ey).sum() / ey.sum())


def source_inductance(n: int, d: float, h: float, pitch: float | None = None,
                      rows: int | None = None) -> tuple[float, float, float]:
    """(nominal, low, high) source inductance [H] of n vias of drill d under the source pad. The inductance
    that matters is the one shared by the gate and drain current loops; openEMS lies between the two bounds
    (spec §18.2), the nominal value is their mean."""
    if n <= 0:
        return 0.0, 0.0, 0.0
    if d <= 0:
        raise LoadPullError("the source-via diameter must be positive")
    if (pitch or 2 * d) < d:
        raise LoadPullError("the source-via pitch must be at least the diameter")
    if n > 400:
        raise LoadPullError("at most 400 source vias")
    a, b = sorted((plate_inductance(n, d, h, pitch, rows), shared_inductance(n, d, h, pitch, rows)))
    return (a + b) / 2, a, b


def with_source_inductance(t: Targets, ls: float) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Board impedances (Zs', Zl') and gain change [dB] when `ls` sits between the source and ground.

    The load-pull data hold for a grounded source. With V_s = jwLs (Ig + Id):
      Zl'  = Zl - jwLs (1 + Ig/Id)       (the drain-source load must stay Zl)
      Zin' = Zin + jwLs (1 + Id/Ig),  Zin = conj(Zs);  Zs' = conj(Zin')  (conjugate match kept)
    |Id/Ig| follows from the power gain, sqrt(G Rs / Rl); its phase is taken as -90 deg (a FET above its
    beta cut-off), so jwLs Id/Ig = +wLs |Id/Ig| is the resistive part of source degeneration. Without
    gain data only the reactive part is applied and the gain change is unknown (None)."""
    x = 2 * np.pi * t.f * ls
    if ls <= 0:
        return t.zs.copy(), t.zl.copy(), np.zeros(len(t.f))
    if t.gain_db is None:
        return t.zs - 1j * x, t.zl - 1j * x, None
    h = np.sqrt(10 ** (t.gain_db / 10) * t.zs.real / t.zl.real)
    zin = np.conj(t.zs) + 1j * x + x * h
    zl = t.zl - 1j * x + x / h
    return np.conj(zin), zl, 10 * np.log10(np.conj(t.zs).real / zin.real)
