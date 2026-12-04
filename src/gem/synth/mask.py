"""Filter wizard, limit-mask mode (spec §14.8, M14).

The user gives limits on |S21| / |S11| over frequency ranges; the wizard derives
the filter type and band edges from them, searches implementations,
approximations and orders for the lowest order whose ideal (lossless,
distributed) model meets every limit with the design margin, then verifies
the shortlisted designs with GEM's lossy circuit model (user decisions
2026-12-03, D24):

* search: ideal TL model (shows spurious passbands of distributed filters);
  verify: full synthesis + GEM circuit model with losses;
* ranking: meets the mask in the GEM model first, then fewest resonators, then
  lowest passband insertion loss (GEM model), then smallest board area;
* margin: every limit must be cleared by `margin` dB (default 1 dB);
* approximations tried: Chebyshev (ripple from the mask's passband limits) and
  Butterworth, unless the user fixes one.

Mask text, one limit per line (or separated by ';'), '#' starts a comment:
    S21 >= -1 dB 1.9GHz..2.1GHz      passband: |S21| at least -1 dB
    S11 <= -15 dB 1.9GHz..2.1GHz     return loss
    S21 <= -40 dB 0..1.6GHz          stopband
Bare frequency numbers are MHz (D11).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field, replace

import numpy as np

from ..design import Substrate
from ..units import Kind, UnitError, to_si
from . import filter as F
from .prototype import PrototypeError, g_values, ladder_response

DEFAULT_MARGIN = 1.0
VERIFY_MAX = 3                 # ideal candidates per implementation verified on the GEM model
EXTRA_ORDERS = 2               # orders above the minimum added to the verification pool (more slack)
SPURIOUS_DB = 6.0              # GEM model misses a stopband limit by more than this where the ideal model
                               # passed: a spurious response the ideal model lacks; stop verifying that topology
AUTO_APPROX = ("chebyshev", "butterworth")
RIPPLE_FRACTIONS = (0.8, 0.5, 0.25, 0.1)   # Chebyshev ripples tried, x the largest the mask allows
                                           # (the distributed models' ripple is not exactly equal)


class MaskError(ValueError):
    pass


@dataclass
class Limit:
    param: str                  # "S21" | "S11"
    kind: str                   # "min": |S| >= level, "max": |S| <= level
    level: float                # dB
    f1: float                   # Hz
    f2: float
    line: int = 0

    def text(self) -> str:
        return f"{self.param} {'>=' if self.kind == 'min' else '<='} {self.level:g} dB " \
               f"{_ftxt(self.f1)}..{_ftxt(self.f2)}"

    def value(self, s11: np.ndarray, s21: np.ndarray) -> np.ndarray:
        s = s21 if self.param == "S21" else s11
        return 20 * np.log10(np.abs(s) + 1e-15)

    def slack(self, db: np.ndarray) -> np.ndarray:
        """dB by which the response clears the limit (negative: violated)."""
        return db - self.level if self.kind == "min" else self.level - db


def _ftxt(f: float) -> str:
    if f == 0:
        return "0"
    return f"{f / 1e9:g}GHz" if f >= 1e9 else f"{f / 1e6:g}MHz"


@dataclass
class Mask:
    limits: list[Limit]
    margin: float = DEFAULT_MARGIN

    def text(self) -> str:
        return "\n".join(lim.text() for lim in self.limits)

    @property
    def f_max(self) -> float:
        return max(lim.f2 for lim in self.limits)


_LIM = re.compile(r"^(S21|S11)\s*(>=|<=|>|<)\s*([-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?)\s*(?:dB)?\s*"
                  r"(?:@|at|in|from)?\s*(\S+?)\s*(?:\.\.|\bto\b)\s*(\S+)$", re.I)


def parse_mask(text: str, margin: float = DEFAULT_MARGIN) -> Mask:
    """Mask text -> Mask; errors name the line."""
    limits = []
    items = []
    for no, raw in enumerate(text.splitlines(), 1):
        for part in raw.split("#")[0].split(";"):
            if part.strip():
                items.append((no, part.strip()))
    for no, s in items:
        m = _LIM.match(s)
        if not m:
            raise MaskError(f"mask line {no}: cannot read '{s}' (expected e.g. 'S21 >= -1 dB 1.9GHz..2.1GHz')")
        param, op, level, a, b = m.groups()
        try:
            f1, f2 = to_si(a, Kind.FREQ), to_si(b, Kind.FREQ)
        except (UnitError, ValueError) as e:
            raise MaskError(f"mask line {no}: {e}") from None
        if not 0 <= f1 < f2:
            raise MaskError(f"mask line {no}: frequency range must be increasing and >= 0 ('{s}')")
        lev = float(level)
        if lev > 0:
            raise MaskError(f"mask line {no}: level {lev:g} dB > 0 dB is not reachable by a passive filter")
        limits.append(Limit(param.upper(), "min" if op.startswith(">") else "max", lev, f1, f2, no))
    if not limits:
        raise MaskError("mask is empty")
    return Mask(limits, margin)


# ---- analysis: filter type, band edges, allowed passband attenuation ---------------------

@dataclass
class Plan:
    response: str
    edges: tuple[float, ...]        # LP/HP: (fp,); BP: (fa, fb) passband; BS: (fa, fb) inner pass edges
    ap: float                       # allowed passband attenuation [dB] at the edges (margin included)
    ripple_max: float               # largest Chebyshev ripple the mask allows
    pass_span: tuple[float, float] = (0.0, 0.0)    # lowest / highest passband-limit frequency

    def text(self) -> str:
        e = ", ".join(_ftxt(x) for x in self.edges)
        return (f"{F.RESPONSES[self.response]} from the mask: passband edge(s) {e}; allowed passband "
                f"attenuation {self.ap:.3g} dB (margin included)")


def _is_pass(lim: Limit) -> bool:
    return (lim.param == "S21" and lim.kind == "min") or (lim.param == "S11" and lim.kind == "max")


def _is_stop(lim: Limit) -> bool:
    return lim.param == "S21" and lim.kind == "max"


def analyse(mask: Mask) -> Plan:
    passes = [lim for lim in mask.limits if _is_pass(lim)]
    stops = [lim for lim in mask.limits if _is_stop(lim)]
    if not passes:
        raise MaskError("mask has no passband limit (S21 >= … or S11 <= …)")
    if not stops:
        raise MaskError("mask has no stopband limit (S21 <= …)")
    for p in passes:
        for s in stops:
            if p.f1 < s.f2 and s.f1 < p.f2:
                raise MaskError(f"passband limit (line {p.line}) and stopband limit (line {s.line}) overlap")
    pl, ph = min(p.f1 for p in passes), max(p.f2 for p in passes)
    below = [s for s in stops if s.f2 <= pl]
    above = [s for s in stops if s.f1 >= ph]
    inside = [s for s in stops if pl < s.f1 and s.f2 < ph]
    if len(below) + len(above) + len(inside) != len(stops):
        raise MaskError("a stopband limit straddles a passband edge")
    if inside:
        if below or above:
            raise MaskError("mask mixes a band-stop shape with stopbands outside the passbands")
        s_lo, s_hi = min(s.f1 for s in inside), max(s.f2 for s in inside)
        lo = [p.f2 for p in passes if p.f2 <= s_lo]
        hi = [p.f1 for p in passes if p.f1 >= s_hi]
        if not lo or not hi or any(s_lo < p.f1 < s_hi or s_lo < p.f2 < s_hi for p in passes):
            raise MaskError("band-stop mask needs passband limits on both sides of the stopband")
        resp, edges = "bandstop", (max(lo), min(hi))
    elif below and above:
        resp, edges = "bandpass", (pl, ph)
    elif above:
        resp, edges = "lowpass", (ph,)
    else:
        resp, edges = "highpass", (pl,)
    aps = []
    m = mask.margin
    for p in passes:
        if p.param == "S21":
            aps.append(-p.level - m)
        else:
            rl = p.level - m
            aps.append(-10 * math.log10(1 - 10 ** (rl / 10)))
    ap = min(aps)
    if ap < 0.005:
        worst = min(passes, key=lambda p: -p.level - m if p.param == "S21" else 1)
        raise MaskError(f"passband limit (line {worst.line}: {worst.text()}) leaves no room for the filter "
                        f"after the {m:g} dB margin; relax it or lower the margin")
    return Plan(resp, edges, ap, ap, (pl, ph))


# ---- evaluation -----------------------------------------------------------------------

@dataclass
class Check:
    worst: float                                      # smallest slack over all limits [dB]
    per_limit: list[tuple[Limit, float, float]]       # (limit, worst slack, frequency of it)

    def ok(self, margin: float) -> bool:
        return self.worst >= margin - 1e-6

    def violations(self, margin: float) -> list[str]:
        out = []
        for lim, s, f in self.per_limit:
            if s < margin - 1e-6:
                val = lim.level + s if lim.kind == "min" else lim.level - s
                need = lim.level + margin if lim.kind == "min" else lim.level - margin
                out.append(f"{lim.param} = {val:.2f} dB at {f / 1e9:.4g} GHz, needs "
                           f"{'>=' if lim.kind == 'min' else '<='} {need:.2f} dB ({lim.text()})")
        return out


def grid(lim: Limit, n: int = 201) -> np.ndarray:
    lo = lim.f1 if lim.f1 > 0 else lim.f2 * 1e-3
    return np.linspace(lo, lim.f2, n)


def check_fn(mask: Mask, resp, n: int = 201) -> Check:
    """resp(f) -> (S11, S21) evaluated (in one call) on each limit's grid."""
    grids = [grid(lim, n) for lim in mask.limits]
    s11, s21 = resp(np.concatenate(grids))
    per = []
    for i, (lim, f) in enumerate(zip(mask.limits, grids)):
        sl = lim.slack(lim.value(s11[i * n:(i + 1) * n], s21[i * n:(i + 1) * n]))
        k = int(np.argmin(sl))
        per.append((lim, float(sl[k]), float(f[k])))
    return Check(min(p[1] for p in per), per)


def check_curve(mask: Mask, f: np.ndarray, s11: np.ndarray, s21: np.ndarray) -> Check:
    """Check a sampled response (dB interpolated); limits beyond the sweep count as violated."""
    d11, d21 = 20 * np.log10(np.abs(s11) + 1e-15), 20 * np.log10(np.abs(s21) + 1e-15)
    per = []
    for lim in mask.limits:
        g = grid(lim)
        if g[-1] > f[-1] * (1 + 1e-9):
            per.append((lim, -99.0, float(g[-1])))
            continue
        g = np.clip(g, f[0], f[-1])
        db = np.interp(g, f, d21 if lim.param == "S21" else d11)
        sl = lim.slack(db)
        k = int(np.argmin(sl))
        per.append((lim, float(sl[k]), float(g[k])))
    return Check(min(p[1] for p in per), per)


# ---- design edges from the mask -------------------------------------------------------

def omega_p(g: list[float], ap: float) -> float:
    """Largest prototype frequency up to which the attenuation stays <= ap."""
    om = np.linspace(1e-3, 4.0, 4000)
    il = -20 * np.log10(np.abs(ladder_response(g, om)[1]) + 1e-15)
    over = np.where(il > ap + 1e-9)[0]
    if len(over) == 0:
        return float(om[-1])
    k = over[0]
    if k == 0:
        return float(om[0])
    a, b = il[k - 1], il[k]
    return float(om[k - 1] + (ap - a) * (om[k] - om[k - 1]) / (b - a))


def _edges_from_fbw(w0: float, fbw: float) -> tuple[float, float]:
    f1 = w0 * (math.sqrt(1 + fbw * fbw / 4) - fbw / 2)
    return f1, w0 * w0 / f1


def design_spec(base: F.FilterSpec, plan: Plan, impl: str, approx: str, ripple: float, n: int,
                corr: tuple[float, float] = (1.0, 1.0), widen: float = 1.0) -> F.FilterSpec:
    """FilterSpec whose prototype reaches `plan.ap` at the mask's passband edge(s) widened by `widen`
    (in the prototype's frequency; 1 = exactly on the mask edge); corr scales the design edges
    (ideal-model correction)."""
    g = g_values(approx, n, ripple)
    wp = omega_p(g, plan.ap) / widen
    opts = {k: v for k, v in F.get(plan.response, impl).mask_options(*plan.pass_span).items()
            if base.options.get(k) is None}
    sp = replace(base, response=plan.response, impl=impl, approx=approx, order=n, ripple_db=ripple,
                 options={**dict(base.options), **opts})
    if plan.response == "lowpass":
        sp.fc = plan.edges[0] / wp * corr[0]
    elif plan.response == "highpass":
        sp.fc = plan.edges[0] * wp * corr[0]
    else:
        fa, fb = plan.edges
        w0 = math.sqrt(fa * fb)
        fbw_m = (fb - fa) / w0
        fbw = fbw_m / wp if plan.response == "bandpass" else fbw_m * wp
        f1, f2 = _edges_from_fbw(w0, fbw)
        f1, f2 = f1 * corr[0], f2 * corr[1]
        sp.f0, sp.bw = (f1 + f2) / 2, f2 - f1
    return sp


def _crossing(f: np.ndarray, il: np.ndarray, ap: float, start: float, step: int) -> float | None:
    """First frequency where il exceeds ap, walking from `start` in direction `step` (+1/-1)."""
    k = int(np.argmin(np.abs(f - start)))
    idx = range(k, len(f)) if step > 0 else range(k, -1, -1)
    prev = None
    for i in idx:
        if il[i] > ap:
            if prev is None:
                return None
            a, b = il[prev], il[i]
            return float(f[prev] + (ap - a) * (f[i] - f[prev]) / (b - a))
        prev = i
    return None


EDGE_LEVEL = 3.0           # dB: edge of the ideal model compared with the prototype's (below: ripple)


def edge_correction(plan: Plan, design: F.FilterDesign, corr: tuple[float, float]) -> tuple[float, float]:
    """Edge scale factors that put the ideal distributed model's EDGE_LEVEL crossings where the lumped
    prototype has them at scale 1 (the distributed edge shifts by a few %, §14.5). Both models scale
    with the design edges, so the factor is the crossing ratio at the current scale."""
    e = plan.edges
    level = max(EDGE_LEVEL, 3 * design.spec.ripple_db if design.spec.approx == "chebyshev" else 0.0)
    f = np.linspace(0.3 * min(e), 3.0 * max(e), 8001)
    il_i = -20 * np.log10(np.abs(design.ideal_response(f)[1]) + 1e-15)
    il_l = -20 * np.log10(np.abs(design.lumped(f)[1]) + 1e-15)
    out = list(corr)

    def upd(i, start, step):
        a, b = _crossing(f, il_l, level, start, step), _crossing(f, il_i, level, start, step)
        if a is not None and b is not None and 0.8 < (a / corr[i]) / (b / corr[i]) < 1.25:
            out[i] = corr[i] * (a / corr[i]) / b
    if plan.response == "lowpass":
        upd(0, 0.5 * e[0], +1)
    elif plan.response == "highpass":
        upd(0, 2.0 * e[0], -1)
    elif plan.response == "bandpass":
        mid = math.sqrt(e[0] * e[1])
        upd(0, mid, -1)
        upd(1, mid, +1)
    else:
        upd(0, 0.5 * e[0], +1)
        upd(1, 2.0 * e[1], -1)
    return out[0], out[1]


# ---- search ---------------------------------------------------------------------------

@dataclass
class Candidate:
    impl: str
    title: str
    approx: str
    ripple: float
    order: int
    spec: F.FilterSpec
    ideal_check: Check
    design: F.FilterDesign | None = None
    gem: tuple | None = None                # (f, s11, s21) lossy
    gem_check: Check | None = None
    loss_db: float | None = None            # worst passband |S21| loss in the GEM model
    area_mm2: float | None = None
    error: str = ""
    margin: float = DEFAULT_MARGIN
    corr: tuple[float, float] = (1.0, 1.0)  # ideal-model edge correction used for the spec
    widen: float = 1.0                      # design centring (see centre())
    note: str = ""

    @property
    def gem_ok(self) -> bool:
        return self.gem_check is not None and self.gem_check.ok(self.margin)

    def label(self) -> str:
        a = F.APPROXIMATIONS[self.approx].split(" (")[0]
        a += f" {self.ripple:.3g} dB" if self.approx == "chebyshev" else ""
        s = f"{self.title}, {a}, N={self.order}"
        if self.error:
            return s + f" - {self.error}"
        if self.gem_check is not None:
            s += f" — GEM {'meets' if self.gem_ok else 'misses'} mask ({self.gem_check.worst - self.margin:+.1f} dB)"
            if self.loss_db is not None:
                s += f", IL {self.loss_db:.2f} dB"
            if self.area_mm2 is not None:
                s += f", {self.area_mm2:.0f} mm²"
        return s


@dataclass
class Result:
    mask: Mask
    plan: Plan
    candidates: list[Candidate]             # ranked, best first
    rejected: list[str]                     # implementation/approximation combinations without a design
    tried: list[Candidate] = field(default_factory=list)   # every design verified on the GEM model

    @property
    def best(self) -> Candidate | None:
        return self.candidates[0] if self.candidates else None


def ideal_design(spec: F.FilterSpec, sub: Substrate) -> F.FilterDesign:
    """Design with its ideal model; resonator arrays skip the (slow) physical synthesis."""
    impl = F.get(spec.response, spec.impl)
    quick = getattr(impl, "ideal_only", None)
    if quick is not None:
        g = g_values(spec.approx, spec.order, spec.ripple_db)
        opt = F.parse_options(impl, {}) | {k: v for k, v in spec.options.items() if v is not None}
        return F.FilterDesign(spec, sub, g, [], quick(spec, g, sub, opt), [], [], impl.plot_stop(spec))
    return F.synthesize(replace(spec), sub, quick=True)


def _orders(impl: F.Implementation, approx: str, start: int):
    for n in range(max(start, impl.min_order), impl.max_order + 1):
        if impl.ladder and approx == "chebyshev" and n % 2 == 0:
            continue
        yield n


WIDEN_MAX = 2.0
CENTRE_SHIFT = 0.01        # centring makes the prototype meet the mask best for +-1 % frequency shifts
CENTRE_TOL = 0.1           # dB: plateau of near-best slack whose middle is taken


_CENTRE_CACHE: dict = {}


def centre(mask: Mask, plan: Plan, base, impl: str, approx: str, ripple: float, n: int) -> tuple[float, float]:
    """(widen, worst slack): band edges of the lumped prototype placed between the mask's passband
    and stopband limits so that the smallest slack over all limits, for the response shifted by
    0 and +-CENTRE_SHIFT in frequency, is largest (design centring). Exactly on the passband edge
    (widen 1) a small edge shift of the realisation breaks the passband limits there; maximising
    the unshifted slack alone is flat once the ripple binds and picks arbitrary wide bands."""
    key = (mask.text(), mask.margin, plan.ap, approx, round(ripple, 6), n)     # topology-independent
    if key in _CENTRE_CACHE:
        return _CENTRE_CACHE[key]
    g = g_values(approx, n, ripple)

    def worst(k):
        sp = design_spec(base, plan, impl, approx, ripple, n, widen=k)
        d = F.FilterDesign(sp, None, g, [], [], [], [], 0.0)
        return min(check_fn(mask, lambda f, s=s: d.lumped(f * s), 101).worst
                   for s in (1.0, 1 - CENTRE_SHIFT, 1 + CENTRE_SHIFT))
    ks = np.geomspace(1.0, WIDEN_MAX, 41)
    ws = np.array([worst(k) for k in ks])
    i = int(np.argmax(ws))
    # the plateau of near-best slack around the maximum; its geometric middle is the most robust edge
    lo = hi = i
    while lo > 0 and ws[lo - 1] >= ws[i] - CENTRE_TOL:
        lo -= 1
    while hi < len(ks) - 1 and ws[hi + 1] >= ws[i] - CENTRE_TOL:
        hi += 1
    k = float(math.sqrt(ks[lo] * ks[hi]))
    out = (k, float(worst(k)))
    if len(_CENTRE_CACHE) > 5000:
        _CENTRE_CACHE.clear()
    _CENTRE_CACHE[key] = out
    return out


def _lumped_order(plan: Plan, base, approx, ripple, mask, impl) -> int:
    """Lowest order whose (centred) lumped prototype meets the mask: start of the distributed search."""
    for n in range(1, impl.max_order + 1):
        try:
            _, w = centre(mask, plan, base, impl.key, approx, ripple, n)
        except PrototypeError:
            break
        if w >= mask.margin - 1e-6:
            return n
    return impl.max_order + 1


def search(mask: Mask, sub: Substrate, base: F.FilterSpec, impl: str | None = None, approx: str | None = None,
           verify: bool = True, progress=None) -> Result:
    """Find the ranked candidate filters for the mask (see module doc)."""
    def tell(text):
        if progress is not None:
            progress(text)
    plan = analyse(mask)
    impls = [F.get(plan.response, impl)] if impl else F.implementations(plan.response)
    approxes = [F.canonical(approx)] if approx else list(AUTO_APPROX)
    found: list[Candidate] = []
    rejected: list[str] = []
    pool: dict[str, list[Candidate]] = {}
    for im in impls:
        cands: list[Candidate] = []
        for ap_name in approxes:
            ripples = [round(plan.ripple_max * k, 4) for k in RIPPLE_FRACTIONS] if ap_name == "chebyshev" \
                else [0.1]                        # (unused by the other approximations)
            reasons = []
            got = None
            for rip in ripples:
                tell(f"mask search: {im.title}, {F.APPROXIMATIONS[ap_name]}"
                     + (f" {rip:.3g} dB" if ap_name == "chebyshev" else ""))
                n0 = _lumped_order(plan, base, ap_name, rip, mask, im)
                if n0 > im.max_order:
                    reasons.append((-1e9, f"the prototype needs more than N={im.max_order}"))
                    continue
                cand, why, worst = _search_combo(mask, plan, sub, base, im, ap_name, rip, n0, tell)
                if cand is None:
                    reasons.append((worst, why))
                    continue
                cands.append(cand)
                cands += _higher(mask, plan, sub, base, im, cand, EXTRA_ORDERS)
                got = cand
                if cand.order <= n0:              # a smaller ripple cannot need fewer resonators
                    break
            if got is None and reasons:
                rejected.append(f"{im.title}, {F.APPROXIMATIONS[ap_name]}"
                                + (f" (ripples down to {ripples[-1]:.3g} dB)" if ap_name == "chebyshev" else "")
                                + f": {max(reasons)[1]}")
        if cands:
            cands.sort(key=lambda c: (c.order, -c.ideal_check.worst))
            pool[im.key] = cands
    found: list[Candidate] = []
    all_tried: list[Candidate] = []
    for key, cands in pool.items():
        if not verify:
            found.append(cands[0])
            continue
        tried: list[Candidate] = []
        for c in cands[:VERIFY_MAX]:
            tell(f"verifying {c.title}, N={c.order} on the GEM circuit model")
            _verify(mask, plan, sub, c, tell)
            tried.append(c)
            if c.gem_ok:
                break
            if _spurious(mask, c):
                c.note = "GEM model shows a spurious response in a stopband that the ideal model lacks"
                break
        else:
            c = max(tried, key=lambda x: (not x.error, x.gem_check.worst if x.gem_check else -1e9))
            if not c.error and _stop_violated(mask, c) and not _spurious(mask, c):   # selectivity: N+1
                im = F.get(plan.response, c.impl)
                for n in _orders(im, c.approx, c.order + 1):
                    if any(t.order == n and t.approx == c.approx and t.ripple == c.ripple for t in tried):
                        continue
                    tell(f"verifying {c.title}, N={n} (stopband missed at N={c.order})")
                    try:
                        sp, chk, corr, widen = _ideal_at(mask, plan, sub, base, im, c.approx, c.ripple, n, c.corr)
                    except (F.FilterError, ValueError, PrototypeError):
                        break
                    c2 = Candidate(c.impl, c.title, c.approx, c.ripple, n, sp, chk, margin=mask.margin,
                                   corr=corr, widen=widen)
                    _verify(mask, plan, sub, c2, tell)
                    tried.append(c2)
                    break
            c = max(tried, key=lambda x: (x.gem_ok, not x.error, x.gem_check.worst if x.gem_check else -1e9))
        found.append(c)
        all_tried += tried
    for c in found:
        c.margin = mask.margin
    found.sort(key=_rank)
    return Result(mask, plan, found, rejected, all_tried)


def _rank(c: Candidate):
    return (bool(c.error), not c.gem_ok, c.order, c.loss_db if c.loss_db is not None else 99.0,
            c.area_mm2 if c.area_mm2 is not None else 1e9)


def _spurious(mask: Mask, c: Candidate) -> bool:
    return c.gem_check is not None and any(
        lim.param == "S21" and lim.kind == "max" and s < mask.margin - SPURIOUS_DB
        for lim, s, _ in c.gem_check.per_limit)


def _stop_violated(mask: Mask, c: Candidate) -> bool:
    return any(lim.param == "S21" and lim.kind == "max" and s < mask.margin
               for lim, s, _ in c.gem_check.per_limit) if c.gem_check else False


ORDER_SPAN = 4            # orders tried above the prototype's minimum


def _ideal_at(mask, plan, sub, base, im, approx, ripple, n, corr):
    """Centred design at order n with the ideal-model edge correction (2 iterations from corr):
    (spec, ideal check, corr, widen); raises FilterError / ValueError / PrototypeError."""
    widen, _ = centre(mask, plan, base, im.key, approx, ripple, n)

    def make(cr):
        sp = design_spec(base, plan, im.key, approx, ripple, n, cr, widen)
        d = ideal_design(sp, sub)
        if not d.ok:
            raise F.FilterError(next(str(x) for x in d.diags if x.level == "error"))
        return sp, d
    sp, d = make(corr)
    for _ in range(2):
        c2 = edge_correction(plan, d, corr)
        if max(abs(c2[0] / corr[0] - 1), abs(c2[1] / corr[1] - 1)) < 2e-3:
            break
        corr = c2
        sp, d = make(corr)
    return sp, check_fn(mask, d.ideal_response), corr, widen


def _higher(mask, plan, sub, base, im, c: Candidate, k: int) -> list[Candidate]:
    """The same design with up to k more resonators (kept if its ideal model meets the mask)."""
    out = []
    for n in list(_orders(im, c.approx, c.order + 1))[:k]:
        try:
            sp, chk, corr, widen = _ideal_at(mask, plan, sub, base, im, c.approx, c.ripple, n, c.corr)
        except (F.FilterError, ValueError, PrototypeError):
            break
        if chk.ok(mask.margin):
            out.append(Candidate(im.key, im.title, c.approx, c.ripple, n, sp, chk, margin=mask.margin,
                                 corr=corr, widen=widen))
    return out


def _search_combo(mask, plan, sub, base, im, approx, ripple, n_lumped, tell):
    """(candidate or None, reason, best worst-slack) for one implementation/approximation/ripple:
    orders from the prototype's minimum - 2 up to + ORDER_SPAN, stopping when the worst slack of
    the ideal model has not improved for two orders."""
    corr = (1.0, 1.0)
    fails = 0
    why = "no order meets the mask"
    last = None
    best_worst, stale = -1e9, 0
    for n in _orders(im, approx, max(1, n_lumped - 2)):
        if n > n_lumped + ORDER_SPAN:
            break
        try:
            sp, chk, corr, widen = _ideal_at(mask, plan, sub, base, im, approx, ripple, n, corr)
        except (F.FilterError, ValueError, PrototypeError) as e:
            fails += 1
            why = f"N={n}: {str(e).split(None, 1)[-1] if str(e).startswith('error') else e}"
            if fails >= 3:
                return None, why, -1e6
            continue
        fails = 0
        if chk.ok(mask.margin):
            return Candidate(im.key, im.title, approx, ripple, n, sp, chk, margin=mask.margin, corr=corr,
                             widen=widen), "", chk.worst
        if last is None or chk.worst > last[1].worst:
            last = (n, chk)
        if chk.worst > best_worst + 0.1:
            best_worst, stale = chk.worst, 0
        else:
            stale += 1
            if stale >= 2:
                break
    if last is not None:
        v = last[1].violations(mask.margin)
        why = f"best at N={last[0]}: " + "; ".join(v[:2])
    return None, why, best_worst if last is not None else -1e6


def _verify(mask: Mask, plan: Plan, sub: Substrate, c: Candidate, tell) -> None:
    from . import report as R
    try:
        d = F.synthesize(replace(c.spec), sub, progress=lambda t: tell(t) if t else None)
    except (F.FilterError, ValueError) as e:
        c.error = str(e)
        return
    c.design = d
    if not d.ok:
        c.error = next(str(x) for x in d.diags if x.level == "error")
        return
    stop = max(d.plot_stop, mask.f_max * 1.02)
    start, stop, step = F.sweep_for(d, None, stop, None)
    f, s11, s21, _ = R.gem_response(d, start, stop, step)
    if f is None:
        c.error = "GEM model failed"
        return
    c.gem = (f, s11, s21)
    c.gem_check = check_curve(mask, f, s11, s21)
    loss = 0.0
    for lim in mask.limits:
        if lim.param == "S21" and lim.kind == "min":
            g = np.clip(grid(lim), f[0], f[-1])
            loss = max(loss, float(-np.min(np.interp(g, f, 20 * np.log10(np.abs(s21) + 1e-15)))))
    c.loss_db = loss
    try:
        from ..layout.placer import place
        design, _ = d.gem_design("filter", start, stop, step)
        lay, _ = place(design)
        if lay is not None:
            x0, y0, x1, y1 = lay.bbox
            c.area_mm2 = (x1 - x0) * (y1 - y0) * 1e6
    except Exception:                         # noqa: BLE001 - area is only a tie-breaker
        pass


def candidate_table(res: Result) -> str:
    lines = [res.plan.text(), f"margin {res.mask.margin:g} dB", ""]
    for i, c in enumerate(res.candidates, 1):
        lines.append(f"{i}. {c.label()}")
        if c.gem_check is not None and not c.gem_ok:
            lines += [f"     {v}" for v in c.gem_check.violations(c.margin)[:3]]
        if c.note:
            lines.append(f"     {c.note}")
    others = [c for c in res.tried if c not in res.candidates]
    if others:
        lines.append("also verified:")
        for c in others:
            v = c.gem_check.violations(c.margin)[:1] if c.gem_check is not None else []
            lines.append(f"   {c.label()}" + (f" [{v[0]}]" if v else ""))
    for r in res.rejected:
        lines.append(f"   not usable: {r}")
    return "\n".join(lines)
