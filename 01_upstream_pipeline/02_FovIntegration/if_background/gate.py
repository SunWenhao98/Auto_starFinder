#!/usr/bin/env python
"""Photon-density gate: decide voxel by voxel whether the local photon density is above what ordinary tissue of the
same sample shows there; keep the raw value if yes, write 0 if no. Nothing is subtracted, kept values are unchanged.

  S   photon density on a decision copy: 3D Gaussian (1 slice, 2 px, 2 px), granule voxels left out
  E   expected background: haze level of the sample at this slice (calibrate.py), times a mild local factor;
      CA9 only: that factor counts no further than the other markers or the wider surroundings are raised too (limit), plus
      k x DAPI, k = the sample's ratio or the local one if larger (raises the bar in nuclei)
  R   S / E ; seeds R >= T_hi (and photon-count significant), extended to connected voxels with R >= T_lo
      CD144 / CD31 also in elongated windows (12 directions, lines()), so that thin vessels are not diluted by their
      surroundings; then the string rules (clean)
With PAD > 0 the field is decided together with a margin taken from the neighbouring fields; where fields overlap all of
them use the mean of the overlapping images (moved onto each other first), so neighbours come to the same decision there.
"""
import os, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage as ndi
from source import CHANNELS as CH, IO, flat, read, tiles

M3 = ("561-CA9", "488-CD144", "647-CD31")
UM, DZ, N0 = 0.142, 0.3386, 2048
PAD = int(os.environ.get("IFBG_MARGIN_PX", 0))
N = N0 + 2 * PAD
CUT = (slice(None), slice(PAD, PAD + N0), slice(PAD, PAD + N0))  # N0 own field, N with margins
NT = int(os.environ.get("IFBG_THREADS", 8))
EX = ThreadPoolExecutor(NT)
SIG = (1.0, 2.0, 2.0)
NEFF = (4 * np.pi) ** 1.5 * SIG[0] * SIG[1] * SIG[2]  # voxels averaged by the decision copy
pmap = lambda f, it: list(EX.map(f, it))
DROP = ("", "small", "dim", "nuclear", "sticky", "solid", "glow")  # string rules in clean(), codes of trace[m]["why"]


def shift(a, b, rz=10, r=20):
    """Translation (z, y, x) that brings DAPI stack b onto a (same shape): peak of their cross-correlation, large-scale brightness removed. Also the correlation there."""
    import scipy.fft as sf

    hp = lambda v: (
        lambda x: x
        - per_slice(lambda z: ndi.gaussian_filter(x[z], 40, mode="nearest", truncate=2), x.shape[0], shape=x.shape[1:])
    )(ndi.gaussian_filter(v.astype(np.float32), (0.7, 1.5, 1.5), truncate=3))
    u, v = hp(a), hp(b)
    n = [sf.next_fast_len(k + m, real=True) for k, m in zip(a.shape, (rz, r, r))]
    c = sf.irfftn(sf.rfftn(u, n, workers=NT) * np.conj(sf.rfftn(v, n, workers=NT)), n, workers=NT)
    g = [np.arange(-m, m + 1) for m in (rz, r, r)]
    c = c[np.ix_(*g)]
    for k, (q, L) in enumerate(zip(g, a.shape)):
        c = c * (L / (L - np.abs(q))).reshape(
            [-1 if i == k else 1 for i in range(3)]
        )  # fewer voxels overlap at larger shifts
    k = np.unravel_index(int(np.argmax(c)), c.shape)
    return tuple(int(q[i]) for q, i in zip(g, k)), float(
        c[k] / max(np.sqrt(float((u**2).sum()) * float((v**2).sum())), 1e-6)
    )


def load(s, pos, sure=0.3):
    """Flat-fielded stacks on the canvas (own field + margin), own raw stacks, mask of imaged pixels, shifts of the neighbours. Neighbouring scans are a few px
    and slices off against the tile positions, so each is first moved onto this field (DAPI in the overlap); one that does not match (correlation under sure) is not used.
    """
    own = {m: read(s, pos, m) for m in CH} if not PAD else dict(zip(CH, IO.map(lambda m: read(s, pos, m), CH)))
    nz = own["DAPI"].shape[0]
    near = [(pos, 0, 0, 0)]
    moved = {}
    if PAD:
        T = tiles(s)
        d0 = own["DAPI"] / flat(s, "DAPI", pos)
        T = T if pos in T else {}  # a field without a place in the section is decided alone
        for q, (x, y) in T.items():
            dx, dy = int(round(x - T[pos][0])), int(round(y - T[pos][1]))
            if q == pos or abs(dx) >= N0 + PAD or abs(dy) >= N0 + PAD:
                continue
            t = (0, 0, 0)
            if N0 - abs(dx) >= 64 and N0 - abs(dy) >= 64:  # part imaged by both
                a = (slice(max(dy, 0), min(dy + N0, N0)), slice(max(dx, 0), min(dx + N0, N0)))
                b = (slice(a[0].start - dy, a[0].stop - dy), slice(a[1].start - dx, a[1].stop - dx))
                v = read(s, q, "DAPI", b)
                k = min(nz, v.shape[0])
                t, c = shift(d0[(slice(0, k),) + a], v[:k])
                moved[q] = (t, round(c, 2))
                if c < sure:
                    continue
            near.append((q, dx + t[2], dy + t[1], t[0]))
    cnt = np.zeros((N, N), np.float32)
    win = []
    for q, dx, dy, dz in near:
        y0, x0 = PAD + dy, PAD + dx
        if y0 + N0 <= 0 or x0 + N0 <= 0 or y0 >= N or x0 >= N:
            continue
        a = (slice(max(y0, 0), min(y0 + N0, N)), slice(max(x0, 0), min(x0 + N0, N)))
        b = (slice(a[0].start - y0, a[0].stop - y0), slice(a[1].start - x0, a[1].stop - x0))
        win.append((q, a, b, dz))
        cnt[a] += 1
    U = {}
    for m in CH:
        ff = {w[0]: flat(s, m, w[0]) for w in win}
        r = dict(zip([w[0] for w in win], IO.map(lambda w: own[m] if w[0] == pos else read(s, w[0], m, w[2]), win)))

        def f(z):
            o = np.zeros((N, N), np.float32)
            for q, a, b, dz in win:
                o[a] += r[q][min(max(z - dz, 0), r[q].shape[0] - 1)] / ff[q][b]  # own field: b is all of it
            return o / np.maximum(cnt, 1)

        U[m] = per_slice(f, nz)
    return U, own, cnt > 0, moved


def per_slice(fn, nz, dtype=np.float32, shape=(N, N)):
    out = np.empty((nz,) + shape, dtype)

    def w(z):
        out[z] = fn(z)

    pmap(w, range(nz))
    return out


def gauss3(a, s=SIG):
    out = per_slice(
        lambda z: ndi.gaussian_filter(a[z], s[1:], mode="nearest", truncate=3, output=np.float32),
        a.shape[0],
        shape=a.shape[1:],
    )

    def w(y):
        out[:, y : y + 64] = ndi.gaussian_filter1d(out[:, y : y + 64], s[0], axis=0, mode="nearest", truncate=3)

    if s[0]:
        pmap(w, range(0, a.shape[1], 64))
    return out


def blk(a, b):
    return per_slice(
        lambda z: a[z].reshape(N // b, b, N // b, b).mean((1, 3), dtype=np.float32), a.shape[0], shape=(N // b, N // b)
    )


def up(a, b):
    return ndi.zoom(a, b, order=1, mode="nearest", grid_mode=True, output=np.float32)


def rep(a, b):
    return np.repeat(np.repeat(a, b, 0), b, 1)


def grow(core, dz=2, r=5):
    """2 slices and ~5 px in plane."""
    m = per_slice(lambda z: core[max(z - dz, 0) : z + dz + 1].any(0), core.shape[0], bool)
    disk = np.hypot(*np.ogrid[-r : r + 1, -r : r + 1]) <= r + 0.3
    return per_slice(lambda z: ndi.binary_dilation(m[z], disk) if m[z].any() else m[z], core.shape[0], bool)


def rim(valid):
    """Outermost imaged pixels."""
    return valid & ~ndi.binary_erosion(valid, np.ones((3, 3), bool), border_value=0)


def touching(lab, n, edge):
    """Labels that reach the lateral border of the imaged area (they go on outside it, so the size rule is waived)."""
    e = np.zeros(n + 1, bool)
    e[np.unique(np.concatenate([np.unique(lab[z][edge]) for z in range(lab.shape[0])]))] = True
    return e


def label_keep(ext, seed, vmin, edge=None):
    lab, n = ndi.label(ext, np.ones((3, 3, 3), bool))
    if n == 0:
        return ext
    size = np.bincount(lab.ravel(), minlength=n + 1)
    has = np.bincount(lab[seed], minlength=n + 1) > 0
    ok = has & ((size >= vmin) | (touching(lab, n, edge) if edge is not None else False))
    ok[0] = False
    return per_slice(lambda z: ok[lab[z]], ext.shape[0], bool)


class Gate:
    def __init__(self, s, pos, cal, local=True, kmode="local", com=None, lev="local"):
        self.t0 = time.time()
        self.s, self.pos, self.cal, self.kcom, self.klev = s, pos, cal, com, lev
        self.U, self.raw, self.valid, self.moved = load(s, pos)
        self.nz = nz = self.raw["DAPI"].shape[0]
        self.log(
            f"loaded, {100 * self.valid.mean():.0f}% of the canvas imaged"
            + (f", neighbours moved by (z y x, correlation) {self.moved}" if self.moved else "")
        )
        self.edge = rim(self.valid)
        self.edge2 = self.edge.reshape(N // 2, 2, N // 2, 2).any((1, 3))
        self.h = {
            m: np.interp(np.arange(nz), np.arange(len(cal["haze_z_" + m])), np.array(cal["haze_z_" + m], float))
            for m in CH
        }
        self.gpp = {m: cal["gpp_" + m] for m in CH}
        self.local, self.kmode = local, kmode
        self.L = {}
        self.trace = self.stash = None  # set to {} to keep the intermediate maps / what the string rules start from
        self.S = {m: gauss3(self.U[m]) for m in CH}
        if not self.valid.all():
            w = np.maximum(
                ndi.gaussian_filter(self.valid.astype(np.float32), SIG[1:], mode="nearest", truncate=3), 0.05
            )
            for m in CH:
                self.S[m] = per_slice(lambda z: self.S[m][z] / w, nz)
        self.log("smooth")

    def log(self, t):
        print(f"  {time.time() - self.t0:6.1f}s {t}", flush=True)

    # ---- 1 autofluorescent granules: bright in all three markers at the same place (rule of the earlier version)
    def lmean(self, S, keep=None, um=10.0):
        sg = um / (UM * 4)
        n4 = (N // 4, 4, N // 4, 4)
        full = self.valid.all()

        def f(z):
            b = S[z].reshape(n4)
            if keep is None and full:
                return ndi.gaussian_filter(b.mean((1, 3)), sg, mode="nearest", truncate=3)
            k = (self.valid if keep is None else keep[z] & self.valid).reshape(n4)
            return ndi.gaussian_filter((b * k).mean((1, 3)), sg, mode="nearest", truncate=3) / np.maximum(
                ndi.gaussian_filter(k.mean((1, 3), dtype=np.float32), sg, mode="nearest", truncate=3), 1e-2
            )

        return per_slice(f, self.nz, shape=(N // 4, N // 4))

    def af_ratio(self, keep=None):
        L = {m: self.lmean(self.S[m], keep) for m in M3}
        k0 = self.cal["k0"]
        out = {}
        for m in M3:

            def f(z, m=m):
                e = np.maximum(rep(L[m][z], 4), self.h[m][z])
                if m == "561-CA9":
                    e = np.maximum(e, self.h[m][z] + k0 * np.maximum(self.S["DAPI"][z] - self.h["DAPI"][z], 0))
                return self.S[m][z] / e

            out[m] = per_slice(f, self.nz)
        return out

    def granules(self, t=(3.0, 3.0, 1.25), vmin=30, halo=1.6):
        """Core: CA9 and CD144 above t x their surroundings and CD31 also raised (granules sit on the CD31 haze of
        plates 4-6, so their CD31 contrast is low). Grown by 2 slices / 5 px, and up to 4 slices / 14 px where CA9
        and CD144 are both still above halo x surroundings (the blur of large bright granules)."""
        T = dict(zip(M3, t))
        A, B, C = M3
        hit = lambda Q: per_slice(lambda z: (Q[A][z] > T[A]) & (Q[B][z] > T[B]) & (Q[C][z] > T[C]), self.nz, bool)
        first = grow(hit(self.af_ratio()))
        Q = self.af_ratio(~first)
        core = hit(Q)
        self.Q = Q
        core = label_keep(core, core, vmin)
        near = grow(core)
        far = grow(near, 2, 9)
        self.af = per_slice(lambda z: near[z] | (far[z] & (Q[A][z] > halo) & (Q[B][z] > halo)), self.nz, bool)
        self.af2 = per_slice(
            lambda z: self.af[z].reshape(N // 2, 2, N // 2, 2).all((1, 3)), self.nz, bool, (N // 2, N // 2)
        )
        self.Qaf = {
            m: blk(Q[m], 2)[self.af2] for m in M3
        }  # contrast of these voxels (half-size), for the vessels under granules (look.under)
        self.log(f"granules {self.af.mean() * 100:.2f}% of voxels")
        self.out = per_slice(lambda z: self.af[z] | ~self.valid, self.nz, bool)  # not part of any decision
        keep = (~self.out).astype(np.float32)
        den = gauss3(keep)
        for m in CH:  # decision copy without the granule voxels
            num = gauss3(per_slice(lambda z: self.U[m][z] * keep[z], self.nz))
            self.S[m] = per_slice(lambda z: num[z] / np.maximum(den[z], 0.05), self.nz)
        self.log("density without granules")

    # ---- 2 expected background
    def level_map(self, b, win=32, step=16, p=50, lo=0.7):
        """Haze around here relative to the sample's: median (or percentile p) over the tissue blocks within 73 um, all slices."""
        n = N // 16
        c = range(step // 2, n, step)
        T = self.tissue > 0

        def med(q):
            w = (slice(None), slice(max(q[0] - win, 0), q[0] + win), slice(max(q[1] - win, 0), q[1] + win))
            v = b[w][T[w]]
            return float(np.percentile(v, p)) if v.size > 2000 else np.nan

        g = np.array(pmap(med, [(y, x) for y in c for x in c])).reshape(len(c), len(c))
        k = np.isfinite(g)
        if not k.any():
            return np.ones((n, n), np.float32)
        g = g[tuple(ndi.distance_transform_edt(~k, return_distances=False, return_indices=True))]
        return up(np.clip(g, lo, 1.6), step)

    def common(self, B, um=10.0, p=50):
        """How much brighter than usual the tissue itself is: raise of CD144 and of CD31 over the sample's haze (median of the
        16-px blocks within 10 um and 3 slices: a vessel fills less than half of them), the smaller of the two, at least 1.
        """
        r = int(round(um / (UM * 16)))
        nz = self.nz
        T = self.tissue > 0
        o = []
        for m in M3[1:]:
            b = np.where(T, B[m] / self.h[m][:, None, None], 1).astype(np.float32)
            e = np.pad(b, ((1, 1), (0, 0), (0, 0)), mode="edge")
            o.append(
                per_slice(
                    lambda z: ndi.percentile_filter(e[z : z + 3], p, size=(3, 2 * r + 1, 2 * r + 1), mode="nearest")[1],
                    nz,
                    shape=b.shape[1:],
                )
            )
        return per_slice(
            lambda z: ndi.gaussian_filter(np.clip(np.minimum(o[0][z], o[1][z]), 1, 3), r / 2, mode="nearest"),
            nz,
            shape=b.shape[1:],
        )

    def expected(self):
        B = {m: blk(self.S[m], 16) for m in CH}
        nz = self.nz
        n = N // 16
        img = self.valid.reshape(n, 16, n, 16).mean((1, 3)) > 0.5
        hz = {m: self.h[m][:, None, None].astype(np.float32) for m in CH}
        T = ((sum(np.minimum(B[m] / hz[m], 1.5) for m in CH) / 4 > 0.55) & img).astype(np.float32)
        self.tissue = T
        sg = 20.0 / (UM * 16)
        self.loc = {}
        self.level = {}
        self.com = self.common(B) if self.kcom else None
        for m in CH:
            b = B[m] / hz[m]
            top = None  # this area's own haze relative to the sample's (vessel markers only:
            if m in M3[1:] and self.local and (T > 0).any():
                top = (
                    self.level_map(b) if self.klev == "local" else float(np.clip(np.median(b[T > 0]), 0.7, 1.6))
                )  # vessels fill little of it, CA9 can fill half)
            elif m == M3[0] and self.kcom == "mul":
                top = self.com
            self.level[m] = top
            f1 = hz[m] if top is None else hz[m] * top
            b = b if top is None else b / top
            c = np.clip(b, 0.5, 1.5) * T  # local mean of ordinary tissue; anything above 1.5 x haze counts as 1.5 x
            f = lambda z, c=c: (ndi.gaussian_filter(c[z], sg, mode="nearest") + 0.05) / (
                ndi.gaussian_filter(T[z], sg, mode="nearest") + 0.05
            )
            self.loc[m] = per_slice(f, nz, shape=(n, n)) * f1 if self.local else np.broadcast_to(f1, B[m].shape).copy()
            if m == M3[0] and self.kcom == "max":
                self.loc[m] = np.maximum(self.loc[m], hz[m] * self.com)
        self.free = self.loc[M3[0]]
        self.loc[M3[0]] = self.limit(B[M3[0]] / hz[M3[0]]) if self.local else self.free
        k0 = self.cal["k0"]
        b8 = {m: blk(self.S[m], 8) for m in ("DAPI", "561-CA9")}
        g = lambda x: ndi.gaussian_filter(x, (1, 3, 3), mode="nearest", truncate=3)
        D, C = b8["DAPI"], b8["561-CA9"]
        mD, mC = g(D), g(C)
        a = (g(D * C) - mD * mC) / (g(D * D) - mD * mD + 25.0)
        self.k = np.clip(a, k0, 6 * k0).astype(np.float32) if self.kmode == "local" else np.full_like(a, k0)
        self.log("expected background")

    def limit(self, b, p=25, usual=1.12, dim=1.0, lo=0.7):
        """CA9: how far the background around here may count as raised. Inside a wide CA9-positive area the local mean is raised by the signal itself, so it counts only
        as far as CD144 and CD31 are both raised here too (brighter tissue raises all three), or as CA9 is raised in the whole surrounding: its dimmest quarter of
        tissue within 73 um, times 1.12 (the usual distance to the middle). CA9 that is bright here and not around is signal, not background.
        dim < 1 (second look only): where the surroundings are dimmer than the sample's usual level, the background may go down with them, to dim x that level.
        """
        A, B, C = M3
        w = self.level_map(b, p=p, lo=lo) * usual
        f = lambda m, z: self.loc[m][z] / self.h[m][z]
        return per_slice(
            lambda z: np.minimum(
                self.free[z], self.h[A][z] * np.maximum(np.maximum(np.minimum(f(B, z), f(C, z)), 1) * dim, w)
            ),
            self.nz,
            shape=b.shape[1:],
        )

    def E(self, m, z):
        e = up(self.loc[m][z], 16)
        if m == "561-CA9":
            e = e + up(self.k[z], 8) * np.maximum(self.S["DAPI"][z] - up(self.loc["DAPI"][z], 16), 0)
        return e

    def ratio(self):
        self.R = {m: per_slice(lambda z: self.S[m][z] / self.E(m, z), self.nz) for m in M3}
        self.log("ratio")
        return self.R

    # ---- 2b vessel markers: the same count in elongated windows
    def lines(self, m, nth=12, sl=4.5, sw=1.0, off=6, half=8):
        """Photon density in elongated windows (Gaussian, sigma 4.5 x 1 px, 1 slice; 12 directions) over the expected
        background or the brighter of the two sides (0.85 um away), whichever is larger. Two windows in a row, 2.3 um
        apart, must both be bright: a vessel wall 1-3 px wide lights up both, an isolated dot only one; haze patches,
        nuclei and edges are not brighter than both of their sides.
        Returns (best direction of the weaker of the two windows, best direction of a single window)."""
        import scipy.fft as sf

        nz = self.nz
        f = per_slice(lambda z: np.where(self.out[z], self.E(m, z), self.U[m][z]), nz)

        def w(y):
            f[:, y : y + 64] = ndi.gaussian_filter1d(f[:, y : y + 64], 1.0, axis=0, mode="nearest", truncate=3)

        pmap(w, range(0, N, 64))
        H = half
        P = 32
        n = sf.next_fast_len(N + 2 * P, real=True)
        v, u = np.fft.fftfreq(n).astype(np.float32)[:, None], np.fft.rfftfreq(n).astype(np.float32)[None]
        th = np.arange(nth) * np.pi / nth
        K = [
            np.exp(
                -2
                * np.pi**2
                * (sl**2 * (u * np.cos(a) + v * np.sin(a)) ** 2 + sw**2 * (v * np.cos(a) - u * np.sin(a)) ** 2)
            ).astype(np.float32)
            for a in th
        ]
        D = [
            (
                int(round(off * np.cos(a))),
                int(round(-off * np.sin(a))),
                int(round(H * np.sin(a))),
                int(round(H * np.cos(a))),
            )
            for a in th
        ]
        M = N + 2 * H
        pair, one = np.empty((nz, N, N), np.float16), np.empty((nz, N, N), np.float16)

        def slc(z):
            F = sf.rfft2(np.pad(f[z], (P, n - N - P), mode="reflect"))
            e = np.pad(self.E(m, z), H, mode="edge")
            q2, q1 = np.zeros((N, N), np.float32), np.zeros((N, N), np.float32)
            for k, (dy, dx, ly, lx) in zip(K, D):
                L = sf.irfft2(F * k, s=(n, n))
                g = lambda y, x: L[P - H + y : P - H + y + M, P - H + x : P - H + x + M]
                r = g(0, 0) / np.maximum(np.maximum(g(dy, dx), g(-dy, -dx)), e)
                c = lambda y, x: r[H + y : H + y + N, H + x : H + x + N]
                np.maximum(q1, c(0, 0), out=q1)
                np.maximum(q2, np.minimum(c(ly, lx), c(-ly, -lx)), out=q2)
            pair[z], one[z] = q2, q1

        pmap(slc, range(nz))
        return pair, one

    def line_ratio(self):
        self.L, self.L1 = {}, {}
        for m in M3[1:]:
            self.L[m], self.L1[m] = self.lines(m)
        self.log("elongated windows")
        return self.L

    # ---- 3 gate
    def nuclei(self):
        """Voxels in nuclei: DAPI above the local haze by a third of the sample's nucleus-to-haze step."""
        step = max(self.cal["dapi_nuc"] - self.cal["dapi_haze"], 1.0)
        return per_slice(lambda z: self.S["DAPI"][z] > up(self.loc["DAPI"][z], 16) + 0.33 * step, self.nz, bool)

    def near(self, sd, um=2.0, full=True):
        """Voxels within um of a seed (worked out at half resolution in plane; full: returned at full resolution)."""
        H = (N // 2, N // 2)
        r = int(round(um / UM / 2))
        dz = int(round(um / DZ))
        nz = self.nz
        disk = np.hypot(*np.ogrid[-r : r + 1, -r : r + 1]) <= r + 0.3

        def f(z):
            a = sd[z].reshape(N // 2, 2, N // 2, 2).any((1, 3))
            return ndi.binary_dilation(a, disk) if a.any() else a

        x = per_slice(f, nz, bool, H)
        s = np.cumsum(np.concatenate([np.zeros((1,) + H, np.int16), x.astype(np.int16)]), 0)
        q = lambda z: s[min(z + dz + 1, nz)] - s[max(z - dz, 0)] > 0
        return per_slice(lambda z: rep(q(z), 2), nz, bool) if full else per_slice(q, nz, bool, H)

    def gate(self, m, t_hi, t_lo, zsig=5.0, vmin=300, nuc_max=0.5, reach=2.0, line=None):
        """Seeds R >= t_hi, extended to connected voxels with R >= t_lo no further than reach um from a seed (so that a
        vessel does not drag in the slightly brighter tissue around it)."""
        R = self.R[m]
        L, L1 = (self.L[m], self.L1[m]) if line else (None, None)

        def seed(z):
            n = up(self.loc[m][z], 16) / self.gpp[m] * NEFF  # background photons in the averaged volume
            q = (R[z] >= t_hi) & ((R[z] - 1) * np.sqrt(n) >= zsig)
            if L is not None:
                q |= (L[z] >= line[1]) & (
                    (L[z] - 1) * np.sqrt(2 * n) >= zsig
                )  # pair of elongated windows: twice the volume
            return q & ~self.out[z]

        sd = per_slice(seed, self.nz, bool)
        ext = per_slice(
            lambda z: ((R[z] >= t_lo) if L is None else (R[z] >= t_lo) | (L1[z] >= line[0])) & ~self.out[z],
            self.nz,
            bool,
        )
        if reach:
            nr = self.near(sd, reach)
            ext = per_slice(lambda z: ext[z] & nr[z], self.nz, bool)
        if self.trace is not None:
            self.trace[m] = {"seed": sd, "ext": ext}
        if m != "561-CA9" or nuc_max is None:
            return label_keep(ext, sd, vmin, self.edge)
        lab, n = ndi.label(ext, np.ones((3, 3, 3), bool))  # CA9 is a membrane protein: a piece whose
        if n == 0:  # photons lie mostly in nuclei is not signal
            self.innuc = None  # no candidate at all: nothing over nuclei to look at again
            return ext
        size = np.bincount(lab.ravel(), minlength=n + 1)
        has = np.bincount(lab[sd], minlength=n + 1) > 0
        nuc = self.nuclei()
        v = self.U[m]
        tot = sum(pmap(lambda z: np.bincount(lab[z].ravel(), v[z].ravel(), n + 1), range(self.nz)))
        ins = sum(pmap(lambda z: np.bincount(lab[z][nuc[z]], v[z][nuc[z]], n + 1), range(self.nz)))
        ok = has & ((size >= vmin) | touching(lab, n, self.edge))
        ok[0] = False
        inside = ins > nuc_max * np.maximum(tot, 1)
        far = ok & inside & (size * UM * UM * DZ >= 27)
        ok &= ~inside
        self.innuc = (
            per_slice(lambda z: far[lab[z]], self.nz, bool) if far.any() else None
        )  # looked at again (look.cells): bright cells lying over nuclei
        return per_slice(lambda z: ok[lab[z]], self.nz, bool)

    def masks(self, thr, piece=300, clean=True, share=True, again=True):
        """Final masks: seeds + extension (gate), CD144 / CD31 pieces with the colour of autofluorescence (tinted), string rules (clean, decide), CD31 on the vessels of CD144 (shared),
        second look at dim vessels and wide weak CA9 (look.py)."""
        ln = {m: (thr[m]["l_lo"], thr[m]["l_hi"]) if "l_hi" in thr[m] else None for m in M3}
        if any(ln.values()) and not self.L:
            self.line_ratio()
        K = {m: self.gate(m, thr[m]["t_hi"], thr[m]["t_lo"], vmin=piece, line=ln[m]) for m in M3}
        self.log("seeds + extension")
        if self.trace is not None:
            self.trace[M3[0]]["before"] = K[M3[0]]
        if not clean:
            return K
        self.stickiness(K[M3[0]])
        self.left, self.added = {}, {}
        self.gone, self.coloured = {}, {}
        K[M3[0]] = self.clean(M3[0], K[M3[0]], thr)
        if self.innuc is not None:
            c, lab, F = self.strings(M3[0], self.innuc, thr, r_um=0.0)
            self.left["nuclei"] = (self.innuc, np.where(c > 0, lab, 0), F, np.full(len(F["vol"]), "nuclear", object))
            self.innuc = None
            self.log("CA9 pieces in nuclei")
        for m in M3[1:]:
            d = self.tinted(m, K[m], K[M3[0]])
            a = K[m]
            self.gone[m] = round(float((self.tint["k"] * d).sum()) * 4 * UM * UM * DZ, 1)
            self.coloured[m] = (
                (a, d, self.L[m]) if d.any() else None
            )  # what goes for its colour is looked at again (look)
            if self.trace is not None:
                self.trace[m]["tint"] = per_slice(lambda z: a[z] & rep(d[z], 2), self.nz, bool)
            K[m] = self.clean(m, per_slice(lambda z: a[z] & ~rep(d[z], 2), self.nz, bool), thr)
        self.log(f"strings, colour of autofluorescence: {self.gone} um3")
        if not share:
            return K
        if not again:
            return self.shared(K)
        if self.trace is not None:
            self.trace["rules"] = dict(K)
        if self.trace is None:
            self.L = self.L1 = {}
            del self.RH, self.LH, self.SH, self.DH, self.AH
            self.tint = None  # room
        from look import second

        return second(self, K, thr)

    # ---- 3b CA9: does the tissue around here take up any antibody?
    def stickiness(self, K, cap=4.0):
        """CA9 only: CD144 excess over CA9 excess (both over the sample's background) in the kept voxels around each block of 16 x 16 px: windows of 18 um x 15 slices,
        voxels within 2 um of granules left out. CD144 counts up to 4 x background only, so that a vessel running through CA9-positive tissue does not decide.
        """
        if not hasattr(self, "RH"):
            self.half()
        m, v = M3[0], M3[1]
        n = N // 16
        nz = self.nz
        s = lambda x: x.reshape(n, 16, n, 16).sum((1, 3), dtype=np.float32)
        T = np.zeros((4, nz, n, n), np.float32)

        def f(z):
            k = K[z]
            if not k.any():
                return
            T[0, z] = s(k)
            k = k & ~rep(self.nearaf[z], 2)
            T[1, z] = s(k)
            T[2, z] = s(np.where(k, self.S[m][z] / self.h[m][z], 0))
            T[3, z] = s(np.where(k, np.minimum(self.S[v][z] / self.h[v][z], cap), 0))

        pmap(f, range(nz))
        cnt = T[0] > 0
        self.kept16 = T[0].astype(np.uint16)
        box = lambda x: ndi.uniform_filter(x.astype(np.float64), (15, 9, 9), mode="constant") * 15 * 81
        c = box(T[1])
        d = np.maximum(c, 1)
        self.stick = np.where(
            cnt & (c >= 200), np.maximum(box(T[3]) / d - 1, 0) / np.maximum(box(T[2]) / d - 1, 0.1), 0
        ).astype(np.float32)
        self.region = np.zeros(cnt.shape, np.uint8)
        self.log("CA9: how much CD144 is raised in the kept part")

    def patches(self, K, lab, F, big=6000.0, stick=0.55, top=0.85):
        """Parts of large CA9 strings in which CD144 is raised as well: connected blocks over 0.55 are cut out if 0.85 is reached somewhere in them (otherwise no holes are cut into a network)."""
        el, n = ndi.label((self.stick > stick) & (self.kept16 > 0), np.ones((3, 3, 3), bool))
        t = np.zeros(n + 1)
        if n:
            t[1:] = ndi.maximum(self.stick, el, np.arange(1, n + 1))
        cut = t[el] >= top
        large = F["vol"] > big
        self.region = np.where(cut, 2, 0).astype(np.uint8)
        return per_slice(
            lambda z: K[z] & ~(rep(cut[z], 16) & rep(large[lab[z]], 2)) if cut[z].any() else K[z], self.nz, bool
        )

    # ---- 3c vessel markers: has the kept part the colour of autofluorescence?
    def rises(self, m, K, KA=None, inner=1.0, outer=2.5):
        """How far each marker rises above its surroundings where marker m is kept (half resolution, units of the haze): mean over the kept voxels
        within about 1 um minus mean over the tissue around it within about 2.5 um (none there: the expected background). Granules are left out, CA9 is
        taken without its DAPI part and, for the vessel markers, without voxels that are CA9 signal themselves (KA). Returns the kept share and the rise of each marker.
        """
        H = N // 2
        HH = (H, H)
        nz = self.nz
        b2 = lambda a: a.reshape(H, 2, H, 2).mean((1, 3), dtype=np.float32)
        A = M3[0]
        um = lambda x: (x / DZ, x / (2 * UM), x / (2 * UM))
        ok = per_slice(lambda z: b2(~self.out[z]), nz, shape=HH)
        k = per_slice(lambda z: b2(K[z]), nz, shape=HH)
        w = per_slice(lambda z: k[z] * ok[z], nz, shape=HH)
        off = per_slice(
            lambda z: np.where(
                (ndi.maximum_filter((k[max(z - 1, 0) : z + 2] > 0).any(0).view(np.uint8), 5) > 0)
                | (rep(self.tissue[z], 8) == 0),
                0,
                ok[z],
            ),
            nz,
            shape=HH,
        )
        del ok
        wa = w if KA is None else per_slice(lambda z: w[z] * (1 - b2(KA[z])), nz, shape=HH)
        i0, ia, o0 = gauss3(w, um(inner)), gauss3(wa, um(inner)), gauss3(off, um(outer))
        r = {}
        for c in M3:
            V = per_slice(
                lambda z: b2(self.S[c][z] - (self.E(c, z) - up(self.loc[c][z], 16) if c == A else 0)) / self.h[c][z],
                nz,
                shape=HH,
            )
            q, i = (wa, ia) if c == A else (w, i0)  # density in units of the haze
            u, v = gauss3(V * q, um(inner)), gauss3(V * off, um(outer))
            del V  # nothing outside nearby (inside of a large block): the expected background counts
            r[c] = per_slice(
                lambda z: np.where(
                    i[z] >= 0.2 * i0[z],
                    u[z] / np.maximum(i[z], 1e-4)
                    - (v[z] + 0.02 * up(self.loc[c][z], 8) / self.h[c][z]) / (o0[z] + 0.02),
                    0,
                ),
                nz,
                shape=HH,
            )
            del u, v
        return k, r

    def tinted(self, m, K, KA, low=0.15, high=0.3, more=1.5, top=1.0, most=0.5):
        """Pieces of the kept CD144 / CD31 that have the colour of autofluorescence (weaker granules, the body of granule-filled cells, debris): CA9 rises
        at the same place. CD144: by 15% of its own rise or more, and more than CD31 does (from 30% on: at least 2/3 of it; from 100% on: whatever it does);
        in vessels CA9 rises by about 5%. CD31: only where CA9 rises more than CD31 itself (below that vessels in bright tissue look the same).
        A connected piece goes as a whole if more than half of it is of this kind; nothing is cut out of a piece (granules sit on many vessels).
        """
        k, r = self.rises(m, K, KA)
        f = np.maximum(r[m], 0.3)
        own, a, o = r[m], r[M3[0]] / f, r[M3[2] if m == M3[1] else M3[1]] / f
        nz = self.nz
        HH = k.shape[1:]
        on = k > 0
        bad = on & (a >= top)
        if m == M3[1]:
            bad |= on & (((a >= low) & (a >= o)) | ((a >= high) & (o <= more * a)))
        self.tint = {"k": k, "own": own, "a": a, "o": o, "bad": bad}
        lab, n = ndi.label(on, np.ones((3, 3, 3), bool))
        v = np.maximum(np.bincount(lab.ravel(), k.ravel(), n + 1), 1e-6)
        share = np.bincount(lab.ravel(), (k * bad).ravel(), n + 1) / v
        share[0] = 0
        self.tint.update(lab=lab, share=share, vol=v * 4 * UM * UM * DZ)
        drop = per_slice(lambda z: share[lab[z]] > most, nz, bool, HH)
        self.tint["drop"] = drop
        return drop

    # ---- 5 vessels that CD144 shows clearly and CD31 only weakly
    def shared(self, K, src=None, dst=None, only=None, c0=1.25, vmin=300, inner=1.0, outer=2.5, dark=0.5):
        """CD144 and CD31 sit on the same vessels, but on the strong haze of some plates CD31 stays under its line. Where a vessel is kept in CD144, CD31 is kept
        too if it is brighter there than right beside the vessel: mean over the vessel within about 1 um at least c0 x the mean of the tissue around within about
        2.5 um (in units of the expected background), CA9 (without its DAPI part) rising by less than half of that. The shape is that of the vessel in CD144, nothing
        outside it is added. The other way round (src CD31, dst CD144) only for the voxels given in only: CD31 also fills wide areas, in which the haze of CD144 would come back.
        """
        A, B, C = M3[0], src or M3[1], dst or M3[2]
        S = K[B] if only is None else only
        H = N // 2
        HH = (H, H)
        nz = self.nz
        b2 = lambda a: a.reshape(H, 2, H, 2).mean((1, 3), dtype=np.float32)
        um = lambda x: (x / DZ, x / (2 * UM), x / (2 * UM))
        k = per_slice(lambda z: b2(S[z] & ~self.out[z]), nz, shape=HH)
        if not k.any():
            return K
        any_ = per_slice(lambda z: k[z] + b2(K[C][z]) + (0 if only is None else b2(K[B][z])) > 0, nz, bool, HH)
        off = per_slice(
            lambda z: np.where(
                (ndi.maximum_filter(any_[max(z - 2, 0) : z + 3].any(0).view(np.uint8), 7) > 0)
                | (rep(self.tissue[z], 8) == 0),
                0,
                b2(~self.out[z]),
            ),
            nz,
            shape=HH,
        )
        del any_
        i0, o0 = np.maximum(gauss3(k, um(inner)), 1e-3), gauss3(off, um(outer))
        r = {}
        for c in (C, A):  # inside and beside the vessel, in units of the expected background (none beside it: 1)
            V = per_slice(
                lambda z: b2(self.S[c][z] - (self.E(c, z) - up(self.loc[c][z], 16) if c == A else 0))
                / up(self.loc[c][z], 8),
                nz,
                shape=HH,
            )
            r[c] = gauss3(V * k, um(inner)) / i0, (gauss3(V * off, um(outer)) + 0.02) / (o0 + 0.02)
            del V
        ok = (k > 0) & (r[C][0] >= c0 * r[C][1]) & (r[A][0] - r[A][1] < dark * (r[C][0] - r[C][1]))
        new = per_slice(lambda z: K[C][z] | (S[z] & rep(ok[z], 2) & ~self.out[z]), nz, bool)
        lab, n = ndi.label(new, np.ones((3, 3, 3), bool))
        fine = np.bincount(lab.ravel(), minlength=n + 1) >= vmin
        fine[np.unique(lab[K[C]])] = True
        fine[0] = False
        new = per_slice(lambda z: fine[lab[z]], nz, bool)
        if self.trace is not None:
            self.trace[C]["more"] = per_slice(lambda z: new[z] & ~K[C][z], nz, bool)
        self.owed(C, K[C], new)
        K[C] = new
        self.log(f"{C[4:]} kept on vessels of {B[4:]}: {float(self.added[C].sum()) * UM * UM * DZ:.1f} um3 more")
        return K

    def owed(self, m, a, b):
        """Voxels of the own field that marker m has (b, not a) only because the other vessel marker is kept there."""
        self.added[m] = self.added.get(m, False) | (b[CUT] & ~a[CUT])

    # ---- 4 strings of pieces: is the whole string signal?
    def half(self):
        """Half-resolution copies for the string rules."""
        H = (N // 2, N // 2)
        b2 = lambda a: a.reshape(N // 2, 2, N // 2, 2)
        self.RH = {m: blk(self.R[m], 2) for m in M3}
        self.LH = {m: blk(self.L[m].astype(np.float32), 2) for m in self.L}
        self.SH = blk(self.S["561-CA9"], 2)
        self.DH = per_slice(lambda z: b2(self.S["DAPI"][z]).mean((1, 3)) - up(self.loc["DAPI"][z], 8), self.nz, shape=H)
        self.AH = per_slice(lambda z: b2(self.af[z]).any((1, 3)), self.nz, bool, H)
        self.dropped = {}
        self.table = {}
        self.nearaf = self.near(self.af, full=False)

    def strings(self, m, K, thr, r_um=2.0, small=27.0, big=6000.0):
        """Kept pieces of marker m less than 4 um apart (each widened by 2 um) are one string; what is measured of each is listed in decide()."""
        if not hasattr(self, "RH"):
            self.half()
        nz = self.nz
        H = (N // 2, N // 2)
        vox = UM * UM * DZ
        r = int(round(r_um / UM / 2))
        dz = int(round(r_um / DZ))
        A = M3[0]
        step = max(self.cal["dapi_nuc"] - self.cal["dapi_haze"], 1.0)
        c = per_slice(lambda z: K[z].reshape(N // 2, 2, N // 2, 2).sum((1, 3), dtype=np.uint8), nz, np.uint8, H)
        x = per_slice(lambda z: ndi.maximum_filter((c[z] > 0).view(np.uint8), 2 * r + 1), nz, np.uint8, H)
        s = np.cumsum(np.concatenate([np.zeros((1,) + H, np.int16), x.astype(np.int16)]), 0)
        lab, n = ndi.label(
            per_slice(lambda z: s[min(z + dz + 1, nz)] - s[max(z - dz, 0)] > 0, nz, bool, H), np.ones((3, 3, 3), bool)
        )
        del x, s
        if n == 0:
            return c, lab, None
        F = {"vol": np.bincount(lab.ravel(), c.ravel(), n + 1) * vox, "side": np.zeros(n + 1, bool)}
        own = lab[:, PAD // 2 : (PAD + N0) // 2, PAD // 2 : (PAD + N0) // 2]
        co = c[:, PAD // 2 : (PAD + N0) // 2, PAD // 2 : (PAD + N0) // 2]
        F["own"] = np.bincount(own.ravel(), co.ravel(), n + 1) * vox
        q = np.nonzero(co)
        e = np.bincount(own[q], co[q], n + 1)
        F["at"] = np.stack(
            [np.bincount(own[q], co[q] * v.astype(np.float64), n + 1) / np.maximum(e, 1) for v in q]
        )  # centre of the part in the own field (z from 0, y x in half-size px)
        for z in range(nz):
            F["side"][np.unique(lab[z][self.edge2 & (c[z] > 0)])] = True
        lab_in = np.where(c >= 2, lab, 0)
        on = lab_in > 0
        L = lab_in[on].astype(np.int64)
        cnt = np.maximum(np.bincount(L, minlength=n + 1), 1)
        mean = lambda a: np.bincount(L, a[on], n + 1) / cnt
        B = 128
        e0, e1 = np.log(0.2), np.log(200.0)

        def pct(a, p):  # percentile of a within each string
            b = np.clip((np.log(np.maximum(a[on], 0.2)) - e0) / (e1 - e0) * B, 0, B - 1).astype(np.int64)
            h = np.bincount(L * B + b, minlength=(n + 1) * B).reshape(n + 1, B).cumsum(1)
            return np.exp(e0 + ((h < p * h[:, -1:]).sum(1) + 0.5) / B * (e1 - e0))

        F["mean"] = np.stack([mean(self.RH[k]) for k in M3])
        F["med"] = np.stack([pct(self.RH[k], 0.5) for k in M3])
        F["nearaf"] = mean(self.nearaf.astype(np.float32))
        F["dna"] = np.stack([mean((self.DH > f * step).astype(np.float32)) for f in (0.2, 0.5, 1.0, 2.0)])
        ob = ndi.find_objects(lab_in, n)
        F["ball"], F["fill"] = np.zeros(n + 1), np.full(n + 1, np.inf)
        disk = np.hypot(*np.ogrid[-2:3, -2:3])
        el = np.stack([disk <= 1.2, disk <= 2.3, disk <= 1.2])

        def plump(
            i,
        ):  # largest ball inside the string (closed over gaps of 1 - 2 px): its radius, and the string's volume in units of that ball
            o = ob[i - 1]
            a = np.pad(lab_in[o] == i, ((2, 2), (3, 3), (3, 3)))
            a = np.pad(ndi.binary_closing(a, el)[2:-2], ((1, 1), (0, 0), (0, 0)))
            if o[0].start == 0:
                a = np.concatenate([np.repeat(a[1:2], 14, 0), a[1:]])  # cut by the section surface: goes on
            if o[0].stop == nz:
                a = np.concatenate([a[:-1], np.repeat(a[-2:-1], 14, 0)])
            F["ball"][i] = rin = float(ndi.distance_transform_edt(a, sampling=(DZ, 2 * UM, 2 * UM)).max())
            F["fill"][i] = a.sum() * 4 * vox / (4 / 3 * np.pi * max(rin, 0.1) ** 3)

        if m != A:
            top = np.maximum(1 - 5.0 / (4 * vox) / cnt, 0.5)[:, None]  # rank of the brightest 5 um3
            F["q"] = np.stack([pct(self.RH[k], top) / thr[k]["t_hi"] for k in M3[1:]])
            F["l"] = np.stack([pct(self.LH[k], top) / thr[k]["l_hi"] for k in M3[1:]]) if self.LH else 0 * F["q"]
            pmap(
                plump,
                [
                    i
                    for i in range(1, n + 1)
                    if ob[i - 1] is not None and small <= F["vol"][i] <= big and F["dna"][1][i] >= 0.7
                ],
            )
        else:
            k, rise = self.rises(m, K)
            F["area"] = mean(per_slice(lambda z: rep(self.stick[z] > 0.55, 8), nz, bool, H).astype(np.float32))
            w = np.maximum(np.bincount(L, k[on], n + 1), 1e-6)
            F["rise"] = np.stack([np.bincount(L, (k * rise[j])[on], n + 1) / w for j in M3])
            del k, rise
            F.update({j: np.zeros(n + 1) for j in ("n_in", "n_out", "s_in", "s_out", "core", "touch")})
            k5 = int(round(5.0 / (4 * vox)))
            top5 = lambda v: (
                float(np.partition(v, -max(k5, v.size // 33))[-max(k5, v.size // 33)]) if v.size > k5 else 0.0
            )  # density reached by the brightest 5 um3 (3% of large strings)

            def nuclear(i):
                o = ob[i - 1]
                w = (
                    slice(max(o[0].start - 2, 0), o[0].stop + 2),
                    slice(max(o[1].start - 4, 0), o[1].stop + 4),
                    slice(max(o[2].start - 4, 0), o[2].stop + 4),
                )
                a = lab_in[w] == i
                dna = self.DH[w] > 0.2 * step
                S = self.SH[w]  # pale nuclei count as nuclei here
                inn = (ndi.maximum_filter(a.view(np.uint8), (5, 9, 9)) > 0) & dna & ~self.AH[w]
                out = a & ~dna
                F["n_in"][i], F["n_out"][i] = inn.sum(), out.sum()
                F["s_in"][i] = S[inn].mean() if inn.any() else 0
                F["s_out"][i] = S[out].mean() if out.any() else 0
                F["core"][i] = top5(self.RH[m][w][out]) / thr[m]["t_hi"]
                F["touch"][i] = (a & dna).sum() / a.sum()
                plump(i)

            pmap(nuclear, [i for i in range(1, n + 1) if ob[i - 1] is not None and small / 4 <= F["vol"][i] <= big])
        return c, lab, F

    def clean(self, m, K, thr):
        """Drop the strings that decide() names."""
        c, lab, F = self.strings(m, K, thr)
        nz = self.nz
        H = (N // 2, N // 2)
        if self.stash is not None:
            h = (slice(None),) + (slice(PAD // 2, (PAD + N0) // 2),) * 2
            self.stash[m] = (np.packbits(K[CUT]), np.where(c[h] > 0, lab[h], 0).astype(np.uint32))
        if F is None:
            return K
        why = decide(m, F)
        self.left[m] = (K, np.where(c > 0, lab, 0), F, why)
        self.table[m] = {**F, "why": np.array([DROP.index(k) for k in why], np.uint8)}
        self.dropped[m] = {
            k: [int(((why == k) & (F["vol"] > 0)).sum()), round(float(F["vol"][why == k].sum()), 1)] for k in DROP
        }
        if m in getattr(self, "gone", {}):
            self.dropped[m]["colour"] = [0, self.gone[m]]
        if self.trace is not None:
            code = self.table[m]["why"]
            self.trace.setdefault(m, {}).update(
                why=per_slice(lambda z: code[lab[z]], nz, np.uint8, H),
                lab=np.where(c > 0, lab, 0),
                vol=F["vol"],
                code=code,
                side=F["side"],
                F=F,
            )
        ok = why == ""
        ok[0] = False
        K = per_slice(lambda z: K[z] & rep(ok[lab[z]], 2), nz, bool)
        return self.patches(K, lab, F) if m == M3[0] else K


def decide(
    m,
    F,
    small=27.0,
    border=6.8,
    peak=1.5,
    thin=1.0,
    both=1.6,
    most=500.0,
    glow=3.0,
    rmin=1.5,
    fill=8.0,
    spec=0.35,
    big=6000.0,
    half=0.5,
    cell=2000.0,
    touch=0.2,
    same=1.1,
    sure=1.2,
    also=(0.2, 0.3),
    round_=5.0,
    void=0.5,
    whole=300.0,
    clear=0.45,
    halo=0.85,
    tied=0.5,
    full=3.0,
):
    """Which strings are dropped, and why:
      small    under 27 um3 (3 x 3 x 3 um); 6.8 um3 if the string leaves the field sideways
      dim      CD144 / CD31: brightest 5 um3 of the string under 1.5 x the seed level in round windows and under 1 x in elongated ones, in this vessel marker and
               in the other one (whole cells, nuclei and haze patches are evenly dim and not lines; vessels have a bright core or are thin lines). Kept all the
               same if both markers show a weak line there: their two elongated scores add up to 1.6 or more, 5 um3 reach the seed level in round windows
               (borders between loose cells do not), the string is under 500 um3 and CA9 is not raised (under 2 x, else granules)
      glow     lies within 2 um of autofluorescent granules. CD144 / CD31: 70% of it, and all three markers are raised to 3 x the expected background or more.
               CA9: 85% of it, and CD144 or CD31 is raised as well, by half of the CA9 excess or more, over the background and over the direct surroundings
      nuclear  CA9: brighter in the touching nuclei than outside them (a membrane protein leaves nuclei dark); not if its brightest 5 um3 (3% if larger) outside
               nuclei reach 1.5 x the seed level and it is larger than a cell (2000 um3) or hardly touches nuclei (under 20% of it), and not if the nuclei are
               brighter by less than 10% (light from above and below) and those 5 um3 outside nuclei reach 1.2 x the seed level (very bright rings)
      sticky   CA9: the cell takes up any antibody: CD144 is raised in it by 35% of the CA9 excess or more over the background, and CD144 or CD31 also over the
               direct surroundings (within 2.5 um), by 35% or more of what CA9 rises there. Strings over 6000 um3: 45% in both, or more than half of the string
               lies where CD144 is raised by 55% of the CA9 excess or more (stickiness)
      solid    CA9: a filled ball rather than a sheet (the largest ball that fits in takes 1/8 of the string or more) in which CD144 or CD31 is raised as well (by
               20% of the CA9 excess or more over the background and by 30% or more over the direct surroundings; 20% if the ball takes 1/5 of the string or more), or which lies outside the tissue (CD144 and CD31 half of the background or less). A filled ball bright in CA9 alone is a CA9-positive cell and stays if it is as
               large as one (300 um3); smaller ones are clumps of antibody. Over 2000 um3 it is larger than any nucleus or clump: only the sticky rule applies, unless it is one big round
               cell (the ball takes 1/3 of the string or more). CD144 / CD31: a filled ball of which 80% or more is bright in DAPI too (a foreign particle;
               vessels lie around nuclei, not in them)
    The other CA9 rules leave strings over 6000 um3 alone (connected networks)."""
    v = F["vol"]
    why = np.full(len(v), "", object)
    why[v < np.where(F["side"], border, small)] = "small"

    def drop(k, w):
        why[(why == "") & w] = k

    if m != M3[0]:
        q, l = F["q"].max(0), F["l"].max(0)
        two = (F["l"].sum(0) >= both) & (q >= 1) & (v <= most) & (F["mean"][0] < 2)
        drop("dim", (q < peak) & (l < thin) & ~two)
        drop("glow", (F["nearaf"] >= 0.7) & (F["mean"].min(0) >= glow))
        drop("solid", (F["dna"][1] >= 0.8) & (F["ball"] > rmin) & (F["fill"] < fill))
    else:
        do = v <= big
        x = np.maximum(F["mean"][0] - 1, 0.1)
        u = np.maximum(F["med"][1:] - 1, 0) / x
        w = F["rise"][1:] / np.maximum(
            F["rise"][0], 0.1
        )  # CD144, CD31 relative to CA9: over the background, over the surroundings
        drop(
            "nuclear",
            do
            & (F["n_in"] >= 60)
            & ((F["n_out"] < 60) | (F["s_in"] >= F["s_out"]))
            & ((F["core"] < peak) | ((v < cell) & (F["touch"] >= touch)))
            & ((F["n_out"] < 60) | (F["s_in"] >= same * F["s_out"]) | (F["core"] < sure)),
        )
        drop(
            "sticky",
            np.where(
                do, (u[0] >= spec) & (w.max(0) >= spec), (F["area"] > half) | (u[0] >= clear) & (w.max(0) >= clear)
            ),
        )
        drop("glow", do & (F["nearaf"] >= halo) & ((u >= tied) & (w >= tied)).any(0))
        alone = (
            ~((u >= also[0]) & (w >= np.where(F["fill"] < round_, also[0], also[1]))).any(0)
            & (F["med"][1:].sum(0) >= 2 * void)
            & (v >= whole)
        )
        drop("solid", ((v <= cell) | do & (F["fill"] < full)) & ~alone & (F["ball"] > rmin) & (F["fill"] < fill))
    return why
