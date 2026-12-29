"""Second look at what the rules in gate.py leave out although it is signal: dim vessels and wide areas of weak CA9. Called at the end of Gate.masks; it only adds, with one exception (net).

  1 CD144  a string dropped as "dim" comes back if it is built like a vessel: finely structured (score144), or a long line
    net    the other way round: a string that passed the "dim" rule only just goes if it is built like the outlines of cells or like the glow of granules: low score144 (score31, weaker long
           windows), its lines run in all directions (SNET, SNET31, from 256 strings of CD144 and 112 of CD31 judged by eye); CD31 along kept CD144 stays, and CD31 that stands out clearly more than CA9 and CD144
  2 CD31   on the vessels of CD144 as before (Gate.shared); a "dim" string comes back if it lies along kept CD144; in samples with a strong CD31 haze also on its own, by score31
  3 CD144  on short CD31 strings on which CD144 stands out clearly too but is not kept so far (Gate.shared the other way round, on these strings only)
  4 CA9    wide weak areas: CA9 is raised and finely structured, CD144 and CD31 are not (areas)

The scores are logistic regressions on strings judged by eye (three batches from fields already seen). "Fine structure" is the contrast of the density at 0.2 um against its mean over 0.7 um,
beyond photon noise: antibody on membranes is made of fine specks, haze and brighter tissue are smooth. u: its usual level in the tissue of the sample (CA9, CD144, CD31)."""

import numpy as np, scipy.fft as sf
from scipy import ndimage as ndi, sparse
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.spatial import cKDTree
from gate import *

SF, SW = (0.7, 1.0, 1.0), (1.5, 5.0, 5.0)
NF = (4 * np.pi) ** 1.5 * SF[0] * SF[1] * SF[2]
VOX = UM * UM * DZ
S144 = dict(c=-3.004, fine=3.016, with_ca9=-7.8, line=5.646, peak_ca9=-1.219, granules=-3.731, length=1.493)
S31 = dict(c=1.433, with_ca9=-5.939, slim=2.162, granules=-4.312, spread144=2.075, line144=1.908)
NAMES = "own d144 d31 dca c1a c2a cv144 f144 fca eca s144 R144 length dark along".split()
SCA9 = dict(c=-5.473, fine=4.767, bright=4.425, granules=-3.079, with144=-3.875)
SROW = dict(
    c=5.875, peak=0.473, strong=6.842, base=3.162, share=-6.342, e_ca9=-4.369, dz=2.455, dark=-16.255, slim=0.970
)
SNET = dict(c=-2.94, score144=0.81, along=5.81)
SNET31 = dict(c=-0.42, score31=0.56, along=5.30, line=6.29)
lg = lambda v, lo: np.log(np.maximum(v, lo))
up2 = lambda a: np.repeat(np.repeat(a, 2, 1), 2, 2)
up_any = lambda a: a.reshape(a.shape[0], a.shape[1] // 2, 2, a.shape[2] // 2, 2).any((2, 4))


def noise():
    """Share of the photon noise that is left in density at 0.2 um minus its mean over 0.7 um."""
    d = np.zeros((21, 81, 81))
    d[10, 40, 40] = 1
    g = lambda a, s: ndi.gaussian_filter(a, s, mode="constant", truncate=3)
    k = g(d, SF)
    return float(((k - g(k, SW)) ** 2).sum())


CN = noise()


def length(p, gap=2.5, cell=1.0):
    """Longest shortest way (um) through the points p (um), gaps up to gap, on 1-um cells."""
    q = np.unique(np.floor(p / cell).astype(np.int32), axis=0)
    c = q * cell + cell / 2
    if len(c) > 4000:
        c = c[np.random.default_rng(0).choice(len(c), 4000, replace=False)]
    e = cKDTree(c).query_pairs(gap, output_type="ndarray") if len(c) > 1 else []
    if not len(e):
        return 1.0
    w = np.linalg.norm(c[e[:, 0]] - c[e[:, 1]], axis=1)
    g = sparse.coo_matrix((w**1.5, (e[:, 0], e[:, 1])), shape=(len(c),) * 2).tocsr()
    n, l = connected_components(g, directed=False)
    s = int(np.nonzero(l == np.argmax(np.bincount(l)))[0][0])
    d = dijkstra(g, directed=False, indices=s)
    d[~np.isfinite(d)] = -1
    a = int(np.argmax(d))
    d, pr = dijkstra(g, directed=False, indices=a, return_predecessors=True)
    d[~np.isfinite(d)] = -1
    z = int(np.argmax(d))
    L = 0.0
    while z != a and pr[z] >= 0:
        L += float(np.linalg.norm(c[z] - c[pr[z]]))
        z = int(pr[z])
    return L


class Look:
    """The own field with a margin of 128 px (if there is one), density at 0.2 um (F) and its mean over 0.7 um (P)."""

    def __init__(self, g, margin=128):
        W = min(margin, PAD)
        c = slice(PAD - W, PAD + N0 + W)
        self.g, self.c, self.n, self.nz = g, c, N0 + 2 * W, g.nz
        cut = lambda k: (slice(None),) + (slice(c.start // k, c.stop // k),) * 2
        self.C, self.H, self.B = cut(1), cut(2), cut(16)
        self.sh = (self.n, self.n)
        self.free = ~g.out[self.C]
        keep = self.free.astype(np.float32)
        den = gauss3(keep, SF)
        self.F, self.P = {}, {}
        for m in M3:
            v = gauss3(self.each(lambda z: g.U[m][z][c, c] * keep[z]), SF)
            self.F[m] = self.each(lambda z: np.where(den[z] > 0.5, v[z] / np.maximum(den[z], 0.05), g.S[m][z][c, c]))
            self.P[m] = gauss3(self.F[m], SW)
        self.E = {m: self.each(lambda z: g.E(m, z)[c, c]) for m in M3}
        n2 = self.n // 2
        self.tis = self.each(lambda z: rep(g.tissue[self.B][z] > 0, 8) & self.free[z][::2, ::2], bool, (n2, n2))
        self.lines, self.base, self.dots, self.dbase = {}, {}, {}, {}

    def each(self, f, dtype=np.float32, shape=None):
        return per_slice(f, self.nz, dtype, shape or self.sh)

    def longs(self, m, nth=24, sl=5.3, sw=1.0, off=3, half=12, sz=1.5):
        """Two elongated windows in a row (sigma 1.5 x 0.28 um, 6.8 um apart, 24 directions, half-size): the weaker of the two over the expected background or the brighter of its two sides.
        self.base: what background reaches by chance (99.9th percentile of the tissue in blocks of 36 um x 15 slices, median block).
        """
        g, c, H, nz = self.g, self.c, self.n // 2, self.nz
        b2 = lambda a: a.reshape(H, 2, H, 2).mean((1, 3), dtype=np.float32)
        f = self.each(lambda z: b2(np.where(self.free[z], g.U[m][z][c, c], self.E[m][z])), shape=(H, H))
        D = np.empty_like(f)

        def w(y):
            D[:, y : y + 64] = ndi.gaussian_filter1d(f[:, y : y + 64], sz, axis=0, mode="nearest", truncate=3)

        pmap(w, range(0, H, 64))
        P = 32
        n = sf.next_fast_len(H + 2 * P, real=True)
        v, u = np.fft.fftfreq(n).astype(np.float32)[:, None], np.fft.rfftfreq(n).astype(np.float32)[None]
        th = np.arange(nth) * np.pi / nth
        M = H + 2 * half
        K = [
            np.exp(
                -2
                * np.pi**2
                * (sl**2 * (u * np.cos(a) + v * np.sin(a)) ** 2 + sw**2 * (v * np.cos(a) - u * np.sin(a)) ** 2)
            ).astype(np.float32)
            for a in th
        ]
        T = [
            (
                int(round(off * np.cos(a))),
                int(round(-off * np.sin(a))),
                int(round(half * np.sin(a))),
                int(round(half * np.cos(a))),
            )
            for a in th
        ]

        def slc(z):
            F = sf.rfft2(np.pad(D[z], (P, n - H - P), mode="reflect"))
            e = np.pad(b2(self.E[m][z]), half, mode="edge")
            best = np.zeros((H, H), np.float32)
            for k, (dy, dx, ly, lx) in zip(K, T):
                L = sf.irfft2(F * k, s=(n, n))
                s = lambda y, x: L[P - half + y : P - half + y + M, P - half + x : P - half + x + M]
                r = s(0, 0) / np.maximum(np.maximum(s(dy, dx), s(-dy, -dx)), e)
                q = lambda y, x: r[half + y : half + y + H, half + x : half + x + H]
                np.maximum(best, np.minimum(q(ly, lx), q(-ly, -lx)), out=best)
            return best

        a = self.lines[m] = self.each(slc, np.float16, (H, H))
        t = self.tis
        blocks = [
            (slice(z, z + 15), slice(y, y + 128), slice(x, x + 128))
            for z in range(0, nz - 14, 15)
            for y in range(0, H, 128)
            for x in range(0, H, 128)
        ]
        r = [
            v
            for v in pmap(
                lambda b: np.percentile(a[b][t[b]].astype(np.float32), 99.9) if t[b].sum() > 20000 else None, blocks
            )
            if v is not None
        ]
        self.base[m] = float(np.median(r)) if r else 1.25

    def specks(
        self, m, sfine=(0.8, 0.75, 0.75), least=(1.0, 3.6), cap=3.0, nth=24, sl=5.3, sw=1.2, off=4, half=12, sz=1.5
    ):
        """Antibody on a faint vessel is a row of bright specks (cell junctions). Specks: density at 0.15 um less its mean over 0.7 um, over 1 x the expected background and 3.6 x the photon noise, counted up to 3 x
        more. Two long windows in a row (as in longs) on them: the weaker of the two less the brighter side. self.dbase: what background reaches by chance (99.9th percentile, median block).
        """
        g, c, H, nz = self.g, self.c, self.n // 2, self.nz
        keep = self.free.astype(np.float32)
        den = gauss3(keep, sfine)
        f = gauss3(self.each(lambda z: g.U[m][z][c, c] * keep[z]), sfine)
        nf = (4 * np.pi) ** 1.5 * sfine[0] * sfine[1] * sfine[2]
        P_, E_ = self.P[m], self.E[m]
        b2 = lambda a: a.reshape(H, 2, H, 2).mean((1, 3), dtype=np.float32)

        def spot(z):
            v = np.where(den[z] > 0.5, f[z] / np.maximum(den[z], 0.05), self.F[m][z])
            c_ = nf / g.gpp[m]
            sig = np.sqrt(np.maximum(v, 0) * c_ + 0.375) - np.sqrt(
                np.maximum(P_[z], 0.5 * E_[z]) * c_ + 0.375
            )  # half the number of standard deviations, right for few photons too
            return b2(np.clip((v - P_[z]) / E_[z] - least[0], 0, cap) * (sig > 0.5 * least[1]) * self.free[z])

        D = self.each(spot, shape=(H, H))
        self.hits = D > 0
        D = ndi.gaussian_filter1d(D, sz, axis=0, mode="nearest", truncate=3)
        P = 32
        n = sf.next_fast_len(H + 2 * P, real=True)
        v, u = np.fft.fftfreq(n).astype(np.float32)[:, None], np.fft.rfftfreq(n).astype(np.float32)[None]
        th = np.arange(nth) * np.pi / nth
        M = H + 2 * half
        K = [
            np.exp(
                -2
                * np.pi**2
                * (sl**2 * (u * np.cos(a) + v * np.sin(a)) ** 2 + sw**2 * (v * np.cos(a) - u * np.sin(a)) ** 2)
            ).astype(np.float32)
            for a in th
        ]
        T = [
            (
                int(round(off * np.cos(a))),
                int(round(-off * np.sin(a))),
                int(round(half * np.sin(a))),
                int(round(half * np.cos(a))),
            )
            for a in th
        ]

        def slc(z):
            F = sf.rfft2(np.pad(D[z], (P, n - H - P), mode="reflect"))
            best = np.zeros((H, H), np.float32)
            for k, (dy, dx, ly, lx) in zip(K, T):
                L = sf.irfft2(F * k, s=(n, n))
                s = lambda y, x: L[P - half + y : P - half + y + M, P - half + x : P - half + x + M]
                r = s(0, 0) - np.maximum(s(dy, dx), s(-dy, -dx))
                q = lambda y, x: r[half + y : half + y + H, half + x : half + x + H]
                np.maximum(best, np.minimum(q(ly, lx), q(-ly, -lx)), out=best)
            return best

        a = self.dots[m] = self.each(slc, np.float16, (H, H))
        t = self.tis
        blocks = [
            (slice(z, z + 15), slice(y, y + 128), slice(x, x + 128))
            for z in range(0, nz - 14, 15)
            for y in range(0, H, 128)
            for x in range(0, H, 128)
        ]
        r = [
            v
            for v in pmap(
                lambda b: np.percentile(a[b][t[b]].astype(np.float32), 99.9) if t[b].sum() > 20000 else None, blocks
            )
            if v is not None
        ]
        self.dbase[m] = max(float(np.median(r)) if r else 0.05, 0.005)
        self.spot = D

    def rows(self, m, least=10.0):
        """Rows of specks of marker m: connected places of self.dots over what background reaches by chance, 10 um long or more. Labels (half-size) and per row: length; 90th percentile and brightest 2 um3 of the
        windows over that level, their median (strong); dz: how deep it reaches (um); e_ca9: CA9 over the expected background; rise of the marker itself and of CA9 over the tissue beside (in units of the expected background); share: how much of the fine pattern it shares with CA9; near granules; dark: holes and granules within 2.4 um
        """
        g, F, P, E = self.g, self.F, self.P, self.E
        A = M3[0]
        H = self.n // 2
        a, base = self.dots[m], self.dbase[m]
        lab, n = ndi.label(self.each(lambda z: a[z] >= base, bool, (H, H)), np.ones((3, 3, 3), bool))
        vol = np.bincount(lab.ravel(), minlength=n + 1) * 4 * VOX
        vol[0] = 0
        ob = ndi.find_objects(lab)
        NN = "length p90 top strong rise rise_ca9 e_ca9 share nearaf dark dz vol own".split()
        out = np.full((n + 1, len(NN)), np.nan, np.float32)
        near = g.nearaf[self.H]
        e_ = (self.n - N0) // 4
        m2 = lambda f, w: (lambda b: b.reshape(b.shape[0], b.shape[1] // 2, 2, b.shape[2] // 2, 2).mean((2, 4)))(
            f[w[0], w[1].start * 2 : w[1].stop * 2, w[2].start * 2 : w[2].stop * 2].astype(np.float32)
        )

        def one(i):
            o = ob[i - 1]
            p = np.argwhere(lab[o] == i)
            ln = length(p * [DZ, 2 * UM, 2 * UM])
            if ln < least:
                return
            w = tuple(slice(max(e.start - r, 0), min(e.stop + r, t)) for e, r, t in zip(o, (4, 12, 12), lab.shape))
            c = lab[w] == i
            fr = m2(self.free, w) == 1
            band = ndi.binary_dilation(c, np.ones((3, 3, 3), bool)) & fr
            d = ndi.distance_transform_edt(~c, sampling=(DZ, 2 * UM, 2 * UM))
            ring = (d > 0.9) & (d < 2.4) & fr
            if band.sum() < 30 or ring.sum() < 100:
                return
            r = a[w][c].astype(np.float32) / base
            nt = min(max(int(2 / (4 * VOX)), 10), r.size)
            rise = {}
            for j in (m, A):
                v, e = m2(F[j], w), m2(E[j], w)
                rise[j] = float(v[band].mean() - v[ring].mean()) / float(e[band].mean())
                ea = float(v[band].mean() / e[band].mean())
            full = (w[0], slice(w[1].start * 2, w[1].stop * 2), slice(w[2].start * 2, w[2].stop * 2))
            wide = up2(ndi.binary_dilation(c, np.ones((3, 5, 5), bool))) & self.free[full]
            x, y = ((F[j][full] - P[j][full])[wide] for j in (m, A))
            px, py = (float(P[j][full][wide].mean()) for j in (m, A))
            vx, vy = (
                max(float(q.var()) - g.gpp[j] * b * CN, 0) / max(b, 0.1) ** 2 for q, j, b in ((x, m, px), (y, A, py))
            )
            cv = max(float(np.cov(x, y)[0, 1]) / max(px * py, 0.01), 0)
            zi = p + [o[0].start, o[1].start, o[2].start]
            ins = ((zi[:, 1] >= e_) & (zi[:, 1] < H - e_) & (zi[:, 2] >= e_) & (zi[:, 2] < H - e_)).mean()
            far = d < 2.4
            out[i] = (
                ln,
                np.percentile(r, 90),
                np.partition(r, -nt)[-nt],
                np.median(r),
                rise[m],
                rise[A],
                ea,
                np.sqrt(cv / max(np.sqrt(vx * vy), 1e-3)),
                near[w][c].mean(),
                (far & ~(fr & self.tis[w])).sum() / max(far.sum(), 1),
                (o[0].stop - o[0].start) * DZ,
                vol[i],
                ins,
            )

        pmap(one, [int(i) for i in np.nonzero(vol >= 2)[0]])
        return lab, dict(zip(NN, out.T))

    def measure(self, m, K, lab, ids):
        """What is measured of the strings ids of marker m (K: kept voxels before the string rules, lab: half-size labels), over the part in view:
        own volume; d: fine structure / density in the widened string (beyond photon noise), c1a, c2a: how much of it CD144, CD31 share with CA9; cv144: spread of CD144; f: brightest 0.7 um3 over the
        expected background; eca: mean of CA9 over it; s144: CD144 over the tissue right beside the string; R144: long windows of CD144, 1 = what background reaches; length of the line in the own marker; dark: how much of its surroundings (0.6 - 2.2 um) is hole; along: do its lines run the same way (1) or in all directions like the outlines of cells (0)
        """
        A, B, C = M3
        g, F, P, E = self.g, self.F, self.P, self.E
        lab = lab[self.H]
        K = K[self.C]
        ob = ndi.find_objects(lab)
        L1, L0 = self.lines[B], self.lines[m]
        out = np.full((max(len(ob), int(max(ids, default=0))) + 1, len(NAMES)), np.nan, np.float32)

        def one(i):
            o = ob[i - 1]
            b = tuple(slice(max(s.start - p, 0), s.stop + p) for s, p in zip(o, (3, 10, 10)))
            full = (b[0], slice(b[1].start * 2, b[1].stop * 2), slice(b[2].start * 2, b[2].stop * 2))
            a = lab[b] == i
            fr = self.free[full]
            k = up2(a) & K[full]
            own = k.sum() * VOX
            if own < 25:
                return
            wide = up2(ndi.binary_dilation(a, np.ones((3, 5, 5), bool))) & fr
            dist = ndi.distance_transform_edt(~(lab[b] > 0), sampling=(DZ, 2 * UM, 2 * UM))
            rim = (dist > 0.6) & (dist < 2.2)
            ring = up2(rim & self.tis[b]) & fr
            dark = float((rim & ~self.tis[b] & up_any(fr)).sum()) / max(int(rim.sum()), 1)
            f = {c: F[c][full] for c in M3}
            mu = {c: float(f[c][k].mean()) for c in M3}
            bg = {c: float(P[c][full][wide].mean()) for c in M3}
            hp = {c: f[c][wide] - P[c][full][wide] for c in M3}
            root = lambda v: float(np.sign(v) * np.sqrt(abs(v)))
            cc = lambda x, y: root(np.cov(hp[x], hp[y])[0, 1] / max(bg[x] * bg[y], 0.01))
            d = {c: float(np.sqrt(max(hp[c].var() - g.gpp[c] * bg[c] * CN, 0)) / max(bg[c], 0.1)) for c in M3}
            n1 = min(max(int(0.7 / VOX), 20), int(k.sum()))
            top = lambda c: float(np.partition(f[c][k] / E[c][full][k], -n1)[-n1])
            n5 = min(180, int(a.sum()))
            far = float(np.partition(L1[b][a].astype(np.float32), -n5)[-n5])
            im = ndi.gaussian_filter(
                f[m][o[0].start - b[0].start : o[0].stop - b[0].start]
                .reshape(o[0].stop - o[0].start, a.shape[1], 2, a.shape[2], 2)
                .mean((2, 4))
                .max(0),
                1.0,
            )
            gy, gx = np.gradient(im)
            t = [ndi.gaussian_filter(x, 1.5)[a.any(0)] for x in (gx * gx, gy * gy, gx * gy)]
            along = float(
                np.hypot((t[0] - t[1]).sum(), 2 * t[2].sum()) / max(np.hypot(t[0] - t[1], 2 * t[2]).sum(), 1e-6)
            )
            p = np.argwhere(a & (L0[b] >= 1 + 0.8 * (self.base[m] - 1)))
            s = mu[B] / max(float(f[B][ring].mean()), 0.05) if ring.sum() > 200 else np.nan
            out[i] = (
                own,
                d[B],
                d[C],
                d[A],
                cc(B, A),
                cc(C, A),
                float(np.sqrt(max(f[B][k].var() - g.gpp[B] * mu[B] / NF, 0)) / mu[B]),
                top(B),
                top(A),
                mu[A] / float(E[A][full][k].mean()),
                s,
                (far - 1) / max(self.base[B] - 1, 0.03),
                length(p * [DZ, 2 * UM, 2 * UM]) if len(p) > 3 else 0.0,
                dark,
                along,
            )

        pmap(one, [int(i) for i in ids if 0 < i <= len(ob) and ob[i - 1] is not None])
        return dict(zip(NAMES, out.T))

    # ---- CA9: weak over a wide area
    def ratio(self, dim):
        """CA9 over the expected background, where that may go down with dim surroundings (Gate.limit)."""
        g, A, c = self.g, M3[0], self.c
        keep = g.loc[A]
        g.loc[A] = g.limit(blk(g.S[A], 16) / np.asarray(g.h[A], np.float32)[:, None, None], dim=dim, lo=0.5)
        R = self.each(lambda z: g.S[A][z][c, c] / g.E(A, z)[c, c])
        g.loc[A] = keep
        return R

    def areas(
        self,
        K,
        u,
        seed=None,
        r=(1.3, 1.15),
        fine=(2.0, 1.6),
        beyond=(1.4, 1.2),
        nuc=(1.2, 1.3),
        other=(0.6, 0.8),
        size=400.0,
        alone=(6000.0, 1500.0),
        own=(1.6, 0.2),
        low=1.4,
        near=0.65,
        vmin=300,
        dim=0.6,
    ):
        """In windows of 2.5 um (blocks of 16 px, voxels in and around nuclei left out where there are others): CA9 over the expected background by 30% or more (15% at the rim of an area), its fine
        structure 2 (1.6) x the usual one and more than that of CD144 and CD31, and 1.4 (1.2) x what the brightness of CA9 alone would give; nuclei not brighter than their surroundings by 20% (30%), CD144 or
        CD31 raised by less than 60% (80%) of what CA9 is. An area needs 400 um3 of such windows, and if no CA9 is kept in it so far (under 2% of its volume) 1500 um3 of them and
        6000 um3 in all; the fine structure of a smaller one has to be 1.6 x that of CD144 and of CD31, unless a fifth of it is kept already. dim: background follows dim surroundings (Gate.limit). In it voxels at 1.4 x
        the expected background or more are kept; where stronger CA9 is kept around (about 8 um), they have to reach 65% of its mean, so that the glow between bright cells stays out.
        """
        g, nz, b = self.g, self.nz, self.n // 8
        A, B, C = M3
        f8 = lambda a: a.reshape(b, 8, b, 8).mean((1, 3), dtype=np.float32)
        s = (3.0, 2.5 / (8 * UM), 2.5 / (8 * UM))
        sm = lambda a: ndi.gaussian_filter(a.astype(np.float32), s, mode="nearest", truncate=3)
        t8 = np.repeat(np.repeat(g.tissue[self.B] > 0, 2, 1), 2, 2)
        free = self.free
        m8 = lambda f: sm(self.each(lambda z: f8(f(z).astype(np.float32)) * t8[z], shape=(b, b)))
        w = np.maximum(m8(lambda z: free[z]), 1e-3)
        half = lambda a: a.reshape(nz, b // 2, 2, b // 2, 2).mean((2, 4), dtype=np.float32)
        nu = g.nuclei()[self.C]
        h2_ = self.n // 2
        disk = np.hypot(*np.ogrid[-2:3, -2:3]) <= 2.3
        n2 = self.each(lambda z: nu[z].reshape(h2_, 2, h2_, 2).any((1, 3)), bool, (h2_, h2_))
        off = self.each(
            lambda z: free[z] & ~rep(ndi.binary_dilation(n2[max(z - 1, 0) : z + 2].any(0), disk), 2), bool
        )  # more than 0.7 um from nuclei
        S = g.S[A][self.C]
        R = self.ratio(dim) if dim < 1 else g.R[A][self.C]
        wo = m8(lambda z: off[z]) / w
        fw = np.maximum(wo, 0.02) * w
        e, x = {}, {}
        for m in M3:
            e[m] = m8(lambda z: self.F[m][z] * off[z]) / fw
            x[m] = half(m8(lambda z: ((self.F[m][z] - self.P[m][z]) ** 2) * off[z]) / fw - g.gpp[m] * e[m] * CN)
            e[m] = half(e[m])
        all_ = m8(lambda z: self.F[A][z] * free[z]) / w
        rr, ro = m8(lambda z: R[z] * free[z]) / w, m8(lambda z: R[z] * off[z]) / fw
        nn = m8(lambda z: nu[z] & free[z]) / w
        si, so = m8(lambda z: S[z] * (nu[z] & free[z])) / w / np.maximum(nn, 0.02), m8(
            lambda z: S[z] * (~nu[z] & free[z])
        ) / w / np.maximum(1 - nn, 0.02)
        ok = (half(w) > 0.4) & (half(t8) > 0.5)
        all_, rr, ro, nn, si, so, wo = (half(a) for a in (all_, rr, ro, nn, si, so, wo))
        hz = {m: np.asarray(g.h[m], np.float32)[:, None, None] for m in M3}
        g3 = lambda a, q=(2, 2.2, 2.2): ndi.gaussian_filter(a.astype(np.float32), q, mode="nearest", truncate=3)
        lv = {m: g.loc[m][self.B] / hz[m] for m in M3}
        st = {m: np.sqrt(np.maximum(x[m], 0)) / hz[m] / v for m, v in zip(M3, u)}
        rr = np.where(wo > 0.03, ro, rr)
        a = st[A] / np.maximum(np.minimum(st[B], st[C]), 1)
        c = st[A] / np.maximum(np.where(wo > 0.03, e[A], all_) / hz[A], 1)
        f = np.maximum(1 - nn, 0)
        io = np.where(
            g3(nn) > 0.05,
            g3(si * nn) / np.maximum(g3(nn), 0.02) / np.maximum(g3(so * f) / np.maximum(g3(f), 0.02), 0.1),
            1.0,
        )
        ot = np.maximum(np.minimum(g3(e[B] / hz[B] / lv[B]), g3(e[C] / hz[C] / lv[C])) - 1, 0) / np.maximum(
            g3(rr) - 1, 0.1
        )
        hi, lo = (
            ok & (rr >= r[i]) & (a >= fine[i]) & (c >= beyond[i]) & (io <= nuc[i]) & (ot <= other[i]) for i in (0, 1)
        )
        lab, k = ndi.label(lo, np.ones((3, 3, 3), bool))
        um3 = (16 * UM) ** 2 * DZ
        K = K[self.C]
        b16 = lambda a: a.reshape(nz, self.n // 16, 16, self.n // 16, 16).mean((2, 4), dtype=np.float32)
        kb = b16(K)
        ks = kb if seed is None else b16(K | seed[self.C])
        vol, core, in_ = (
            np.bincount(lab.ravel(), w, k + 1) * um3 for w in (None, hi.ravel().astype(np.float32), ks.ravel())
        )
        mean = lambda x: np.bincount(lab.ravel(), x.ravel(), k + 1) / np.maximum(
            np.bincount(lab.ravel(), minlength=k + 1), 1
        )
        fit = (
            (core >= size)
            & ((in_ >= 0.02 * vol) | ((vol >= alone[0]) & (core >= alone[1])))
            & (
                (mean(st[A]) >= own[0] * np.maximum(mean(st[B]), mean(st[C])))
                | (in_ >= own[1] * vol)
                | (vol >= alone[0])
            )
        )
        fit[0] = False
        hot = self.hot = fit[lab]
        if not hot.any():
            return None
        q = (3, 8.0 / (16 * UM), 8.0 / (16 * UM))
        gk, gr = g3(kb, q), g3(b16(np.where(K, R, 0)), q)
        self.bar = bar = low + np.minimum(gk / 0.05, 1) * np.maximum(near * gr / np.maximum(gk, 1e-4) - low, 0)
        new = self.each(
            lambda z: (
                (up(ndi.gaussian_filter(hot[z].astype(np.float32), 0.7), 16) > 0.5)
                & (R[z] >= up(bar[z], 16))
                & free[z]
                & ~K[z]
                if hot[z].any()
                else np.zeros(self.sh, bool)
            ),
            bool,
        )
        lab, k = ndi.label(new | K, np.ones((3, 3, 3), bool))
        fine_ = np.bincount(lab.ravel(), minlength=k + 1) >= vmin
        fine_[np.unique(lab[K])] = True
        return self.each(lambda z: new[z] & fine_[lab[z]], bool)


def cells(
    g,
    k,
    K0,
    lab,
    F,
    why,
    u,
    least=-0.5,
    solid=(1.35, 0.3),
    nuclear=(1.2, 1.5),
    clear=(1.15, 1.3, 0.8),
    ball=(4.4, 150.0),
):
    """CA9 strings that a rule dropped although they have the fine structure of antibody. nca: fine structure of CA9 over the usual one; score from the brightness, nca, granules around and
    how much CD144 rises with it. Dropped as "solid": nca 1.35 or more, away from granules; as "nuclear": nuclei brighter by less than 20% and nca 1.5 or more (15% and 1.3 with a high score); small very bright balls stay out.
    """
    A = M3[0]
    ids = np.nonzero(np.isin(why, ("nuclear", "sticky", "solid")) & (F["vol"] >= 27))[0]
    ob = ndi.find_objects(lab)
    R = np.zeros(len(why))
    k.lines[A] = np.zeros_like(k.lines[M3[1]])
    k.base[A] = 1.25
    T = k.measure(A, K0, lab, ids)
    del k.lines[A], k.base[A]
    T = {a: np.concatenate([v, np.full(max(len(why) - len(v), 0), np.nan)])[: len(why)] for a, v in T.items()}

    def one(i):
        o = ob[i - 1]
        f = (o[0], slice(o[1].start * 2, o[1].stop * 2), slice(o[2].start * 2, o[2].stop * 2))
        a = up2(lab[o] == i) & K0[f]
        R[i] = float(g.R[A][f][a].mean()) if a.any() else 0

    pmap(one, [int(i) for i in ids if i <= len(ob) and ob[i - 1] is not None])
    nca = T["dca"] / u[0]
    x = np.minimum((F["med"][1] - 1) / np.maximum(F["mean"][0] - 1, 0.1), F["rise"][1] / np.maximum(F["rise"][0], 0.1))
    w = SCA9
    s = (
        w["c"]
        + w["fine"] * lg(nca, 0.05)
        + w["bright"] * lg(R, 0.1)
        + w["granules"] * F["nearaf"]
        + w["with144"] * np.clip(x, 0, 1.5)
    )
    ok = np.isfinite(nca) & np.isin(np.arange(len(why)), ids) & ~((R >= ball[0]) & (F["vol"] < ball[1]))
    a = (why == "solid") & (nca >= solid[0]) & (F["nearaf"] < solid[1])
    io = F["s_in"] / np.maximum(F["s_out"], 0.1)
    b = (why == "nuclear") & (
        (io < nuclear[0]) & (nca >= nuclear[1]) & (s > least) | (io < clear[0]) & (nca >= clear[1]) & (s >= clear[2])
    )
    c = (why == "sticky") & (s > least)
    return np.nonzero(ok & (a | b | c))[0], {**{"look_" + n: v for n, v in T.items()}, "score": s, "look_R": R}


def coloured(g, k, thr, most=0.45, line=0.8):
    """CD144 pieces dropped for the colour of autofluorescence: autofluorescence has the same fine pattern in CD144 and CA9. A piece in which they share little of it (under 0.45 of what they
    could) and that is a line in the elongated windows comes back. Returns the voxels, number and volume."""
    A, B, C = M3
    v = getattr(g, "coloured", {}).get(B)
    if not v:
        return None
    a, d, L = v
    lab, n = ndi.label(d, np.ones((3, 3, 3), bool))
    T = k.measure(B, a, lab, np.arange(1, n + 1))
    T = {j: np.concatenate([x, np.full(max(n + 1 - len(x), 0), np.nan)])[: n + 1] for j, x in T.items()}
    an = np.maximum(T["c1a"], 0) / np.sqrt(np.maximum(T["d144"] * T["dca"], 0.01))
    ob = ndi.find_objects(lab)
    ok = np.zeros(n + 1, bool)
    n5 = max(int(5 / (4 * VOX)), 20)
    for i in np.nonzero(an < most)[0]:
        o = ob[i - 1]
        b = L[o[0], o[1].start * 2 : o[1].stop * 2, o[2].start * 2 : o[2].stop * 2].astype(np.float32)
        b = b.reshape(b.shape[0], b.shape[1] // 2, 2, b.shape[2] // 2, 2).mean((2, 4))[lab[o] == i]
        m = min(n5, b.size)
        ok[i] = float(np.partition(b, -m)[-m]) / thr[B]["l_hi"] >= line
    return (
        (
            per_slice(lambda z: a[z] & rep(ok[lab[z]], 2), g.nz, bool),
            [int(ok.sum()), round(float(np.nansum(T["own"][ok])), 1)],
        )
        if ok.any()
        else None
    )


def under(g, K, mid, more=0.9, least=(4.0, 0.6), also=1.0, vmin=15.0, big=300.0):
    """Vessels under the granule mask: voxels of it whose CD144 (CD31) stands out far more against CA9 than is usual in the granules of the sample (mid: log ratio), joined to a kept vessel. CD144: CD31 has to
    stand out in the same way; CD31: 300 um3 or more of the vessel are kept outside the mask."""
    A, B, C = M3
    nz = g.nz
    H = N // 2
    e = {m: np.maximum(g.Qaf[m] - 1, 0.02) for m in M3}
    r = {m: np.log(e[m] / e[A]) - x for m, x in zip((B, C), mid)}
    g.under = []
    out = {}
    for m, q in zip((B, C), least):
        c = (e[m] > q) & (r[m] > more)
        c = c & (r[C] > also) if m == B else c
        cand = np.zeros(g.af2.shape, bool)
        cand[g.af2] = c
        if not c.any():
            continue
        kv = per_slice(lambda z: K[m][z].reshape(H, 2, H, 2).any((1, 3)), nz, bool, (H, H))
        lab, n = ndi.label(cand | kv, np.ones((3, 3, 3), bool))
        att = np.bincount(lab[kv], minlength=n + 1) * 4 * VOX
        att[0] = 0
        cand &= att[lab] > 0
        whole = lab
        lab, n = ndi.label(cand, np.ones((3, 3, 3), bool))
        if not n:
            continue
        vol = np.bincount(lab.ravel(), minlength=n + 1) * 4 * VOX
        ob = ndi.find_objects(lab)
        ok = np.zeros(n + 1, bool)
        for i in np.nonzero(vol >= vmin)[0]:
            if not i:
                continue
            o = ob[i - 1]
            t = float(att[whole[o][lab[o] == i][0]])
            ok[i] = m == B or t >= big
            g.under.append(
                (
                    m,
                    round(float(vol[i])),
                    round(t),
                    int((o[0].start + o[0].stop) / 2),
                    *(int((v.start + v.stop) / 2) - PAD // 2 for v in o[1:]),
                    bool(ok[i]),
                )
            )
        if ok.any():
            out[m] = per_slice(lambda z: rep(ok[lab[z]], 2) & g.af[z], nz, bool)
    return out


def grow(a, um):
    """Voxels of a half-size mask and all within um around."""
    D = [
        (j, np.hypot(*np.ogrid[-6:7, -6:7]) * 2 * UM <= np.sqrt(max(um**2 - (j * DZ) ** 2, 0)))
        for j in range(-int(um / DZ), int(um / DZ) + 1)
    ]

    def f(z):
        o = np.zeros(a.shape[1:], bool)
        for j, d in D:
            if 0 <= z + j < len(a) and a[z + j].any():
                o |= ndi.binary_dilation(a[z + j], d)
        return o

    return per_slice(f, len(a), bool, a.shape[1:])


def faint(
    g,
    k,
    K,
    least=-0.25,
    cut=(0.75, 0.4, 0.6),
    slope=0.3,
    more=(0.5, 5.0),
    rim=0.2,
    near=2.6,
    floor=1.15,
    apart=1.0,
    vmin=6.0,
):
    """Faint CD144 vessels that no window over the brightness shows: rows of specks (Look.specks, Look.rows). Score (logistic regression on 208 rows judged by eye) from how strong the windows are, how much of its
    fine pattern the row shares with CA9, CA9 there, how deep the row reaches, how long and thin it is and how much hole there is around; out in any case: more than 0.75 shared with CA9, 40% or more of the
    surroundings hole, 60% beside granules. Rows with 30% or more of their volume in strings that second() dropped as outlines of cells do not count. An accepted row goes on for up to 5 um where the windows reach half of the level; of a strong one (90th percentile over 5 x the level) only what reaches 20% of that. Kept: where they reach 30% of their highest value within about 1.5 um, the voxels
    within 0.7 um of its specks that are over 1.15 x the expected background. Only what is more than 1 um away from the CD144 that is kept already counts (6 um3 or more in one piece), with what joins it to
    that: around bright vessels nothing is to be added."""
    B = M3[1]
    k.specks(B)
    lab, T = k.rows(B)
    w = SROW
    base = float(k.dbase[B])
    with np.errstate(invalid="ignore", divide="ignore"):
        s = (
            w["c"]
            + w["peak"] * lg(T["top"] * base, 1e-4)
            + w["strong"] * lg(T["strong"], 0.1)
            + w["base"] * np.log(base)
            + w["share"] * np.clip(T["share"], 0, 1.2) ** 2
            + w["e_ca9"] * lg(T["e_ca9"], 0.1)
            + w["dz"] * lg(T["dz"], 0.3)
            + w["dark"] * T["dark"]
            + w["slim"] * np.log(T["length"] / np.maximum(T["vol"] / T["length"], 0.5))
        )
        ok = (
            (np.nan_to_num(s, nan=-99.0) > least)
            & (T["share"] < cut[0])
            & (T["dark"] < cut[1])
            & (T["nearaf"] < cut[2])
        )
    if k.net is not None and ok.any():
        n = len(ok)
        ok &= (
            np.bincount(lab.ravel(), k.net.ravel(), minlength=n)[:n] < 0.3 * np.bincount(lab.ravel(), minlength=n)[:n]
        )  # not in what has just been dropped as outlines of cells
    T["score"] = s
    g.table["rows"] = {**T, "ok": ok}
    g.rowsum = [int(np.isfinite(s).sum()), round(base, 4)]
    if not ok.any():
        return 0
    a = k.dots[B]
    H = lab.shape[1:]
    weak = ok & (T["p90"] <= 1 / rim)
    lim = np.where(ok, np.where(weak, 0, rim * np.nan_to_num(T["p90"])) * base, np.inf).astype(np.float32)
    row = per_slice(lambda z: weak[lab[z]], k.nz, bool, H)
    row = (
        ndi.binary_dilation(
            row,
            np.ones((3, 3, 3), bool),
            iterations=int(more[1] / (2 * UM)),
            mask=per_slice(lambda z: row[z] | (a[z] >= more[0] * base), k.nz, bool, H),
        )
        if weak.any()
        else row
    )
    row = per_slice(lambda z: row[z] | (a[z] >= lim[lab[z]]), k.nz, bool, H)
    top = ndi.maximum_filter1d(
        k.each(
            lambda z: ndi.maximum_filter(
                np.where(row[z], a[z], 0).astype(np.float32), footprint=np.hypot(*np.ogrid[-5:6, -5:6]) <= 5.3
            ),
            shape=lab.shape[1:],
        ),
        3,
        axis=0,
    )
    disk = np.hypot(*np.ogrid[-3:4, -3:4]) <= near
    line = per_slice(lambda z: row[z] & (a[z] >= slope * top[z]), k.nz, bool, H)
    y = k.c
    hit = k.hits & line
    v = K[B][k.C]
    full = lambda f: f.reshape(H[0], 2, H[1], 2)
    on = per_slice(
        lambda z: (
            ndi.binary_dilation(hit[max(z - 1, 0) : z + 2].any(0), disk)
            if hit[max(z - 1, 0) : z + 2].any()
            else np.zeros(H, bool)
        ),
        k.nz,
        bool,
        H,
    )
    new = k.each(
        lambda z: (
            rep(on[z], 2) & k.free[z] & (g.S[B][z][y, y] >= floor * k.E[B][z]) & ~v[z]
            if on[z].any()
            else np.zeros(k.sh, bool)
        ),
        bool,
    )
    kv, kn = (per_slice(lambda z: full(q[z]).any((1, 3)), k.nz, bool, H) for q in (v, new))
    far = ~grow(kv, apart)
    l2, n2 = ndi.label(kn & far, np.ones((3, 3, 3), bool))
    big = np.bincount(l2.ravel(), minlength=n2 + 1) * 4 * VOX >= vmin
    big[0] = False
    seed = big[l2]
    if not seed.any():
        return 0
    d = grow(seed, apart + 0.3)
    new = k.each(lambda z: new[z] & rep(d[z], 2), bool)
    n = round(float(new.sum()) * VOX, 1)
    v |= new
    g.back.setdefault(B, {})[10] = [int(ok.sum()), n]
    return n


def second(
    g,
    K,
    thr,
    strong=0.3,
    touch=0.4,
    line=(22.0, 0.8, -2.0),
    at31=0.5,
    short=1000.0,
    clear=(1.55, 0.75, 0.2, 1.3, 0.5),
    rod=(0.9, 1.3, 5.0, 0.68, 0.9, 0.3, 0.3),
    net=(2.2, 1.3, 60.0, 1.8, -0.3, -1.5, 1.9),
):
    """K: masks after the string rules, g.left[m]: kept voxels before them, labels, measures and verdicts. Returns the final masks."""
    A, B, C = M3
    u = g.cal["fine"]
    nz = g.nz
    k = Look(g)
    k.longs(B)
    k.longs(C)
    k.net = None
    g.log("second look: fine structure, long windows")
    g.back = {}
    first = K[A]

    def bring(m, ids, code):
        """The strings ids come back whole."""
        K0, lab, F, why = g.left[m]
        ok = np.zeros(len(why), bool)
        ok[ids] = True
        g.table[m]["back"][ids] = code
        g.back.setdefault(m, {})[code] = [len(ids), round(float(F["vol"][ids].sum()), 1)]
        if len(ids):
            K[m] = per_slice(lambda z: K[m][z] | (K0[z] & rep(ok[lab[z]], 2)), nz, bool)

    thin = (
        lambda F, why: (why == "")
        & (F["vol"] >= net[2])
        & (F["q"].max(0) < net[0])
        & (F["l"].max(0) < net[1])
        & (F["q"].max(0) * F["l"].max(0) < net[3])
    )  # passed the "dim" rule only just

    def drop(m, bad):
        """The strings bad go: they passed the "dim" rule only just and are built like outlines of cells or the glow around granules."""
        K0, lab, F, why = g.left[m]
        cut = lambda M_: per_slice(lambda z: M_[z] & ~rep(bad[lab[z]], 2), nz, bool)
        K[m] = cut(K[m])
        why[bad] = "dim"
        g.table[m]["why"][bad] = DROP.index("dim")
        g.back.setdefault(m, {})[11] = [int(bad.sum()), -round(float(F["vol"][bad].sum()), 1)]
        if g.trace is not None:
            g.trace["rules"][m] = cut(g.trace["rules"][m])
            g.trace[m]["why"][bad[lab]] = DROP.index("dim")

    def get(m, w):
        K0, lab, F, why = g.left[m]
        ids = np.nonzero(w(F, why))[0]
        T = k.measure(m, K0, lab, ids)
        T = {a: np.concatenate([v, np.full(max(len(why) - len(v), 0), np.nan)])[: len(why)] for a, v in T.items()}
        g.table[m].update({"look_" + a: v for a, v in T.items()}, back=np.zeros(len(why), np.uint8))
        return T, F, why

    with np.errstate(invalid="ignore"):
        if g.left.get(A):
            ids, T = cells(g, k, *g.left[A], u)
            g.table[A].update(T, back=np.zeros(len(g.left[A][3]), np.uint8))
            bring(A, ids, 6)
        if g.left.get("nuclei"):  # and pieces that lie over nuclei
            K0, lab, F, why = g.left["nuclei"]
            ids, T = cells(g, k, K0, lab, F, why, u)
            g.table["nuclei"] = {**F, **T, "back": np.isin(np.arange(len(why)), ids)}
            g.back.setdefault(A, {})[9] = [len(ids), round(float(F["vol"][ids].sum()), 1)]
            if len(ids):
                in_ = g.table["nuclei"]["back"]
                K[A] = per_slice(lambda z: K[A][z] | (K0[z] & rep(in_[lab[z]], 2)), nz, bool)
        g.log(f"CA9 strings back: {g.back.get(A)}")
        v = coloured(g, k, thr)
        if v:
            K[B] = per_slice(lambda z: K[B][z] | v[0][z], nz, bool)
            g.back.setdefault(B, {})[7] = v[1]
        g.coloured = {}
        if g.left.get(B):
            T, F, why = get(B, lambda F, why: ((why == "dim") & (F["vol"] >= 27)) | thin(F, why))
            an = np.maximum(T["c1a"], 0) / np.sqrt(np.maximum(T["d144"] * T["dca"], 0.01))
            w = S144
            l = F["l"][0]
            s = (
                w["c"]
                + w["fine"] * lg(T["d144"] / u[1], 0.3)
                + w["with_ca9"] * an
                + w["line"] * lg(l, 0.3)
                + w["peak_ca9"] * lg(np.maximum(T["fca"] - 1, 0.1) / np.maximum(T["f144"] - 1, 0.1), 0.01)
                + w["granules"] * F["nearaf"]
                + w["length"] * np.log(T["length"] + 3)
            )
            g.table[B]["score"] = s
            d = (why == "dim") & (T["own"] >= 27)
            a = d & (s > 0)
            bring(B, np.nonzero(a)[0], 1)
            bring(B, np.nonzero(d & ~a & (T["length"] >= line[0]) & (l >= line[1]) & (s > line[2]))[0], 2)
            w = SNET
            x = w["c"] + w["score144"] * np.clip(s, -6, 6) + w["along"] * T["along"]
            g.table[B]["net"] = x
            bad = thin(F, why) & (T["own"] >= 27) & (x < net[4])
            if bad.any():
                k.net = bad[g.left[B][1][k.H]]
                drop(B, bad)
        faint(g, k, K)
        g.log(f"CD144 strings back: {g.back.get(B)}, rows of specks {g.rowsum}")
        if g.left.get(C):
            T, F, why = get(
                C,
                lambda F, why: ((why == "dim") | ((why == "") & (F["own"] <= short) & (F["vol"] <= 3 * short)))
                & (F["vol"] >= 27),
            )
            lab = g.left[C][1]
            own, v = lab[k.H], K[B][k.C]
            near = ndi.binary_dilation(
                v[:, ::2, ::2] | v[:, 1::2, 1::2], ndi.generate_binary_structure(3, 1), iterations=4
            )
            n = len(why)
            t = np.bincount(own[near], minlength=n) / np.maximum(np.bincount(own.ravel(), minlength=n), 1)
            d = (why == "dim") & (T["own"] >= 27)
            a = d & (t >= touch)
            g.table[C]["touch144"] = t
            b3 = np.nonzero(a)[0]
            w = S31
            an = np.maximum(T["c2a"], 0) / np.sqrt(np.maximum(T["d31"] * T["dca"], 0.01))
            s = (
                w["c"]
                + w["with_ca9"] * an
                + w["slim"] * (np.log(T["length"] + 3) - 0.33 * lg(T["own"], 20))
                + w["granules"] * F["nearaf"]
                + w["spread144"] * lg(T["cv144"], 0.1)
                + w["line144"] * np.clip(T["R144"], 0, 1.5)
            )
            g.table[C]["score"] = s
            w = SNET31
            x = w["c"] + w["score31"] * np.clip(s, -6, 6) + w["along"] * T["along"] + w["line"] * lg(F["l"][1], 1e-3)
            g.table[C]["net"] = x
            bad = (
                thin(F, why)
                & (T["own"] >= 27)
                & (t < touch)
                & (x < net[5])
                & (F["med"][2] < net[6] * F["med"][:2].max(0))
            )  # not if CD31 stands out clearly more than CA9 and CD144 there
            if bad.any():
                drop(C, bad)
            g.shared(K)
            before = K[C]
            bring(C, b3, 3)
            g.owed(C, before, K[C])
            bring(C, np.nonzero(d & ~a & (s > at31))[0] if u[2] < strong else b3[:0], 4)
            rods = (
                d
                & (g.table[C]["back"] == 0)
                & (u[2] < strong)
                & (F["q"][1] >= rod[0])
                & (T["d31"] / u[2] >= rod[1])
                & (T["length"] >= rod[2])
                & (F["l"][1] >= rod[3])
                & (an < rod[4])
                & (F["nearaf"] < rod[5])
                & (T["dark"] < rod[6])
            )
            bring(C, np.nonzero(rods)[0], 5)  # short bright rods of CD31 alone, not at the edge of holes
            sel = (
                ((why == "") | (g.table[C]["back"] > 0))
                & (T["own"] <= short)
                & (T["s144"] >= clear[0])
                & (T["R144"] >= clear[1])
                & (T["c1a"] < clear[2])
                & (T["eca"] < clear[3])
                & (t < clear[4])
            )
            g.table[C]["clear144"] = sel
            K0 = g.left[C][0]
            off = np.zeros(lab.shape, bool)
            off[k.H] = ~near  # away from the CD144 that is there
            if sel.any():
                g.shared(K, C, B, per_slice(lambda z: K0[z] & rep(sel[lab[z]] & off[z], 2), nz, bool))
            g.log(f"CD31 strings back: {g.back.get(C)}, CD144 looked for on {int(sel.sum())} CD31 strings")
        else:
            g.shared(K)
    old = K[A]
    for x in getattr(g, "dims", ()):
        g.weaks[x] = k.areas(first, u, dim=x)
    new = k.areas(first, u)
    g.weak = np.zeros((nz, N0, N0), bool)
    e = (k.n - N0) // 2
    g.area_um3 = 0.0
    if new is not None:
        new &= ~old[k.C]
        K[A] = old.copy()
        K[A][k.C] |= new
        g.weak = new[:, e : e + N0, e : e + N0]
        g.area_um3 = round(float(g.weak.sum()) * VOX, 1)
    if g.cal.get("granule"):
        for m, v in under(g, K, g.cal["granule"]).items():
            g.back.setdefault(m, {})[8] = [
                sum(1 for x in g.under if x[0] == m and x[-1]),
                sum(x[1] for x in g.under if x[0] == m and x[-1]),
            ]
            K[m] = per_slice(lambda z: K[m][z] | v[z], nz, bool)
        g.log(f"vessels under granules: {g.under}")
    g.look = k
    k.F = k.P = k.E = k.g = None
    g.log(f"CA9 weak areas: {g.area_um3} um3 more")
    return K
