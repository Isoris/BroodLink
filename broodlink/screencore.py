"""Counting part of the screen for false calls per individual (numpy only; no other module of the package is used, so that the same file can
be placed in another program unchanged; tests compare the copies).

A false call is mostly seen in one individual, and a sequencing error is often of one substitution type. The counts kept are, per individual,
the number of variants it carries by the number of carriers in the cohort, the substitution type and the effect on the protein. Nothing is
removed from the data."""
import gzip
import re
from array import array

import numpy as np

TYPES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")       # both strands together, named from the pyrimidine
OTHER = 6                                                # not a single-base change, or a base that is not A, C, G, T
EFFECTS = ("altering", "synonymous", "other")
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
GT = re.compile(r"[/|]")


class ScreenError(ValueError):
    """an input that breaks a rule of the screen"""


def substitution(ref, alt):
    """index in TYPES, or OTHER; shared bases at the ends of a longer record are taken off first"""
    r, a = ref.upper(), alt.upper()
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a = r[1:], a[1:]
    if len(r) != 1 or len(a) != 1 or r not in COMP or a not in COMP or r == a:
        return OTHER
    if r in "AG":
        r, a = COMP[r], COMP[a]
    return TYPES.index(r + ">" + a)


class Tally:
    """S[individual, carriers (the last class = that many or more), type, effect] and V[carriers, type, effect]"""

    def __init__(self, samples, classes=10):
        if len(set(samples)) != len(samples):
            raise ScreenError("an individual is named twice")
        self.samples, self.n, self.K = list(samples), len(samples), int(classes)
        self.S = np.zeros((self.n, self.K + 1, 7, 3), np.int64)
        self.V = np.zeros((self.n + 1, 7, 3), np.int64)
        self.called = np.zeros(self.n, np.int64)
        self.n_alleles = self.n_no_carrier = self.n_incomplete = 0
        self.keys = array("q")
        self.types = {}

    def type_of(self, ref, alt):
        k = (ref, alt)
        if k not in self.types:
            if len(self.types) > 200000:
                self.types.clear()
            self.types[k] = substitution(ref, alt)
        return self.types[k]

    def add(self, keys, types, effects, carrier, called):
        """carrier, called: allele x individual booleans; a genotype that is not called is never counted as 'does not carry'"""
        self.keys.extend(hash(k) for k in keys)
        t, e = np.asarray(types, np.int64), np.asarray(effects, np.int64)
        k = carrier.sum(1)
        self.n_alleles += len(k)
        self.n_no_carrier += int((k == 0).sum())
        self.n_incomplete += int(((k > 0) & ~called.all(1)).sum())
        self.called += called.sum(0)
        np.add.at(self.V, (k, t, e), 1)
        r, s = np.nonzero(carrier)
        ix = ((s * (self.K + 1) + np.minimum(k[r], self.K)) * 7 + t[r]) * 3 + e[r]
        self.S += np.bincount(ix, minlength=self.S.size).reshape(self.S.shape)

    def check(self):
        """the same allele given twice would make it count twice"""
        h = np.frombuffer(self.keys, np.int64)
        d = len(h) - len(np.unique(h))
        if d:
            raise ScreenError("%d allele(s) (contig, position, ref, alt) are given more than once; give one row per allele" % d)
        if not self.V[1:].sum():
            raise ScreenError("no variant has a carrier")


def batches(tally, rows, size=20000):
    """rows: (key, type, effect, carrier, called) with the last two as arrays of one individual each"""
    buf = []
    for x in rows:
        buf.append(x)
        if len(buf) == size:
            _flush(tally, buf)
            buf = []
    if buf:
        _flush(tally, buf)


def _flush(tally, buf):
    tally.add([b[0] for b in buf], [b[1] for b in buf], [b[2] for b in buf], np.array([b[3] for b in buf], bool), np.array([b[4] for b in buf], bool))


def _open(path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")


def effect_class(terms, altering, synonymous):
    """0 altering, 1 synonymous, 2 other; altering wins when one variant has both"""
    t = set(x.strip() for x in re.split(r"[,&|]", terms))
    return 0 if t & altering else 1 if t & synonymous else 2


def order(samples, wanted, path):
    if set(samples) != set(wanted) or len(samples) != len(wanted):
        raise ScreenError("%s: its individuals are not those of the first file" % path)
    ix = {s: i for i, s in enumerate(samples)}
    return np.array([ix[s] for s in wanted])


def read_vcf(path, classes=10, tally=None, info="", altering=(), synonymous=(), pass_only=False):
    """multi-sample VCF (text or gz), one line at a time. Each alternative allele is counted by itself. -> Tally"""
    altering, synonymous = set(altering), set(synonymous)
    cache = {}
    ix = None

    def cell(x):
        g = x.split(":", 1)[0]
        v = cache.get(g)
        if v is None:
            al = GT.split(g)
            v = cache[g] = (frozenset(int(a) for a in al if a not in (".", "", "0")), all(a not in (".", "") for a in al))
        return v

    def rows(fh):
        for line in fh:
            if line[0] == "#" or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) != 9 + tally.n:
                raise ScreenError("%s: a record at %s:%s has %d genotype columns, expected %d" % (path, f[0], f[1], len(f) - 9, tally.n))
            if pass_only and f[6] not in ("PASS", "."):
                tally.not_pass = getattr(tally, "not_pass", 0) + 1
                continue
            if f[8].split(":", 1)[0] != "GT":
                raise ScreenError("%s: record %s:%s has no GT in first place of FORMAT" % (path, f[0], f[1]))
            c = [cell(f[9 + i]) for i in ix]
            have, full = [x[0] for x in c], np.array([x[1] for x in c])
            eff = 2
            if info:
                v = [p[len(info) + 1:] for p in f[7].split(";") if p.startswith(info + "=")]
                eff = effect_class(v[0], altering, synonymous) if v else 2
            for n, alt in enumerate(f[4].split(","), 1):
                if alt in (".", "*") or alt.startswith("<") or "[" in alt or "]" in alt:
                    tally.symbolic = getattr(tally, "symbolic", 0) + 1
                    continue
                a = np.array([n in h for h in have])
                yield (f[0], f[1], f[3], alt), tally.type_of(f[3], alt), eff, a, full | a

    with _open(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                names = line.rstrip("\r\n").split("\t")[9:]
                if not names:
                    raise ScreenError("%s: no individuals" % path)
                tally = tally or Tally(names, classes)
                ix = order(names, tally.samples, path)
                break
            if not line.startswith("##"):
                break
        if ix is None:
            raise ScreenError("%s: no #CHROM line" % path)
        batches(tally, rows(fh))
    return tally


def read_matrix(path, classes=10, tally=None, columns=None, not_samples=(), altering=(), synonymous=()):
    """table with contig, pos, ref, alt, optional effect, and one column per individual: 0, 1 or 2 copies; blank, '.', NA or -1 = not called"""
    altering, synonymous = set(altering), set(synonymous)
    cm = dict(contig="contig", pos="pos", ref="ref", alt="alt", effect="effect")
    cm.update(columns or {})
    ecache = {}
    code = {"0": 0, "1": 1, "2": 2, "": -1, ".": -1, "NA": -1, "-1": -1}
    with _open(path) as fh:
        head = fh.readline()
        while head.startswith("#"):
            head = fh.readline()
        head = head.rstrip("\r\n").split("\t")
        miss = [cm[c] for c in ("contig", "pos", "ref", "alt") if cm[c] not in head]
        if miss or ("effect" in (columns or {}) and cm["effect"] not in head):
            raise ScreenError("%s: no column %s" % (path, ", ".join(miss or [cm["effect"]])))
        lost = set(not_samples) - set(head)
        if lost:
            raise ScreenError("%s: no column %s" % (path, ", ".join(sorted(lost))))
        used = set(cm.values()) | set(not_samples)
        names = [h for h in head if h not in used]
        if not names:
            raise ScreenError("%s: no column of an individual" % path)
        tally = tally or Tally(names, classes)
        o = order(names, tally.samples, path)
        col = [i for i, h in enumerate(head) if h not in used]
        col = [col[i] for i in o]
        c, p, r, a = (head.index(cm[x]) for x in ("contig", "pos", "ref", "alt"))
        e = head.index(cm["effect"]) if cm["effect"] in head else None

        def rows():
            for line in fh:
                f = line.rstrip("\r\n").split("\t")
                if len(f) != len(head):
                    raise ScreenError("%s: a row has %d columns, expected %d" % (path, len(f), len(head)))
                try:
                    g = np.array([code[f[i]] for i in col], np.int8)
                except KeyError as ex:
                    raise ScreenError("%s: %s at %s:%s is not 0, 1, 2 or blank" % (path, ex, f[c], f[p]))
                w = 2
                if e is not None:
                    w = ecache.get(f[e])
                    if w is None:
                        w = ecache[f[e]] = effect_class(f[e], altering, synonymous)
                yield (f[c], f[p], f[r], f[a]), tally.type_of(f[r], f[a]), w, g > 0, g >= 0

        batches(tally, rows())
    return tally


def wilson(k, n, z):
    """lower and upper limit of a share"""
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    m, h = p + z * z / (2 * n), z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return max(0.0, (m - h) / d), min(1.0, (m + h) / d)


def ratio(a, b):
    return a / b if b else np.nan


def excess(p, s):
    """smallest share of false variants, all of one type, that turns a share s into p"""
    return max(0.0, (p - s) / (1 - s)) if np.isfinite(p) and np.isfinite(s) and s < 1 else np.nan


def screen(tally, shared_from=2, limit=0.10, min_variants=100, z=3.0):
    """one record per individual. Flag 'yes': the lower limit of the share of one substitution type among the variants that only this individual
    carries, set against the upper limit of the share of the same type among the variants it shares, needs at least `limit` false variants."""
    if not 2 <= shared_from <= tally.K:
        raise ScreenError("shared variants start at 2 carriers or more, and at most at the last carrier class (%d)" % tally.K)
    if not 0 < limit < 1:
        raise ScreenError("the limit is a share between 0 and 1")
    out = []
    for i, s in enumerate(tally.samples):
        P, R = tally.S[i, 1], tally.S[i, shared_from:].sum(0)
        pt, rt = P[:6].sum(1), R[:6].sum(1)
        n, m = int(pt.sum()), int(rt.sum())
        d = dict(sample_id=s, called=int(tally.called[i]), private_variants=int(P.sum()), private_single_base=n, private_other=int(P[OTHER].sum()),
                 shared_single_base=m, private_altering=int(P[:6, 0].sum()), private_synonymous=int(P[:6, 1].sum()),
                 shared_altering=int(R[:6, 0].sum()), shared_synonymous=int(R[:6, 1].sum()))
        d["private_altering_per_synonymous"] = ratio(d["private_altering"], d["private_synonymous"])
        d["shared_altering_per_synonymous"] = ratio(d["shared_altering"], d["shared_synonymous"])
        low = []
        for j, t in enumerate(TYPES):
            d["private_" + t], d["shared_" + t] = ratio(pt[j], n), ratio(rt[j], m)
            low.append(excess(wilson(pt[j], n, z)[0], wilson(rt[j], m, z)[1]))
        d["low"] = low
        if n < min_variants or m < min_variants:
            d.update(type_in_excess="", false_share_least=np.nan, false_share_lower=np.nan, false_variants_least=np.nan, flag="not_assessed",
                     flag_reason="fewer than %d private or shared single-base variants" % min_variants)
        else:
            j = int(np.argmax([excess(d["private_" + t], d["shared_" + t]) for t in TYPES]))
            t = TYPES[j]
            e = excess(d["private_" + t], d["shared_" + t])
            hit = low[j] >= limit
            d.update(type_in_excess=t, false_share_least=e, false_share_lower=low[j], false_variants_least=e * n, flag="yes" if hit else "no",
                     flag_reason="%s is %.3f of the private and %.3f of the shared variants; at least %.3f of the private variants are false if true ones have the shared types; %s the limit %g" % (
                         t, d["private_" + t], d["shared_" + t], low[j], "at or above" if hit else "below", limit))
        out.append(d)
    x = np.array([d["private_variants"] for d in out], float)
    if len(x) >= 4:
        q1, q3 = np.percentile(x, [25, 75])
        for d, v in zip(out, x):
            d["number_limit"], d["number_high"] = q3 + 1.5 * (q3 - q1), "yes" if v > q3 + 1.5 * (q3 - q1) else "no"
    else:
        for d in out:
            d["number_limit"], d["number_high"] = np.nan, "not_assessed"
    return out


def by_carriers(tally):
    """one record per number of carriers"""
    return [dict(carriers=k, **describe(tally.V[k])) for k in range(1, tally.n + 1) if tally.V[k].sum()]


def by_minimum(tally, top):
    """the whole result again for every smallest number of carriers from 1 (nothing left out) to top"""
    all_ = tally.V[1:].sum()
    return [dict(min_carriers=m, share_kept=tally.V[m:].sum() / all_, **describe(tally.V[m:].sum(0))) for m in range(1, min(top, tally.n) + 1)]


def describe(v):
    """v: type x effect counts"""
    t = v[:6].sum(1)
    d = dict(variants=int(v.sum()), single_base=int(t.sum()), other=int(v[OTHER].sum()))
    d.update({"share_" + n: ratio(t[j], t.sum()) for j, n in enumerate(TYPES)})
    a, s = int(v[:6, 0].sum()), int(v[:6, 1].sum())
    d.update(altering=a, synonymous=s, altering_per_synonymous=ratio(a, s))
    return d
