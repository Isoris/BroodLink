"""Mitochondrial types of the families (`broodlink mito`, folder mitochondria/ of a run with --mito).

Mitochondrial DNA comes from the mother alone. Three readings follow, none of which needs a sampled parent:

  1. inside a family   all full sibs carry the type of their one mother. A fish with another type has another mother: wrong
                       fish, or two families of one father read as one.
  2. linked families, different types   the shared parent cannot be the mother. If the link is true, it is the father.
  3. linked families, same type         a shared mother explains it with certainty, a shared father only when two mothers
                       carry the same type by chance. P(mother) = m / (m + (1 - m) q), m = prior, q = frequency of the type
                       among the mothers. q is estimated from the OTHER families of the cohort, in four ways (every family, or
                       every group of linked families, as one observation; prior of Jeffreys or uniform); the smallest and
                       the largest P are written.

The probability is conditional on a true link with exactly one shared parent, and on mothers taken without regard to their
type. Mothers that are sisters carry one type as well: P is no proof that the two females are one fish.

Input (--mito, recognised by its content): VCF called on the mitochondrial sequence; read counts per site (individual, pos, A, C, G, T);
aligned FASTA, one sequence per fish; or a table individual, type. A missing base stays missing. Port of analysis A13 of the
hatchery manuscript; the pile-up of the reads itself is not part of BroodLink."""
from __future__ import annotations

import os
import re

import numpy as np
import pandas as pd

from . import maturity
from .figures.style import fam_key
from .io import InputError, _open, read_text_table, write_tsv

FOLDER = "mitochondria"
ID_COLS = ("individual", "sample_id", "sample", "fish_id", "fish", "id")
BASES = "ACGT"
DEFAULTS = {"min_depth": 2, "major_share": 0.8, "min_different_sites": 3, "error_share": 0.02, "sib_noise_factor": 4, "min_site_share": 0.1, "prior_mother": 0.5, "favoured": 0.75}


# ------------------------------------------------------------------ input
def _major(n, min_depth, share):
    """n: ... x alleles, counts -> index of the main allele, -1 when too few reads or a mixed site"""
    d = n.sum(-1)
    return np.where((d >= max(1, min_depth)) & (n.max(-1) >= share * d), n.argmax(-1), -1).astype(np.int16)


def _col(t, names):
    low = {str(c).strip().lower(): c for c in t.columns}
    return next((low[n] for n in names if n in low), None)


def read_calls(path, contig=None, min_depth=2, major_share=0.8):
    """-> fish, sites (labels), calls (fish x sites, allele number, -1 = missing), types (list or None), notes"""
    name = os.path.basename(path)
    with _open(path) as fh:
        first = next((x for x in fh if x.strip()), "")
    if first.startswith("BCF") or "\x00" in first:
        raise InputError(f"--mito {name}: binary file; give a VCF (text or .gz)")
    if first.startswith(">"):
        return _fasta(path, name)
    if first.startswith("##fileformat=VCF"):
        return _vcf(path, name, contig, min_depth, major_share)
    t = read_text_table(path)
    ic = _col(t, ID_COLS)
    if ic is None:
        raise InputError(f"--mito {name}: neither VCF nor FASTA, and no column individual")
    t[ic] = t[ic].str.strip()
    if (t[ic] == "").any():
        raise InputError(f"--mito {name}: a row without an individual")
    tc = _col(t, ("type", "haplotype", "haplogroup", "mito_type"))
    pc = _col(t, ("pos", "position"))
    bc = [_col(t, (b.lower(),)) for b in BASES]
    if pc is not None and all(b is not None for b in bc):
        n = t[bc].apply(pd.to_numeric, errors="coerce")
        p = pd.to_numeric(t[pc], errors="coerce")
        if n.isna().any().any() or (n < 0).any().any() or p.isna().any():
            raise InputError(f"--mito {name}: a position or a read count is not a number")
        if pd.DataFrame({"i": t[ic], "p": p}).duplicated().any():
            raise InputError(f"--mito {name}: a fish has two rows for one position (one mitochondrial sequence per file)")
        fish, fi = np.unique(t[ic].to_numpy(str), return_inverse=True)
        sites, si = np.unique(p.to_numpy(float), return_inverse=True)
        C = np.full((len(fish), len(sites)), -1, np.int16)
        C[fi, si] = _major(n.to_numpy(float), min_depth, major_share)
        return list(fish), [f"{x:.0f}" for x in sites], C, None, ["input: read counts per site"]
    if tc is not None:
        if t[ic].duplicated().any():
            raise InputError(f"--mito {name}: a fish occurs twice")
        ty = [None if v.strip().lower() in ("", "na", "nan", "none", "unknown", ".") else v.strip() for v in t[tc]]
        return list(t[ic]), [], np.zeros((len(t), 0), np.int16), ty, ["input: types given in the table; differences between types are not known"]
    raise InputError(f"--mito {name}: columns individual, pos, A, C, G, T (read counts) or individual, type are needed")


def _fasta(path, name):
    ids, seqs = [], []
    with _open(path) as fh:
        for x in fh:
            x = x.strip()
            if x.startswith(">"):
                ids.append(x[1:].split()[0] if x[1:].split() else ""); seqs.append([])
            elif x:
                seqs[-1].append(x.upper())
    s = ["".join(x) for x in seqs]
    if len(set(ids)) < len(ids) or "" in ids:
        raise InputError(f"--mito {name}: a sequence without a name, or a name that occurs twice")
    if len({len(x) for x in s}) != 1 or not s[0]:
        raise InputError(f"--mito {name}: the sequences differ in length; align them first")
    a = np.array([list(x) for x in s])
    C = np.full(a.shape, -1, np.int16)
    for k, b in enumerate(BASES):
        C[a == b] = k
    return ids, [str(i + 1) for i in range(a.shape[1])], C, None, ["input: aligned sequences; gaps and ambiguous bases are missing"]


def _vcf(path, name, contig, min_depth, share):
    fish, chroms, rows, sites, skipped = None, {}, [], [], 0
    with _open(path) as fh:
        for x in fh:
            if x.startswith("##"):
                continue
            f = x.rstrip("\r\n").split("\t")
            if x.startswith("#CHROM"):
                fish = f[9:]
                continue
            if len(f) < 10 or fish is None:
                continue
            chroms[f[0]] = 1
            if contig is not None and f[0] != contig:
                continue
            al = [f[3].upper()] + ([] if f[4] in (".", "") else f[4].upper().split(","))
            keep = [i for i, a in enumerate(al) if len(a) == 1 and a in BASES]
            if 0 not in keep or any(len(a) > 1 and not a.startswith("<") for a in al):
                skipped += 1                                          # insertions, deletions: length errors in runs of one base
                continue
            k = f[8].split(":")
            gi, ai, di = (k.index(q) if q in k else None for q in ("GT", "AD", "DP"))
            row = np.full(len(fish), -1, np.int16)
            for j, v in enumerate(f[9:]):
                v = v.split(":")
                g = re.split(r"[/|]", v[gi]) if gi is not None and gi < len(v) else ["."]
                if "." in g or not all(q.isdigit() for q in g):
                    continue
                g = [int(q) for q in g]
                if max(g) >= len(al):
                    raise InputError(f"--mito {name}: genotype without an allele at {f[0]}:{f[1]}")
                ad = v[ai].split(",") if ai is not None and ai < len(v) else []
                if len(ad) == len(al) and all(q.isdigit() for q in ad):
                    m = int(_major(np.array([int(q) for q in ad], float), min_depth, share))
                else:
                    dp = v[di] if di is not None and di < len(v) else "."
                    m = g[0] if len(set(g)) == 1 and not (dp.isdigit() and int(dp) < min_depth) else -1
                if m in keep:
                    row[j] = BASES.index(al[m])
            rows.append(row); sites.append(f[1])
    if fish is None or not fish:
        raise InputError(f"--mito {name}: a VCF without fish")
    if len(set(fish)) < len(fish):
        raise InputError(f"--mito {name}: a fish occurs twice")
    if contig is None and len(chroms) > 1:
        raise InputError(f"--mito {name}: {len(chroms)} sequences in the file ({', '.join(list(chroms)[:4])} ...); name the mitochondrial one with --mito-contig")
    if contig is not None and contig not in chroms:
        raise InputError(f"--mito-contig {contig}: not in {name}")
    if not rows:
        raise InputError(f"--mito {name}: no single-base site on the mitochondrial sequence")
    if len(set(sites)) < len(sites):
        raise InputError(f"--mito {name}: two records at one position; join them first (bcftools norm -m +snps)")
    return fish, sites, np.array(rows).T, None, [f"input: VCF; {len(rows)} single-base sites, {skipped} records with insertions or deletions left out; sites with two alleles in one fish are missing unless one has {share:g} of the reads"]


# ------------------------------------------------------------------ types
def consensus(C):
    """main call of a set of fish at every site, one vote per fish; a tie or no call is missing"""
    if not len(C):
        return np.full(C.shape[1], -1, np.int16)
    n = np.stack([(C == b).sum(0) for b in range(4)], -1)
    top = n.max(-1)
    return np.where((top > 0) & ((n == top[:, None]).sum(-1) == 1), n.argmax(-1), -1).astype(np.int16)


def differ(a, b):
    ok = (a >= 0) & (b >= 0)
    return int((ok & (a != b)).sum()), int(ok.sum())


def limit(n, c):
    """number of different sites from which two sequences are two types: above what reading errors give"""
    return max(int(c["min_different_sites"]), int(np.ceil(c["error_share"] * n)))


def sib_noise(V, fam):
    """median number of different sites between two fish of one family (at most ten fish per family). One mother: what differs is noise."""
    d = []
    for f in dict.fromkeys(x for x in fam if x):
        m = [i for i, x in enumerate(fam) if x == f][:10]
        d += [q[0] for a, i in enumerate(m) for j in m[a + 1:] for q in [differ(V[i], V[j])] if q[1]]
    return float(np.median(d)) if d else np.nan


def variable(C):
    return np.stack([(C == b).any(0) for b in range(4)]).sum(0) >= 2


def without_single_errors(V, c):
    """A base that one fish alone carries is a reading error or a new mutation. It is set to missing for the typing, unless the fish has
    as many of them as two types differ by: errors of two fish add up, and would split one type."""
    n = np.stack([(V == b).sum(0) for b in range(4)], -1)
    alone = (V >= 0) & (np.take_along_axis(n, np.maximum(V, 0).T.astype(int), 1).T == 1) & (n.sum(-1) > 1)
    many = np.array([alone[i].sum() >= limit((V[i] >= 0).sum(), c) for i in range(len(V))], bool)
    W = V.copy()
    W[alone & ~many[:, None]] = -1
    return W


def call_types(V, called_any, c):
    """V: fish x variable sites. -> type number per fish (0 = most fish, -1 = not assessed). A fish joins the type with the fewest
    differences from its consensus when they stay under the limit; the most complete fish go first, then every fish is placed again.
    A fish whose called sites fit two types gets none (-2)."""
    n, S = V.shape
    if S == 0:
        return np.where(called_any, 0, -1)
    need = max(1, int(np.ceil(c["min_site_share"] * S)))
    seen = (V >= 0).sum(1)
    t = np.full(n, -1)

    def nearest(i, cons):
        fit = [k for k, q in cons.items() for d, m in [differ(V[i], q)] if m >= need and d < limit(m, c)]
        return None if not fit else fit[0] if len(fit) == 1 else -2
    order = sorted(np.flatnonzero(seen >= need), key=lambda i: (-seen[i], i))
    for i in order:
        k = nearest(i, {k: consensus(V[t == k]) for k in range(t.max() + 1)})
        t[i] = t.max() + 1 if k is None else k
    for _ in range(3):
        old = t.copy()
        for i in order:
            others = np.arange(n) != i
            k = nearest(i, {k: consensus(V[(t == k) & others]) for k in np.unique(t[others]) if k >= 0})
            t[i] = max(t[i], t.max() + 1 if t[i] == -2 else 0) if k is None else k
        if (t == old).all():
            break
    ks = sorted(set(t[t >= 0]), key=lambda k: (-(t == k).sum(), np.flatnonzero(t == k)[0]))
    new = {k: r for r, k in enumerate(ks)}
    return np.array([new.get(k, k) for k in t])


def prob_mother(k, n, kg, ng, prior):
    """k of n other families (kg of ng groups of linked families) carry the type. The first of the two mothers was drawn with this type
    too, so she counts as one more observation. -> smallest and largest P(shared mother), and the q of each"""
    r = []
    for a, b in ((k, n), (kg, ng)):
        for j in (0.5, 1.0):
            q = (a + 1 + j) / (b + 1 + 2 * j)
            r.append((prior / (prior + (1 - prior) * q), q))
    return min(r), max(r)


def groups_of(families, links):
    """families joined by links -> group number per family"""
    g = {f: f for f in families}

    def root(x):
        while g[x] != x:
            x = g[x]
        return x
    for a, b in links:
        if a in g and b in g:
            g[root(a)] = root(b)
    return {f: root(f) for f in families}


def compute(fish, sites, C, types, family, links, c):
    """family: fish -> family ('' = none). links: list of (a, b). -> dict of tables"""
    fam = [family.get(f, "") for f in fish]
    given = types is not None
    if given:
        order = pd.Series([x for x in types if x], dtype=object).value_counts()
        names = sorted(order.index, key=lambda x: (-order[x], x))
        t = np.array([names.index(x) if x else -1 for x in types])
        V, vs = np.zeros((len(fish), 0), np.int16), []
    else:
        v = variable(C)
        V, vs = C[:, v], [s for s, q in zip(sites, v) if q]
        noise = sib_noise(V, fam)
        c = dict(c, min_different_sites=max(int(c["min_different_sites"]), int(np.ceil(c["sib_noise_factor"] * np.nan_to_num(noise)))))
        t = call_types(without_single_errors(V, c), (C >= 0).any(1), c)
        names = [f"M{k + 1}" for k in range(t.max() + 1)]
    cons = {k: consensus(V[t == k]) for k in range(len(names))}
    rows = []
    for i, f in enumerate(fish):
        d, m = differ(V[i], cons[t[i]]) if t[i] >= 0 and not given else (np.nan, np.nan)
        rows.append(dict(individual=f, family=fam[i] or "no family", type=names[t[i]] if t[i] >= 0 else "", sites_called=np.nan if given else int((C[i] >= 0).sum()),
                         variable_sites_called=np.nan if given else int((V[i] >= 0).sum()), different_from_type_consensus=d,
                         state="RUN" if t[i] >= 0 else "NOT_ASSESSED {" + ("no type given" if given else "the called sites fit more than one type" if t[i] == -2 else "too few variable sites called") + "}"))
    P = pd.DataFrame(rows)
    # families
    fams = list(dict.fromkeys(x for x in fam if x))
    fams.sort(key=fam_key)
    fam = np.array(fam, object)
    ftype, F, odd = {}, [], []
    for f in fams:
        m = np.flatnonzero((fam == f) & (t >= 0))
        n = pd.Series(t[m]).value_counts()
        top = [k for k in n.index if n[k] == n.max()] if len(n) else []
        state = "NOT_ASSESSED {no fish with a type}" if not len(m) else "one type" if len(n) == 1 else "two types, no majority" if len(top) > 1 else "fish with another type"
        ftype[f] = top[0] if len(top) == 1 else None
        if ftype[f] is not None and len(n) > 1:
            odd += [i for i in m if t[i] != ftype[f]]
        elif len(top) > 1:
            odd += list(m)
        F.append(dict(family=f, fish=int((fam == f).sum()), fish_with_type=len(m), type=names[ftype[f]] if ftype[f] is not None else "",
                      fish_of_that_type=int(n.max()) if ftype[f] is not None else np.nan, other_types="; ".join(f"{names[k]} {n[k]}" for k in n.index if k != ftype[f]), state=state))
    P["agrees_with_family"] = ["" if t[i] < 0 or not fam[i] or (fam == fam[i]).sum() < 2 or ((fam == fam[i]) & (t >= 0)).sum() < 2 else "no" if i in set(odd) else "yes" for i in range(len(fish))]
    F = pd.DataFrame(F, columns=["family", "fish", "fish_with_type", "type", "fish_of_that_type", "other_types", "state"])
    fcons = {f: consensus(V[(fam == f) & (t == ftype[f])]) if ftype[f] is not None else None for f in fams}
    links = list(dict.fromkeys(tuple(sorted((str(a), str(b)))) for a, b in links if str(a) != str(b)))
    nf = dict(zip(F.family, F.fish_of_that_type))
    L = []
    for a, b in links:
        r = dict(family_a=a, family_b=b, type_a="", type_b="", fish_a=0, fish_b=0, sites_compared=np.nan, sites_different=np.nan, other_families=np.nan, other_families_with_type=np.nan,
                 other_groups=np.nan, other_groups_with_type=np.nan, P_mother_low=np.nan, P_mother_high=np.nan, reading="", state="", caution="")
        ta, tb = ftype.get(a), ftype.get(b)
        r.update(type_a=names[ta] if ta is not None else "", type_b=names[tb] if tb is not None else "", fish_a=int(nf[a]) if ta is not None else 0, fish_b=int(nf[b]) if tb is not None else 0)
        if ta is None or tb is None:
            miss = [f for f, q in ((a, ta), (b, tb)) if q is None]
            r.update(reading="open", state="NOT_ASSESSED {no single type for " + " and ".join(miss) + "}")
            L.append(r); continue
        d, m = (np.nan, np.nan) if given else differ(fcons[a], fcons[b])
        r.update(sites_compared=m, sites_different=d)
        warn = [f"one fish only in {f}" for f, k in ((a, r["fish_a"]), (b, r["fish_b"])) if k == 1] + [f"{f} holds a fish with another type" for f in (a, b) if F.state[F.family == f].iloc[0] == "fish with another type"]
        need = 0 if given else max(1, int(np.ceil(c["min_site_share"] * V.shape[1]))) if V.shape[1] else 0
        if not given and m < need:
            r.update(reading="open", state="NOT_ASSESSED {too few sites called in both families}")
        elif ta != tb and (given or d >= limit(m, c)):
            r.update(reading="not the mother: the father, if the link is true", state="COMPUTED", P_mother_low=0.0, P_mother_high=0.0)
        elif ta != tb or (not given and d > 0):
            r.update(reading="open", state=f"NOT_ASSESSED {{the two families differ at {d} {'site' if d == 1 else 'sites'}: more than none, fewer than {limit(m, c)}, the limit for two types}}")
        else:
            other = [f for f in fams if f not in (a, b) and ftype[f] is not None]
            g = groups_of(other, links)
            k, kg = sum(ftype[f] == ta for f in other), len({g[f] for f in other if ftype[f] == ta})
            ng = len(set(g.values()))
            r.update(other_families=len(other), other_families_with_type=k, other_groups=ng, other_groups_with_type=kg)
            if not other:
                r.update(reading="open", state="NOT_ASSESSED {no other family shows how common the type is}")
            else:
                lo, hi = prob_mother(k, len(other), kg, ng, c["prior_mother"])
                r.update(P_mother_low=lo[0], P_mother_high=hi[0], state="ESTIMATED", reading="mother favoured, father not excluded" if lo[0] >= c["favoured"] else "open: the type is too common to tell")
                if len(other) < 5:
                    warn.append(f"type frequency from {len(other)} other families only")
        r["caution"] = "; ".join(warn)
        L.append(r)
    L = pd.DataFrame(L, columns=["family_a", "family_b", "type_a", "type_b", "fish_a", "fish_b", "sites_compared", "sites_different", "other_families", "other_families_with_type",
                                 "other_groups", "other_groups_with_type", "P_mother_low", "P_mother_high", "reading", "state", "caution"])
    T = []
    for k, nm in enumerate(names):
        o = [differ(cons[k], cons[j]) for j in range(len(names)) if j != k] if not given else []
        near = min((x for x in o if x[1]), key=lambda x: x[0] / x[1], default=(np.nan, np.nan))
        T.append(dict(type=nm, fish=int((t == k).sum()), families=sum(v == k for v in ftype.values()), different_sites_from_nearest_type=near[0], sites_compared=near[1],
                      least_different_sites_for_two_types=np.nan if given else c["min_different_sites"], median_differences_between_sibs=np.nan if given else noise))
    T = pd.DataFrame(T, columns=["type", "fish", "families", "different_sites_from_nearest_type", "sites_compared", "least_different_sites_for_two_types", "median_differences_between_sibs"])
    # beside the links: how often do two families WITHOUT a link share a type?
    known = [f for f in fams if ftype[f] is not None]
    ls = set(links)
    pairs = [(tuple(sorted((a, b))) in ls, ftype[a] == ftype[b]) for i, a in enumerate(known) for b in known[i + 1:]]
    R = pd.DataFrame([dict(pairs=lab, family_pairs=sum(l == w for l, _ in pairs), same_type=sum(s for l, s in pairs if l == w)) for lab, w in (("linked families", True), ("families without a link", False))])
    R["share_same_type"] = np.where(R.family_pairs > 0, R.same_type / R.family_pairs.clip(lower=1), np.nan)
    D = pd.DataFrame(V, columns=vs)
    D = D.replace({-1: "", **{k: b for k, b in enumerate(BASES)}})
    D.insert(0, "individual", fish)
    return dict(fish_types=P, family_types=F, link_parent=L, types=T, background=R, variable_sites=D)


DESC = {"fish_types": "Mitochondrial type of every fish. Type names are ranks by number of fish in this cohort. agrees_with_family = no: the fish has another mother than most of its family.",
        "family_types": "Type of every family (that of most of its fish).",
        "link_parent": "Which parent do two linked families share? Different types: not the mother. Same type: P_mother_low to P_mother_high, for a true link with one shared parent. other_groups counts families joined by links once.",
        "types": "Types of the cohort, with the nearest other type, and the limit used: it is raised when fish of one family differ, which one mother does not explain.",
        "background": "How often two families carry the same type, with and without a link. Pairs that share a family are not independent; no test is made.",
        "variable_sites": "Bases of every fish at the sites that vary in the cohort; empty = missing."}


def write(d, head, tabs, notes, c):
    lab, why = maturity.PARTS["mito"]
    os.makedirs(d, exist_ok=True)
    par = "parameters: " + ", ".join(f"{k} = {v:g}" for k, v in c.items())
    for n, t in tabs.items():
        write_tsv(t, os.path.join(d, n + ".tsv"), head(DESC[n]) + [f"maturity: {lab} {why}", par] + notes)


def check(c):
    for k in DEFAULTS:
        v = c[k]
        if not isinstance(v, (int, float)) or not np.isfinite(v) or v < 0:
            raise InputError(f"mito.{k}: a number of at least 0 is needed")
    if not 0.5 < c["major_share"] <= 1 or not 0 < c["prior_mother"] < 1 or c["error_share"] >= 1 or c["min_site_share"] > 1 or c["min_different_sites"] < 1:
        raise InputError("mito: major_share must lie above 0.5 and up to 1, prior_mother between 0 and 1, error_share below 1, min_site_share up to 1, min_different_sites at least 1")
    return c


def write_mito(run):
    """folder mitochondria/ of a run"""
    c = check({k: run.cfg["mito"][k] for k in DEFAULTS})
    d = os.path.join(run.out, FOLDER)
    path = getattr(run.a, "mito", None)
    layer = [("mitochondrial types", "NOT_RUN", "{no --mito input}")]
    if path:
        fish, sites, C, types, notes = read_calls(path, getattr(run.a, "mito_contig", None), c["min_depth"], c["major_share"])
        use = {str(x) for x in run.analysis}
        k = [i for i, f in enumerate(fish) if f in use]
        if not k:
            raise InputError(f"--mito: none of its {len(fish)} fish is in the analysis set (first: {', '.join(fish[:5])}); names must be written the same way")
        M = run.t.get("families", {}).get("membership")
        fam = {} if M is None else {str(a): "" if b == "unassigned" else str(b) for a, b in zip(M.individual, M.family)}
        E = run.t.get("network", {}).get("links")
        links = [] if E is None else [(a, b) for a, b, s in zip(E.unit_a, E.unit_b, E.status) if s != "rejected"]
        notes = notes + [f"fish of {os.path.basename(path)}: {len(k)} in the analysis set, {len(fish) - len(k)} not"]
        tabs = compute([fish[i] for i in k], sites, C[k], None if types is None else [types[i] for i in k], fam, links, c)
        write(d, run.header, tabs, notes, c)
        layer = [("mitochondrial types", "RUN", ""), ("shared parent of linked families", "RUN" if len(tabs["link_parent"]) else "NOT_RUN", "" if len(tabs["link_parent"]) else "{no link between families}")]
    os.makedirs(d, exist_ok=True)
    write_tsv(pd.DataFrame(layer, columns=["layer", "state", "reason"]), os.path.join(d, "layers.tsv"), run.header("Layers of this folder that ran, and the missing input of those that did not."))


# ------------------------------------------------------------------ command
def add_parser(sub):
    p = sub.add_parser("mito", help="[EXPERIMENTAL] mitochondrial types: which parent linked families share (mother or father), and fish with another mother than their family")
    p.add_argument("--mito", required=True, metavar="FILE", help="VCF on the mitochondrial sequence, read counts (individual, pos, A, C, G, T), aligned FASTA, or a table individual, type")
    p.add_argument("--mito-contig", metavar="NAME", help="mitochondrial sequence of the VCF, when the file holds others")
    p.add_argument("--families", required=True, metavar="TSV", help="columns individual, family")
    p.add_argument("--links", metavar="TSV", help="linked families (family_a, family_b, or unit_a, unit_b as in 05_network/network_links.tsv; rows with status rejected are left out)")
    p.add_argument("--min-depth", type=int, default=DEFAULTS["min_depth"], help="reads needed to call a base (default 2)")
    p.add_argument("--major-share", type=float, default=DEFAULTS["major_share"], help="share of the reads the main base needs (default 0.8)")
    p.add_argument("--min-different-sites", type=int, default=DEFAULTS["min_different_sites"], help="two types differ at this many sites or more (default 3)")
    p.add_argument("--error-share", type=float, default=DEFAULTS["error_share"], help="and at more than this share of the variable sites compared (default 0.02)")
    p.add_argument("--sib-noise-factor", type=float, default=DEFAULTS["sib_noise_factor"], help="and at this many times the median difference between two fish of one family, which is noise (default 4; 0 = off)")
    p.add_argument("--min-site-share", type=float, default=DEFAULTS["min_site_share"], help="share of the variable sites a fish needs (default 0.1); its bases must also fit one type only")
    p.add_argument("--prior-mother", type=float, default=DEFAULTS["prior_mother"], help="probability of a shared mother before the test (default 0.5; higher where one female is used with several males)")
    p.add_argument("--favoured", type=float, default=DEFAULTS["favoured"], help="the mother is called favoured when the smallest estimate reaches this (default 0.75)")
    p.add_argument("--no-figures", action="store_true")
    p.add_argument("--out", default="broodlink_mito", metavar="DIR")


def read_links(path):
    t = read_text_table(path)
    a, b = next(((x, y) for x, y in (("family_a", "family_b"), ("unit_a", "unit_b"), ("family1", "family2")) if x in t and y in t), (None, None))
    if a is None:
        raise InputError("--links: columns family_a and family_b are needed")
    if "status" in t:
        t = t[t.status != "rejected"]
    return list(zip(t[a].str.strip(), t[b].str.strip()))


def main(a):
    import hashlib
    from types import SimpleNamespace
    from . import __version__
    c = check({k: getattr(a, k) for k in DEFAULTS})
    fish, sites, C, types, notes = read_calls(a.mito, a.mito_contig, c["min_depth"], c["major_share"])
    t = read_text_table(a.families)
    ic, fc = _col(t, ID_COLS), _col(t, ("family", "family_label", "unit"))
    if ic is None or fc is None:
        raise InputError("--families: columns individual and family are needed")
    if t[ic].duplicated().any():
        raise InputError("--families: a fish occurs twice")
    fam = {f.strip(): "" if g.strip().lower() in ("", "na", "nan", "none", "unassigned", "-1") or g.startswith("S_") else g.strip() for f, g in zip(t[ic], t[fc])}
    n = sum(f in fam for f in fish)
    if not n:
        raise InputError("--families: none of its fish is in --mito; names must be written the same way")
    links = read_links(a.links) if a.links else []
    lost = sorted({x for q in links for x in q} - set(fam.values()))
    if lost:
        notes.append(f"{len(lost)} families of --links have no fish in --families: {', '.join(lost[:5])}")
    notes.append(f"{len(fish) - n} fish of --mito are not in --families; {len(fam) - n} fish of --families are not in --mito")
    tabs = compute(fish, sites, C, types, fam, links, c)
    md = "; ".join(f"{k}={os.path.basename(p)} md5 {hashlib.md5(open(p, 'rb').read()).hexdigest()}" for k, p in (("mito", a.mito), ("families", a.families), ("links", a.links)) if p)
    d = os.path.join(a.out, FOLDER)
    write(d, lambda s: [f"broodlink {__version__} mito", s, "inputs: " + md], tabs, notes, c)
    if not a.no_figures:
        from .figures import _save, generic
        from .figures.mito import fig_types
        plt = generic._plt()
        r = fig_types(SimpleNamespace(out=a.out), plt)
        for s, fig, *_ in (r if isinstance(r, list) else []):
            _save(fig, d, "mitochondrial_types" + (f"_{s}" if s else ""), 450)
            plt.close(fig)
    L, F = tabs["link_parent"], tabs["family_types"]
    print(f"{len(tabs['types'])} types in {int((tabs['fish_types'].type != '').sum())} fish of {len(F)} families; {int((tabs['fish_types'].agrees_with_family == 'no').sum())} fish disagree with their family")
    for r in L.itertuples():
        print(f"{r.family_a} - {r.family_b}: {r.reading}" + (f" (P mother {r.P_mother_low:.2f} to {r.P_mother_high:.2f})" if r.state == "ESTIMATED" else f" [{r.state}]" if r.state != "COMPUTED" else "") + (f"; {r.caution}" if r.caution else ""))
