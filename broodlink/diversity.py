"""Three tables of folder breeding/ about the inversions and the pedigree components (port of WL97 / WL104, B04, B06, B08, and of the marker
priority of the hatchery manuscript).

component_diversity       per interval: genotype entropy (divided by ln 3) = part inside the components + part between them; heterokaryotypes:
                          HT - HO = (HT - HS) + (HS - HO). NEG-: component labels permuted over whole families.
sampling_schemes          how many of the variant states are recovered when n fish are kept, chosen at random, one per family, one per
                          component, or family by family. Which fish to keep when not all can be kept.
marker_priority           which inversions to genotype first. Flags: rare arrangement, departure from Hardy-Weinberg proportions in unrelated
                          fish; P1 flagged with a marker, P2 flagged without one, P3 not flagged with a marker, P4 neither. A planning order,
                          not a breeding value. The manuscript used two more flags (diversity of the arrangement, immune genes): they need
                          inputs that a run does not have."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .crossing import NO_GROUP, distinct_groupings
from .io import has_reference_genotypes, warn_draws
from .nomination import bh


def _entropy(c):
    n = c.sum(-1, keepdims=True)
    p = c / np.maximum(n, 1)
    return -(np.where(p > 0, p * np.log(np.where(p > 0, p, 1)), 0)).sum(-1) / np.log(3)


def _parts(C):
    """C: ... x component x (0, 1, 2) counts -> H total, H within, between; HT, HS, HO"""
    n = C.sum(-1)
    N = np.maximum(n.sum(-1), 1)
    T = C.sum(-2)
    ht, hw = _entropy(T), (_entropy(C) * n).sum(-1) / N
    p, pt = (C[..., 1] + 2 * C[..., 2]) / np.maximum(2 * n, 1), (T[..., 1] + 2 * T[..., 2]) / (2 * N)
    return ht, hw, ht - hw, 2 * pt * (1 - pt), (2 * p * (1 - p) * n).sum(-1) / N, T[..., 1] / N


def component_diversity(K, names, family, comp, permutations, seed):
    use = np.flatnonzero((comp != NO_GROUP) & (family != ""))
    fams = sorted(set(family[use]))
    groups = sorted(set(comp[use]))
    if len(groups) < 2 or len(fams) < 4:
        return pd.DataFrame([dict(state="NOT_ASSESSED {fewer than 2 components or 4 families}")])
    fx = np.searchsorted(fams, family[use])
    F = np.zeros((K.shape[1], len(fams), 3))                     # interval x family x genotype
    for g in range(3):
        for k in range(K.shape[1]):
            F[k, :, g] = np.bincount(fx, K[use, k] == g, len(fams))
    lab = np.array([groups.index(comp[use][fx == f][0]) for f in range(len(fams))])
    one = np.eye(len(groups))
    count = lambda x: np.einsum("kfg,fc->kcg", F, one[x])
    ht, hw, icc, HT, HS, HO = _parts(count(lab))
    rng = np.random.default_rng([seed, 4])
    nul = [_parts(count(rng.permutation(lab))) for _ in range(permutations)]
    a, b = np.array([x[2] for x in nul]), np.array([x[3] - x[4] for x in nul])
    P = (1 + (a >= icc - 1e-12).sum(0)) / (permutations + 1)
    Q = (1 + (b >= HT - HS - 1e-12).sum(0)) / (permutations + 1)
    D = pd.DataFrame(dict(interval=names, individuals=F.sum((1, 2)).astype(int), families=len(fams), components=len(groups), entropy_total=ht, entropy_within_components=hw, entropy_between_components=icc,
                             between_null_median=np.median(a, 0), between_null_95=np.percentile(a, 95, 0), P_between=P, q_between=bh(P), HT=HT, HS=HS, HO=HO, HT_minus_HS=HT - HS, HS_minus_HO=HS - HO,
                             HT_minus_HS_null_median=np.median(b, 0), HT_minus_HS_null_95=np.percentile(b, 95, 0), P_HT_minus_HS=Q, q_HT_minus_HS=bh(Q), permutations=permutations, state="COMPUTED"))
    warn_draws(D, permutations, len(D), distinct_groupings(lab), what="component diversity, P_between and P_HT_minus_HS")
    return D


def _orders(family, comp, scheme, rng):
    n = len(family)
    r = rng.permutation(n)
    if scheme == "random":
        return r
    lab = comp if scheme == "one per component" else family
    if scheme == "family by family":
        rank = {f: k for k, f in enumerate(rng.permutation(sorted(set(lab))))}
        return r[np.argsort([rank[lab[x]] for x in r], kind="stable")]
    seen, turn = {}, np.zeros(n, int)                            # round robin: the k-th fish of every group comes in round k
    for k, x in enumerate(r):
        turn[k] = seen[lab[x]] = seen.get(lab[x], -1) + 1
    return r[np.argsort(turn, kind="stable")]


def sampling(states, family, comp, orders, seed):
    """states: {metric: bool matrix, state x fish} -> table metric x scheme x n"""
    rows, need = [], []
    n = len(family)
    for metric, S in states.items():
        S = S[S.any(1)]
        if not len(S):
            continue
        for k, scheme in enumerate(("random", "one per family", "one per component", "family by family")):
            rng = np.random.default_rng([seed, 6, k])
            C = np.zeros((orders, n))
            for o in range(orders):
                at = np.empty(n, int)
                at[_orders(family, comp, scheme, rng)] = np.arange(n)
                C[o] = np.cumsum(np.bincount(np.where(S, at, n).min(1), minlength=n)[:n])
            lo, hi = np.percentile(C, [2.5, 97.5], 0)
            mean = C.mean(0)
            rows.append(pd.DataFrame(dict(metric=metric, scheme=scheme, n_individuals=np.arange(1, n + 1), states_mean=mean, states_2_5=lo, states_97_5=hi, states_total=len(S), share_mean=mean / len(S))))
            need.append(dict(metric=metric, scheme=scheme, states_total=len(S), **{f"individuals_for_{q}pct": int(np.argmax(mean >= q / 100 * len(S) - 1e-9)) + 1 for q in (50, 90, 99)}, orders=orders))
    return (pd.concat(rows, ignore_index=True), pd.DataFrame(need)) if rows else (pd.DataFrame(), pd.DataFrame())


def variant_states(K, names, sets, fish, max_missing, rare, cap, seed):
    """arrangements, karyotypes, and carried variants of each SV class (common and rare in these fish)"""
    n = len(fish)
    out = {"arrangements": np.concatenate([(K <= 1).T, ((K >= 1) & np.isfinite(K)).T]), "karyotypes": np.concatenate([(K == g).T for g in (0, 1, 2)])}
    for m in sets:
        if m.klass not in ("DEL", "DUP", "INS") or not set(fish) <= set(m.samples) or not has_reference_genotypes(m):
            continue
        G = m.G[:, [m.samples.index(f) for f in fish]]
        c = (G > 0).sum(1)
        ok = ((G < 0).mean(1) <= max_missing) & (c > 0)
        for name, w in ((f"{m.name}", ok), (f"{m.name}, carried by fewer than {rare:.0%} of the fish", ok & (c < rare * n))):
            r = np.flatnonzero(w)
            if len(r) > cap:
                r = np.sort(np.random.default_rng([seed, 8]).choice(r, cap, replace=False))
            if len(r):
                out[name] = G[r] > 0
    return out


def hwe_exact(n0, n1, n2):
    """exact test of Hardy-Weinberg proportions (Wigginton et al. 2005)"""
    n, a = n0 + n1 + n2, min(2 * n0 + n1, 2 * n2 + n1)
    if not n or not a:
        return np.nan
    from scipy.special import gammaln
    h = np.arange(a % 2, a + 1, 2)
    r, c = (a - h) // 2, n - h - (a - h) // 2
    lp = h * np.log(2) - gammaln(h + 1) - gammaln(r + 1) - gammaln(c + 1)
    p = np.exp(lp - lp.max())
    p /= p.sum()
    return float(min(1, p[p <= p[h == n1][0] * (1 + 1e-9)].sum()))


def priority(K, names, unrelated, markers, rare=(.30, .35, .40), hwe=(.01, .05, .10)):
    """markers: {interval: 'main' | 'relaxed' | 'insertion' | 'no product at the locus'}"""
    rows = []
    for k, name in enumerate(names):
        c = [int((K[:, k] == g).sum()) for g in range(3)]
        u = [int((K[unrelated, k] == g).sum()) for g in range(3)]
        p = (c[1] + 2 * c[2]) / (2 * sum(c)) if sum(c) else np.nan
        rows.append(dict(interval=name, n_class_0=c[0], n_heterokaryotypes=c[1], n_class_2=c[2], frequency_class_2=p, rarer_arrangement_frequency=min(p, 1 - p), unrelated_individuals=sum(u), P_hardy_weinberg=hwe_exact(*u),
                         marker=markers.get(name, "none")))
    T = pd.DataFrame(rows)
    T["q_hardy_weinberg"] = np.nan
    ok = T.P_hardy_weinberg.notna()
    T.loc[ok, "q_hardy_weinberg"] = bh(T.P_hardy_weinberg[ok].to_numpy())
    grade = lambda v, cut, strict: next((g for g, x in zip(("strict", "medium", "lenient"), cut) if (v < x if strict else v <= x)), "")
    T["flag_rare_arrangement"] = [grade(v, rare, True) for v in T.rarer_arrangement_frequency]
    T["flag_hardy_weinberg"] = [grade(v, hwe, False) for v in T.q_hardy_weinberg]
    good, flag = T.marker.isin(["main", "relaxed", "insertion"]), (T.flag_rare_arrangement == "strict") | (T.flag_hardy_weinberg == "strict")
    T["priority"] = np.select([flag & good, flag, good], ["P1 genotype first", "P2 find a marker first", "P3 routine"], "P4 routine, no marker")
    return T.sort_values(["priority", "rarer_arrangement_frequency"], kind="stable").reset_index(drop=True)
