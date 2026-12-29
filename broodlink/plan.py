"""`broodlink plan`: which fish to cross with which, on one page.

Three ways in:
  broodlink plan fish.vcf --reference genome.fa            sequenced fish: every step of BroodLink, then the page
  broodlink plan fish.vcf --markers markers.tsv            a few genotyped fish: inversion types read at known marker variants
  broodlink plan --bands bands.tsv --markers markers.tsv   PCR results only: short / long / both band per fish and marker
Out: START_HERE.html (one file, opens without internet) and the tables behind it. Every `broodlink run` writes the same page.

For each possible cross, from Mendel's rules only:
  inversion mix     share of the inversions at which an offspring is expected to carry one copy of each type (heterokaryotype)
  heterozygosity    share of the genotyped sites at which an offspring is expected to be heterozygous
  inbreeding        expected inbreeding coefficient of the offspring = kinship of the two parents
Related fish are not paired. Nothing here predicts growth, survival or any other performance."""
from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd

from . import crossing
from .io import InputError, detail, expand, has_reference_genotypes, log, read_samples, read_text_table, read_variants, write_tsv

GOALS = {"both": "Both (suggested)", "mix": "Most inversion mix", "het": "Most heterozygosity"}
TILE = 250                                                       # fish up to which the page holds every pair


# ------------------------------------------------------------------------------------------------ inputs
def king(G):
    """KING-robust kinship (Manichaikul et al. 2010) from genotypes, sites x fish (< 0 missing); needs no allele frequencies, so it works
    for a few fish -> kinship matrix, sites used per pair"""
    ok = (G >= 0).astype(np.float32)
    het, a0, a2 = ((G == k).astype(np.float32) for k in (1, 0, 2))
    hh, opp = het.T @ het, a0.T @ a2
    opp = opp + opp.T
    hi = het.T @ ok                                              # heterozygous in i, called in j
    with np.errstate(invalid="ignore", divide="ignore"):
        k = (hh - 2 * opp) / (2 * np.minimum(hi, hi.T)) + .5 - .25 * (hi + hi.T) / np.minimum(hi, hi.T)
    return k, ok.T @ ok


def offspring_heterozygosity(D):
    """D: sites x fish, dosage 0..2 (NaN missing) -> fish x fish expected share of heterozygous sites in the offspring"""
    ok = np.isfinite(D)
    P, M = np.where(ok, D, 0).astype(np.float32) / 2, ok.astype(np.float32)
    n = M.T @ M
    s = P.T @ M
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(n > 0, (s + s.T - 2 * P.T @ P) / n, np.nan), n


def read_markers(path):
    """marker table of a run (pcr_primers.tsv, pcr_insertion_primers.tsv) or any table with the columns marker, interval, short_band_on
    (class_0 / class_2, STD / INV) -> marker, interval, chrom, pos, variant_id, short_2 (the short band marks class 2), alt (long, short, or ''
    when the table does not say which allele the ALT of the VCF is), sizes"""
    d = read_text_table(path)
    col = next((c for c in ("arrangement_with_deletion", "arrangement_with_insertion", "short_band_on") if c in d), None)
    if col is None or "interval" not in d:
        raise InputError("--markers: the columns interval and arrangement_with_deletion, arrangement_with_insertion or short_band_on are needed")
    two = {"class2", "2", "inv", "b"}
    word = {re.sub(r"[ _-]", "", x.lower()) for x in d[col]}
    if not word <= two | {"class0", "0", "std", "a"}:
        raise InputError(f"--markers: {col} must be class_0 / class_2 (or STD / INV)")
    alt2 = d[col].str.lower().str.replace(r"[ _-]", "", regex=True).isin(two)
    ins = col == "arrangement_with_insertion"
    n = lambda *c: next((pd.to_numeric(d[x], errors="coerce") for x in c if x in d), pd.Series(np.nan, d.index))
    if "assay" in d and (d.assay == "presence").any():
        keep = d.assay != "presence"
        detail(f"--markers: {(~keep).sum()} presence assays left out (one band cannot tell one copy from two)")
        d, alt2 = d[keep], alt2[keep]
    return pd.DataFrame(dict(marker=d["marker"] if "marker" in d else d.interval, interval=d.interval, chrom=d["chrom"] if "chrom" in d else "", pos=n("start", "pos_1based"),
                             variant_id=d["variant_id_full"] if "variant_id_full" in d else d["variant_id"] if "variant_id" in d else "", short_2=alt2 != ins,
                             alt="long" if ins else "" if col == "short_band_on" else "short", short_bp=n("product_with_deletion_bp", "product_without_insertion_bp", "short_bp"),
                             long_bp=n("product_without_deletion_bp", "product_with_insertion_bp", "long_bp"), forward_primer=d["forward_primer"] if "forward_primer" in d else "",
                             reverse_primer=d["reverse_primer"] if "reverse_primer" in d else "")).reset_index(drop=True)


def alt_band(s, x):
    """is the ALT allele of record x the longer or the shorter one? '' when the record does not say"""
    if s.klass in ("INS", "DUP") or (s.chrom[x], int(s.pos[x]), s.ids[x]) in s.ins:
        return "long"
    return "short" if s.klass == "DEL" or (s.klass in ("INDEL", "SNP_INDEL", "SV") and s.end[x] > s.pos[x]) else ""


def band(x, short_bp, long_bp):
    """'short', 'long', 'both' (or S, L, SL, or sizes in bp such as 114, 1734, 114/1734) -> copies of the short band, NaN when empty"""
    t = re.sub(r"\s", "", str(x).lower())
    if t in ("", "nan", "na", "?", "-", "fail", "failed", "."):
        return np.nan
    if t in ("s", "short"):
        return 2.0
    if t in ("l", "long"):
        return 0.0
    if t in ("both", "sl", "ls", "s/l", "l/s", "short/long", "long/short", "het"):
        return 1.0
    v = [float(q) for q in re.findall(r"\d+(?:\.\d+)?", t)]
    if v and np.isfinite(short_bp) and np.isfinite(long_bp):
        k = []
        for q in v:
            m = [abs(q - b) <= .1 * b for b in (short_bp, long_bp)]
            if m[0] == m[1]:
                raise InputError(f"band of {q:g} bp fits neither or both of the expected sizes {short_bp:g} and {long_bp:g}")
            k.append(m[0])
        return 2.0 if all(k) else 0.0 if not any(k) else 1.0
    raise InputError(f"band '{x}' not understood: write short, long, both, a size in bp, or leave the cell empty")


def karyotypes(M, copies):
    """marker rows + copies of the short band or of the alternative allele (markers x fish) -> fish x intervals; markers of one interval that
    disagree in a fish give no call"""
    ivs = list(dict.fromkeys(M.interval))
    K, bad = np.full((copies.shape[1], len(ivs)), np.nan), []
    for c, iv in enumerate(ivs):
        x = copies[(M.interval == iv).to_numpy()]
        lo, hi = np.nanmin(np.where(np.isnan(x), 9, x), 0), np.nanmax(np.where(np.isnan(x), -1, x), 0)
        K[:, c] = np.where((hi >= 0) & (lo == hi), hi, np.nan)
        bad += [(f, iv) for f in np.flatnonzero((hi >= 0) & (lo != hi))]
    return ivs, K, bad


# ------------------------------------------------------------------------------------------------ the plan
def rank01(x, m):
    """percentile rank among the allowed pairs (ties share their mean rank)"""
    r = np.full(len(x), np.nan)
    v = m & np.isfinite(x)
    r[v] = pd.Series(x[v]).rank(pct=True)
    return r


def pair(i, j, w, m, sex, uses):
    """exact best pairing (largest total w, as many crosses as possible). Known sexes: every female once, every male up to `uses` times"""
    if sex is None:
        return crossing.match(i, j, np.where(np.isfinite(w), -w, np.nan), m)
    from scipy.optimize import linear_sum_assignment
    F, Ma = np.flatnonzero(sex == "F"), np.repeat(np.flatnonzero(sex == "M"), uses)
    if not len(F) or not len(Ma):
        return np.zeros(0, int)
    n, big = len(sex), 1e6
    at = np.full((n, n), -1)
    at[i, j] = at[j, i] = np.arange(len(i))
    k = at[np.ix_(F, Ma)]
    c = np.where((k >= 0) & m[k] & np.isfinite(w[k]), -w[k], big)
    a, b = linear_sum_assignment(c)
    return np.sort(k[a, b][c[a, b] < big])


def build(fish, K, names, theta=None, H=None, family=None, sex=None, focal=(), kin_max=.0884, male_uses=1, partners=5):
    """-> dict(pairs, crosses, partners, inversions, notes). theta, H: fish x fish or None."""
    n, notes = len(fish), []
    if n < 2:
        raise InputError("at least two fish are needed")
    fish = [str(f) for f in fish]
    family = np.array([""] * n, object) if family is None else np.asarray(family, object)
    i, j = np.triu_indices(n, 1)
    other = [k for k in range(len(names)) if names[k] not in set(focal)]          # none left: only the focal ones are ranked
    P = K / 2.0
    Q = P[i] * (1 - P[j]) + (1 - P[i]) * P[j]
    ok = np.isfinite(Q)
    nm = ok[:, other].sum(1)
    mix = np.where(nm > 0, np.nansum(Q[:, other], 1) / np.maximum(nm, 1), np.nan)
    th = theta[i, j].astype(float) if theta is not None else np.full(len(i), np.nan)
    same = (family[i] == family[j]) & (family[i] != "")
    known = np.isfinite(th)
    m = np.where(known, th < kin_max, ~same) & ~same
    state = np.where(same, "same family", np.where(known, np.where(m, "unrelated", "related"), "kinship not known"))
    if sex is not None:
        opp = ((sex[i] == "M") & (sex[j] == "F")) | ((sex[i] == "F") & (sex[j] == "M"))
        m &= opp
        state = np.where(opp | (state == "related") | (state == "same family"), state, "same or unknown sex")
        if (sex == "?").any():
            notes.append(f"{int((sex == '?').sum())} fish have no declared sex and are not paired.")
    else:
        notes.append("Sex is not declared: check that every suggested cross is a male and a female, or give --samples with a column sex.")
    if not known.any():
        notes.append("KINSHIP IS NOT KNOWN. A few PCR markers cannot tell relatives apart" + (": only fish of the same declared family are kept apart." if (family != "").any() else ", and no family was declared: do not cross fish of "
                     "the same spawn or tank."))
    elif not known.all():
        notes.append(f"{int((~known).sum())} pairs have no kinship value.")
    het = H[i, j] if H is not None else (1 - np.maximum(th, 0) if known.any() else np.full(len(i), np.nan))
    if H is None and known.any():
        notes.append("No genome-wide genotypes: heterozygosity is given relative to a cross of unrelated fish (1 - kinship).")
    T = pd.DataFrame(dict(fish_1=np.array(fish, object)[i], fish_2=np.array(fish, object)[j], inversion_mix=mix, inversions_compared=nm, expected_heterozygosity=het, expected_inbreeding=np.where(known, np.maximum(th, 0), np.nan),
                          state=state, allowed=m))
    parts = [rank01(x, m) for x in (mix, het) if np.isfinite(x[m]).any()]
    if len(focal):
        fc = [names.index(x) for x in focal]
        T["expected_focal_heterokaryotypes"] = np.where(ok[:, fc].all(1), Q[:, fc].sum(1), np.nan)
        parts.append(rank01(-T.expected_focal_heterokaryotypes.to_numpy(), m))
        notes.append(f"{len(focal)} inversions to keep unmixed (declared): left out of the inversion mix, and few mixed ones count as good.")
    T["score"] = np.mean(parts, 0) if parts else np.nan
    if sex is not None:                                          # female first
        sw = sex[i] == "M"
        T.loc[sw, ["fish_1", "fish_2"]] = T.loc[sw, ["fish_2", "fish_1"]].to_numpy()
    W = {"both": T.score.to_numpy(), "mix": mix + 1e-6 * np.nan_to_num(het), "het": het + 1e-6 * np.nan_to_num(mix)}
    crosses, summary = [], []
    if n > 600 and sex is None:
        notes.append(f"No list of crosses: {n} fish without sexes (limit 600; with sexes there is no limit). The best partners of each fish are given.")
    elif not m.any():
        notes.append("No pair passes the rules: no cross is suggested.")
    else:
        for g, w in W.items():
            if not np.isfinite(w[m]).any():
                continue
            s = pair(i, j, w, m, sex, male_uses)
            c = T.iloc[s].assign(goal=g).sort_values("score", ascending=False, kind="stable")
            c.insert(0, "cross", np.arange(1, len(c) + 1))
            crosses.append(c)
            summary.append(dict(goal=g, crosses=len(c), fish_used=len(set(c.fish_1) | set(c.fish_2)), inversion_mix=c.inversion_mix.mean(), expected_heterozygosity=c.expected_heterozygosity.mean(),
                                expected_inbreeding=c.expected_inbreeding.mean()))
        a = T[m]
        summary.append(dict(goal="average allowed cross", crosses=len(a), fish_used=len(set(a.fish_1) | set(a.fish_2)), inversion_mix=a.inversion_mix.mean(), expected_heterozygosity=a.expected_heterozygosity.mean(),
                            expected_inbreeding=a.expected_inbreeding.mean()))
        lone = n - summary[0]["fish_used"]
        if lone:
            notes.append(f"{lone} fish have no cross in the suggested plan (no allowed partner left, or more of one sex).")
    best = []
    for f in range(n):
        r = np.flatnonzero(((i == f) | (j == f)) & m & np.isfinite(T.score.to_numpy()))
        other = np.array([fish[j[k] if i[k] == f else i[k]] for k in r], object)
        sc = T.score.to_numpy()[r]
        for q, k in enumerate(r[np.lexsort((other.astype(str), -sc))][:partners] if len(r) else [], 1):                # equal scores: by fish id
            best.append(dict(fish=fish[f], rank=q, partner=fish[j[k] if i[k] == f else i[k]], **{c: T[c].iloc[k] for c in ("inversion_mix", "expected_heterozygosity", "expected_inbreeding", "score")},
                             partners_with_this_score=int(np.isclose(sc, T.score.iloc[k], rtol=0, atol=1e-12).sum())))
    inv = []
    for k, name in enumerate(names):
        c = [int((K[:, k] == v).sum()) for v in (0, 1, 2)]
        t = sum(c)
        p = (c[1] + 2 * c[2]) / (2 * t) if t else np.nan
        inv.append(dict(inversion=name, fish_00=c[0], fish_01=c[1], fish_11=c[2], not_called=n - t, frequency_type_1=p,
                        alert="not called" if not t else "only one type in these fish" if p in (0, 1) else "one type is rare (< 10 %): keep its carriers" if min(p, 1 - p) < .1 else ""))
    return dict(fish=fish, i=i, j=j, pairs=T, crosses=pd.concat(crosses, ignore_index=True) if crosses else pd.DataFrame(columns=["cross", *T.columns, "goal"]), summary=pd.DataFrame(summary), partners=pd.DataFrame(best),
                inversions=pd.DataFrame(inv), notes=notes, family=family, sex=sex, kin_max=kin_max, known=bool(known.any()), measured_het=H is not None)


# ------------------------------------------------------------------------------------------------ output
def write(res, out, primers=None, labels=("type 0", "type 1"), title="Crossing plan", tables="", head=()):
    """tables + START_HERE.html. primers: DataFrame marker, inversion, forward_primer, reverse_primer, band_0, band_1 or None"""
    d = os.path.join(out, tables) if tables else out
    os.makedirs(d, exist_ok=True)
    h = list(head) + ["Mendelian expectations; planning aid, no cross was tested. inversion_mix: share of the inversions expected heterokaryotypic in an offspring; expected_inbreeding: kinship of the parents."] + ["note: " + x for x in res["notes"]]
    for name, k in (("suggested_crosses", "crosses"), ("suggested_crosses_summary", "summary"), ("best_partners", "partners"), ("inversions_in_your_fish", "inversions"), ("all_pairs", "pairs")):
        write_tsv(res[k], os.path.join(d, name + ".tsv"), h)
    with open(os.path.join(out, "START_HERE.html"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(page(res, primers, labels, title, tables))
    log(f"crossing plan: open {os.path.join(out, 'START_HERE.html')}")


def _num(x, d=3):
    return None if x is None or not np.isfinite(x) else round(float(x), d)


def page(res, primers, labels, title, tables):
    T, n = res["pairs"], len(res["fish"])
    fam = res["family"]
    order = sorted(range(n), key=lambda f: (fam[f] == "", str(fam[f]), res["fish"][f]))
    use = np.arange(len(T)) if n <= TILE else np.sort(np.random.default_rng(1).choice(len(T), min(len(T), 20000), replace=False))
    st = {s: k for k, s in enumerate(("unrelated", "kinship not known", "related", "same family", "same or unknown sex"))}
    pr = [] if primers is None else [[None if isinstance(v, float) and not np.isfinite(v) else v for v in r] for r in primers.astype(object).values.tolist()]
    data = dict(title=title, fish=res["fish"], fam=[str(x) for x in fam], sex=None if res["sex"] is None else list(res["sex"]), order=order, all=n <= TILE, known=res["known"], measured=res["measured_het"], kin=res["kin_max"], labels=list(labels),
                pairs=[[int(res["i"][k]), int(res["j"][k]), _num(T.inversion_mix.iloc[k]), _num(T.expected_heterozygosity.iloc[k], 4), _num(T.expected_inbreeding.iloc[k]), int(T.allowed.iloc[k]), st[T.state.iloc[k]], _num(T.score.iloc[k])] for k in use],
                states=list(st), goals=GOALS, crosses={g: [[r.fish_1, r.fish_2, _num(r.inversion_mix), int(r.inversions_compared), _num(r.expected_heterozygosity, 4), _num(r.expected_inbreeding)] for r in c.itertuples()] for g, c in res["crosses"].groupby("goal")},
                summary=[[r.goal, int(r.crosses), int(r.fish_used), _num(r.inversion_mix), _num(r.expected_heterozygosity, 4), _num(r.expected_inbreeding)] for r in res["summary"].itertuples()],
                partners=[[r.fish, r.partner, _num(r.inversion_mix), _num(r.expected_heterozygosity, 4), _num(r.expected_inbreeding)] for r in res["partners"].itertuples()],
                inv=[[r.inversion, r.fish_00, r.fish_01, r.fish_11, r.not_called, r.alert] for r in res["inversions"].itertuples()], primers=pr, notes=res["notes"], tables=(tables + "/") if tables else "")
    with open(os.path.join(os.path.dirname(__file__), "plan_page.html"), encoding="utf-8") as fh:
        return fh.read().replace("/*DATA*/null", json.dumps(data, separators=(",", ":"), ensure_ascii=False).replace("<", "\\u003c"))


def primer_rows(markers):
    """read_markers table -> what the page shows"""
    m = markers[markers.forward_primer != ""]
    if not len(m):
        return None
    return pd.DataFrame(dict(marker=m.marker, inversion=m.interval, forward=m.forward_primer, reverse=m.reverse_primer, band_0=np.where(m.short_2, m.long_bp, m.short_bp), band_1=np.where(m.short_2, m.short_bp, m.long_bp)))


def dosage_of(sets, fish, seed, limit=20000):
    """dosage of the best genome-wide set (SNPs first), sites x fish in the order of `fish` -> (dosage, genotypes, name) or None"""
    order = {"SNP": 0, "SNP_INDEL": 0, "INDEL": 1, "DEL": 2}
    s = sorted((m for m in sets if m.klass in order), key=lambda m: (order[m.klass], -m.n, m.name))
    s = [m for m in s if m.n >= 200 and has_reference_genotypes(m) and set(fish) <= set(m.samples)]
    if not s:
        return None
    m = s[0]
    if m.n > limit:
        m = m.subset_markers(np.sort(np.random.default_rng([seed, 77]).choice(m.n, limit, replace=False)))
    ix = [m.samples.index(f) for f in fish]
    return m.dosage()[:, ix], m.G[:, ix], m.klass


def from_run(run, fish, family, theta, focal):
    """page of a full run"""
    W = run.t["haplotypes"]["genotypes"]
    names = [x for x in W.columns if x != "individual"]
    K = W.set_index(W.individual.astype(str))[names].reindex(fish).apply(pd.to_numeric, errors="coerce").to_numpy(float)
    K[K < 0] = np.nan
    q = dosage_of(getattr(run, "sets", []) or [], fish, run.seed)
    sm = getattr(run, "samples_meta", None)
    sex = None
    if sm is not None and "sex" in sm:
        s = dict(zip(sm.id.astype(str), sm.sex.astype(str).str.upper().str[:1]))
        sex = np.array([s.get(f, "?") if s.get(f, "?") in ("M", "F") else "?" for f in fish], object)
        sex = sex if (sex == "M").any() and (sex == "F").any() else None
    c = run.cfg["breeding"]
    sd = getattr(run.a, "site_dosage", None)
    H = site_heterozygosity(sd, fish) if sd else None if q is None else offspring_heterozygosity(q[0])[0]
    res = build(fish, K, names, theta, H, family, sex, focal, c["kin_max"] if c["kin_max"] is not None else run.cfg["nomination"]["theta_min"],
                int(c["male_uses"]))
    tabs = []
    for key in ("primers", "insertion_primers"):
        t = run.t.get("pcr", {}).get(key)
        if t is not None and len(t):
            p = os.path.join(run.out, "10_pcr_markers", "pcr_primers.tsv" if key == "primers" else "pcr_insertion_primers.tsv")
            tabs.append(read_markers(p))
    P = primer_rows(pd.concat(tabs, ignore_index=True)) if tabs else None
    write(res, run.out, P, tuple(getattr(run.a, "type_names", None) or ()) or (run.cfg["exports"]["class_0_label"].replace("_", " "), run.cfg["exports"]["class_2_label"].replace("_", " ")), title=getattr(run.a, "title", None) or "Crossing plan", tables="breeding", head=run.header("Crossing plan (broodlink plan)."))


def site_heterozygosity(path, fish):
    d = read_text_table(path, True)
    miss = [f for f in fish if f not in d.columns]
    if miss:
        raise InputError(f"--site-dosage: no column for {miss[0]}")
    return offspring_heterozygosity(d[fish].apply(pd.to_numeric, errors="coerce").to_numpy(float))[0]


def variants(a):
    """marker sets of the VCF and of the input options"""
    out = []
    for flag, v in (("gt", [a.genotypes] if a.genotypes else []), ("gt", a.gt), ("bisnp", a.bisnp), ("snp_indel", a.snp_indel), ("vcf", a.vcf)):
        for p in expand(v) if v else []:
            out += read_variants(p, flag, a.cfg)
    return out


def main(a):
    """the small modes: known markers, no family reconstruction"""
    M = read_markers(a.markers) if a.markers else None
    H = theta = None
    if getattr(a, "relatedness", None):
        raise InputError("with --karyotypes, --bands or --markers give the relatedness table as --kinship")
    sets = variants(a)
    if a.karyotypes:
        k = read_text_table(a.karyotypes, True)
        k = k.apply(pd.to_numeric, errors="coerce").where(lambda x: x.isin([0, 1, 2]))
        fish, names, K, bad = [str(x) for x in k.index], [str(x) for x in k.columns], k.to_numpy(float), []
    elif a.bands:
        b = read_text_table(a.bands, True)
        fish = [str(x) for x in b.index]
        unknown = [c for c in b.columns if c not in set(M.marker)]
        if unknown:
            raise InputError(f"--bands: column {unknown[0]} is not a marker of --markers")
        M = M[M.marker.isin(b.columns)].reset_index(drop=True)
        S = np.array([[band(x, r.short_bp, r.long_bp) for x in b[r.marker]] for r in M.itertuples()], float)
        names, K, bad = karyotypes(M, np.where(M.short_2.to_numpy(bool)[:, None], S, 2 - S))
    else:
        fish = sets[0].samples
        pos = {}
        for s in sets:
            for r, key in enumerate(zip(s.chrom.tolist(), s.pos.tolist(), s.ids.tolist())):
                pos[key] = (s, r)
        C, two = np.full((len(M), len(fish)), np.nan), np.zeros(len(M), bool)
        for r, q in enumerate(M.itertuples()):
            hit = pos.get((q.chrom, int(q.pos) if np.isfinite(q.pos) else -1, q.variant_id))
            if hit:
                s, x = hit
                at = {f: n for n, f in enumerate(s.samples)}
                if not set(fish) <= set(at):
                    raise InputError("the genotype files do not hold the same fish")
                g = s.G[x][[at[f] for f in fish]].astype(float)
                alt = q.alt or alt_band(s, x)
                if not alt:
                    raise InputError(f"--markers: {q.marker}: the VCF record does not say whether its ALT allele is the longer or the shorter one; use a table with arrangement_with_deletion or arrangement_with_insertion")
                two[r] = q.short_2 == (alt == "short")           # the ALT allele marks class 2
                C[r] = np.where(g < 0, np.nan, g)
        found = np.isfinite(C).any(1)
        if not found.any():
            raise InputError("none of the variants of --markers is genotyped in the VCF (matched by chromosome, position and variant ID)")
        detail(f"{int(found.sum())} of {len(M)} marker variants are genotyped in the VCF")
        names, K, bad = karyotypes(M, np.where(two[:, None], C, 2 - C))
    if sets:
        miss = [f for f in fish if not any(f in s.samples for s in sets)]
        if miss:
            raise InputError(f"{miss[0]} is not in the genotype file; the names must be written the same way in both files")
        q = dosage_of(sets, fish, a.seed or 1)
        if q is not None:
            H = offspring_heterozygosity(q[0])[0]
            if not a.kinship:
                theta, used = king(q[1])
                theta = np.where(used >= 1000, theta, np.nan)
    if len(set(fish)) < len(fish):
        raise InputError("a fish occurs twice")
    family = sex = None
    if a.samples:
        s = read_samples(a.samples).drop_duplicates("id").set_index("id").reindex(fish)
        if "family" in s:
            family = s.family.fillna("").astype(str).to_numpy(object)
        if "sex" in s:
            sex = np.array([x if x in ("M", "F") else "?" for x in s.sex.fillna("").astype(str).str.upper().str[:1]], object)
    if a.kinship:
        i, j, t = crossing._pairs(a.kinship, fish)
        theta = np.full((len(fish),) * 2, np.nan)
        theta[i, j] = theta[j, i] = t
    focal = []
    if a.focal:
        f = read_text_table(a.focal)
        if "interval" not in f:
            raise InputError("--focal: a column interval is needed")
        focal = list(dict.fromkeys(f.interval))
        if set(focal) - set(names):
            raise InputError(f"--focal: {sorted(set(focal) - set(names))[0]} is not one of the inversions read here")
    if a.site_dosage:
        H = site_heterozygosity(a.site_dosage, fish)
    res = build(fish, K, names, theta, H, family, sex, focal, .0884 if a.kin_max is None else a.kin_max, a.male_uses or 1)
    if bad:
        res["notes"].append(f"{len(bad)} fish x inversion cells left empty: two markers of one inversion disagree.")
    from . import __version__
    write(res, a.out, None if M is None else primer_rows(M), tuple(a.type_names or ("type 0", "type 1")), a.title or "Crossing plan", head=[f"broodlink {__version__} plan [EXPERIMENTAL]"])
    return res


def add_parser(sub, add_inputs):
    p = sub.add_parser("plan", help="[EXPERIMENTAL] START HERE: which fish to cross with which, on one page (from a VCF, a karyotype table or PCR bands)", description=__doc__, formatter_class=__import__("argparse").RawDescriptionHelpFormatter)
    p.add_argument("genotypes", nargs="?", metavar="VCF", help="genotypes of your fish")
    p.add_argument("--markers", metavar="TSV", help="known markers: 10_pcr_markers/pcr_primers.tsv of an earlier run, or a table with marker, interval, short_band_on")
    p.add_argument("--bands", metavar="TSV", help="PCR results: one row per fish, one column per marker; short, long, both, a size in bp, or empty")
    p.add_argument("--karyotypes", metavar="TSV", help="fish x inversion table with 0, 1, 2 copies")
    p.add_argument("--kinship", metavar="TSV", help="pairs (id1, id2, theta) or a square matrix; without it kinship is estimated from the VCF when it has at least 1,000 sites per pair")
    p.add_argument("--site-dosage", metavar="TSV", help="site x fish dosages (0 to 2) for the expected heterozygosity, when the genotypes are not in the VCF")
    p.add_argument("--male-uses", type=int, metavar="N", help="with sexes: a male may be used in up to N crosses (default 1)")
    p.add_argument("--kin-max", type=float, help="fish at or above this kinship are not crossed (default 0.0884: second degree and closer)")
    p.add_argument("--type-names", nargs=2, metavar=("NAME0", "NAME1"), help="names of the two arrangements on the page")
    p.add_argument("--title")
    add_inputs(p)
    p.set_defaults(out="crossing_plan")
