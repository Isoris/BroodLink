"""Figure of the folder mitochondria/: every family with its fish, by mitochondrial type, and the reading of every link."""
from __future__ import annotations

import textwrap

from . import style as S
from .arrangements import table

COL = ["#D5DBE3", S.STATE0, S.ROH_BASE["sky"], S.STATE2, S.ROH_BASE["teal"], S.EXTRA["terra"], "#F1E492", S.EXTRA["lav"]]
PAGE_H, W, GAP, H = 240.0, S.WIDTH_FULL, 1.2, 5.0


def fig_types(run, plt):
    P = table(run, "mitochondria", "fish_types", ("individual", "family", "type"))
    F = table(run, "mitochondria", "family_types", ("family", "type"))
    L = table(run, "mitochondria", "link_parent", ("family_a", "family_b", "reading"))
    T = table(run, "mitochondria", "types", ("type", "fish"))
    if P is None or T is None or not len(T):
        return "no mitochondrial type (needs --mito)"
    P = P.fillna({"type": "", "family": "no family"})
    F = F.fillna({"type": ""}) if F is not None else None
    ftype = dict(zip(F.family.astype(str), F.type.astype(str))) if F is not None else {}
    names = [str(x) for x in T.type]
    col = {n: COL[i] if i < len(COL) else "#EEF1F4" for i, n in enumerate(names)}
    probe = S.canvas(plt, W, 40, S.SZ_ED)
    chip = max(9.0, max(probe.text_width(str(x), 6) for x in P.individual) + 2.4)
    items, x, y = [], 0.0, 0.0                                   # (kind, y, payload), one long column of mm, cut into pages later

    def rows_of(fams):
        """families side by side, wrapped at the page width; a family wider than the page takes several lines"""
        per = max(1, int((W - 2 + GAP) // (chip + GAP)))
        line, used, out = [], 0.0, []
        for f, ids in fams:
            for a in range(0, len(ids), per):
                part = ids[a:a + per]
                w = max(len(part) * (chip + GAP), probe.text_width(f, 7, True) + 3) + 4
                if line and used + w > W + 4:
                    out.append(line); line, used = [], 0.0
                line.append((f, used, part, a == 0)); used += w
        return out + ([line] if line else [])
    byfam = {str(f): list(zip(d.individual.astype(str), d.type.astype(str))) for f, d in P.groupby("family", sort=False)}
    order = sorted((f for f in byfam if f != "no family"), key=lambda f: (-len(byfam[f]), S.fam_key(f)))
    blocks = [(n, [f for f in order if ftype.get(f) == n]) for n in names] + [("", [f for f in order if ftype.get(f, "") not in names])]
    for n, fams in blocks:
        if not fams:
            if n:                                                 # a type that is the main type of no family still needs its key
                k = int(T.fish[T.type.astype(str) == n].iloc[0])
                items.append(("head", 7.0, (f"Type {n}: {k} fish, main type of no family", col[n])))
            continue
        r = T[T.type.astype(str) == n].iloc[0] if n else None
        head = f"Type {n}: {int(r.fish)} fish, {len(fams)} {'family' if len(fams) == 1 else 'families'}" if n else f"No single type: {len(fams)} {'family' if len(fams) == 1 else 'families'}"
        items.append(("head", 7.0, (head, col.get(n))))
        items += [("fam", 10.5, z) for z in rows_of([(f, byfam[f]) for f in fams])]
    if "no family" in byfam:
        items.append(("head", 7.0, ("Fish in no family", None)))
        items += [("fam", 10.5, z) for z in rows_of([("", byfam["no family"])])]
    if L is not None and len(L):
        items.append(("head", 8.0, ("Which parent do two linked families share?", None)))
        for r in L.fillna("").itertuples():
            p = f"P(mother) {float(r.P_mother_low):.2f} to {float(r.P_mother_high):.2f}" if r.state == "ESTIMATED" else ""
            cmp_ = f"{int(r.sites_different)} of {int(r.sites_compared)} variable sites differ" if r.sites_compared != "" and r.sites_different != "" else ""
            reason = str(r.state).split("{")[-1].rstrip("}") if str(r.state).startswith("NOT_ASSESSED") else ""
            t = "; ".join(v for v in (p, reason or cmp_, str(r.caution)) if v)
            w = textwrap.wrap(t, 88) or [""]
            items.append(("link", 3.2 * len(w) + 1.6, (f"{r.family_a} with {r.family_b}", textwrap.wrap(str(r.reading), 40), w)))
    pages, cur, h = [], [], 8.0
    for it in items:
        if cur and h + it[1] > PAGE_H - 12:
            pages.append(cur); cur, h = [], 8.0
        cur.append(it); h += it[1]
    pages.append(cur)
    title = "Mitochondrial types of the families"
    desc = ("Every box is one fish, coloured by its mitochondrial type and placed in its family; families are grouped by type. Mitochondrial DNA comes from the mother: two linked families with different types cannot share their mother; "
            "with the same type a shared mother is favoured when the type is rare among the other families, and a shared father is not excluded. A dark frame marks a fish with another type than its family.")
    plt.close(probe.fig)
    out = []
    from matplotlib.patches import FancyBboxPatch
    for k, pg in enumerate(pages):
        height = 8.0 + sum(max(i[1], 3.2 * len(i[2][1]) + 1.6) if i[0] == "link" else i[1] for i in pg) + 10.0
        c = S.canvas(plt, W, height, S.SZ_ED)
        c.text(1, 3.5, title + (f" ({k + 1} of {len(pages)})" if len(pages) > 1 else ""), 8, True)
        ov, y = c.overlay, 8.0
        for kind, dy, z in pg:
            if kind == "head":
                if z[1] is not None:
                    c.swatch(1, y + 3, z[1], "", w=3, h=3, ec=S.NOTE_GREY)
                c.text(5 if z[1] is not None else 1, y + 3, z[0], 7, True)
            elif kind == "fam":
                for f, u, ids, first in z:
                    if first:
                        c.text(1 + u, y + 1.6, f, 6.5, True)
                    for j, (i, t) in enumerate(ids):
                        x = 1 + u + j * (chip + GAP)
                        odd = bool(t) and f in ftype and ftype[f] != t
                        ov.add_patch(FancyBboxPatch((x, y + 3.6), chip, H, boxstyle="round,pad=0,rounding_size=0.8", fc=col.get(t, "#FFFFFF"), ec=S.NAVY if odd else S.BACKBONE, lw=1.4 if odd else .3))
                        c.text(x + chip / 2, y + 3.6 + H / 2, i, 6, color=S.NAVY, ha="center")
            else:
                dy = max(dy, 3.2 * len(z[1]) + 1.6)
                c.text(1, y + 1.6, z[0], 6, True)
                for j, v in enumerate(z[1]):
                    c.text(28, y + 1.6 + 3.2 * j, v, 6)
                for j, v in enumerate(z[2]):
                    c.text(84, y + 1.6 + 3.2 * j, v, 6)
            y += dy
        c.text(1, height - 3.5, "White box: no type could be given. Dark frame: another type than the family.", 5.5, color=S.NOTE_GREY)
        for n in names:
            S.LED("types", f"fish of type {n}", int(T.fish[T.type.astype(str) == n].iloc[0]), "mitochondria/types.tsv: fish")
        out.append((f"p{k + 1}" if len(pages) > 1 else "", c.fig, title, desc, ""))
    return out
