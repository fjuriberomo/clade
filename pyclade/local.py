"""Local-topology identification (the approach of ToposPro): a net is compared with a
reference list through invariants computed around its vertices,

  * coordination sequences CS (number of vertices at graph distance 1..10) and TD10,
  * point (Schlaefli) symbols: the size of the shortest cycle at each angle of a vertex.

These invariants are quick to compute but are not complete: different nets can share
all of them.  The Systre canonical key (identify.py) is a complete invariant for nets
without collisions and is therefore the deciding method; this module is reported next
to it so that both views are available.

The reference table (data/rcsr_local.json.gz) is computed from the same RCSR archive
that the Systre method uses (python -m pyclade.local --build).  It is independent of
ToposPro and its TTD collection, which are not redistributable.
"""
import gzip
import json
import os
from collections import Counter
from functools import reduce
from math import gcd

from .systre import PGraph, DEFAULT_ARCHIVE

DEPTH = 10
TABLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "rcsr_local.json.gz")
_TABLE_CACHE = {}


def _adjacency(edges, n):
    adj = [[] for _ in range(n)]
    for u, v, s in edges:
        s = tuple(int(x) for x in s)
        adj[u].append((v, s))
        adj[v].append((u, tuple(-x for x in s)))
    return adj


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def coordination_sequence(adj, v, d, depth=DEPTH):
    zero = (0,) * d
    seen = {(v, zero)}
    front = [(v, zero)]
    cs = []
    for _ in range(depth):
        nxt = []
        for u, o in front:
            for w, t in adj[u]:
                node = (w, _add(o, t))
                if node not in seen:
                    seen.add(node)
                    nxt.append(node)
        cs.append(len(nxt))
        front = nxt
    return cs


def point_symbol(adj, v, d, max_cycle=24):
    """Shortest cycle through each pair of edges at v.  Returns (string, Counter)."""
    zero = (0,) * d
    centre = (v, zero)
    nbrs = [(w, t) for w, t in adj[v]]
    k = len(nbrs)
    sizes = []
    for i in range(k):
        targets = {}
        for j in range(i + 1, k):
            targets.setdefault(nbrs[j], []).append(j)
        if not targets:
            continue
        found = {}
        # two parallel edges to the same neighbour node: a 2-cycle
        if nbrs[i] in targets:
            for j in targets[nbrs[i]]:
                found[j] = 0
        seen = {centre, nbrs[i]}
        front = [nbrs[i]]
        dist = 0
        need = sum(len(x) for x in targets.values())
        while front and len(found) < need and dist + 2 < max_cycle:
            dist += 1
            nxt = []
            for u, o in front:
                for w, t in adj[u]:
                    node = (w, _add(o, t))
                    if node in seen:
                        continue
                    seen.add(node)
                    nxt.append(node)
                    if node in targets:
                        for j in targets[node]:
                            found.setdefault(j, dist)
            front = nxt
        for j in range(i + 1, k):
            sizes.append(found[j] + 2 if j in found else 0)
    c = Counter(sizes)
    parts = []
    for size in sorted(c):
        name = str(size) if size else "*"
        parts.append(name if c[size] == 1 else f"{name}^{c[size]}")
    return ".".join(parts), c


def local_invariants(d, n, edges, depth=DEPTH):
    """Per-vertex-class invariants of a periodic graph given by a labelled quotient graph.
    Returns dict(classes=[{cs, td10, ps, degree, count}], signature=str, signature_cs=str)."""
    adj = _adjacency(edges, n)
    per = []
    for v in range(n):
        cs = coordination_sequence(adj, v, d, depth)
        ps, _ = point_symbol(adj, v, d)
        per.append((tuple(cs), ps))
    cnt = Counter(per)
    g = reduce(gcd, cnt.values()) if cnt else 1
    classes = []
    for (cs, ps), m in cnt.items():
        classes.append(dict(cs=list(cs), td10=1 + sum(cs), ps=ps, degree=cs[0], count=m // g))
    classes.sort(key=lambda c: (c["degree"], c["cs"], c["ps"]))
    sig = ";".join(f"{c['count']}x[{' '.join(map(str, c['cs']))}]{{{c['ps']}}}" for c in classes)
    sig_cs = ";".join(f"{c['count']}x[{' '.join(map(str, c['cs']))}]" for c in classes)
    tot = sum(c["count"] for c in classes)
    td10 = sum(c["count"] * c["td10"] for c in classes) / tot if tot else 0
    return dict(classes=classes, signature=sig, signature_cs=sig_cs, td10=round(td10, 2), dimension=d)


# ------------------------------------------------------------------ reference table
def _one(args):
    name, key = args
    try:
        g = PGraph.from_key(key)
        inv = local_invariants(g.d, g.n, g.edges)
        return name, inv["signature"], inv["signature_cs"], g.d
    except Exception as ex:  # pragma: no cover
        return name, None, str(ex), None


def read_archive_keys(path=DEFAULT_ARCHIVE):
    out = []
    entry = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line == "end":
                if "key" in entry and "id" in entry:
                    out.append((entry["id"], entry["key"]))
                entry = {}
                continue
            parts = line.split(None, 1)
            entry[parts[0]] = parts[1].strip() if len(parts) > 1 else ""
    return out


def build_table(archive=DEFAULT_ARCHIVE, out=TABLE, processes=None, progress=None):
    """Compute CS10 + point symbols for every net of a Systre archive and store them."""
    import multiprocessing as mp
    items = read_archive_keys(archive)
    rows = []
    with mp.Pool(processes) as pool:
        for k, r in enumerate(pool.imap_unordered(_one, items, chunksize=8)):
            rows.append(r)
            if progress and (k + 1) % 200 == 0:
                progress(k + 1, len(items))
    rows.sort()
    data = dict(source=os.path.basename(archive), depth=DEPTH, n=len(rows),
                nets=[dict(id=n, sig=s, cs=c, d=d) for n, s, c, d in rows if s is not None],
                failed=[n for n, s, c, d in rows if s is None])
    with gzip.open(out, "wt", encoding="utf-8") as fh:
        json.dump(data, fh, separators=(",", ":"))
    return data


def load_table(path=TABLE):
    if path not in _TABLE_CACHE:
        if not os.path.isfile(path):
            _TABLE_CACHE[path] = None
        else:
            with gzip.open(path, "rt", encoding="utf-8") as fh:
                data = json.load(fh)
            by_sig, by_cs = {}, {}
            for r in data["nets"]:
                by_sig.setdefault(r["sig"], []).append(r["id"])
                by_cs.setdefault(r["cs"], []).append(r["id"])
            _TABLE_CACHE[path] = dict(by_sig=by_sig, by_cs=by_cs, n=len(data["nets"]),
                                      source=data.get("source", ""), depth=data.get("depth", DEPTH))
    return _TABLE_CACHE[path]


def identify_local(d, n, edges, systre_name=None, collisions=False):
    """Local identification of one net.  systre_name: result of the canonical-key method
    (string of comma separated names, or None) used to state agreement."""
    inv = local_invariants(d, n, edges)
    tab = load_table()
    res = dict(inv)
    res["method"] = ("coordination sequences to 10 shells + point symbols, matched against "
                     "the RCSR archive (ToposPro approach; independent implementation)")
    if tab is None:
        res.update(matches=[], matches_cs=[], status="no reference table",
                   text="Reference table not found; run python -m pyclade.local --build.")
        return res
    full = sorted(tab["by_sig"].get(inv["signature"], []))
    cs_only = sorted(tab["by_cs"].get(inv["signature_cs"], []))
    res["matches"] = full
    res["matches_cs"] = cs_only
    res["reference_nets"] = tab["n"]
    names = [x.strip() for x in systre_name.split(",")] if systre_name else []
    if full:
        res["name"] = ", ".join(full)
    elif cs_only:
        res["name"] = ", ".join(cs_only) + " (coordination sequences only)"
    else:
        res["name"] = None
    cand = full or cs_only
    if not names and not cand:
        status, text = "both unknown", ("Neither method finds the net in the RCSR archive: "
                                        "a new or unlisted net.")
    elif names and cand and set(names) & set(cand):
        if len(cand) == 1:
            status, text = "agree", f"Both methods give N = {systre_name}."
        else:
            status = "agree (local ambiguous)"
            text = (f"The local invariants are shared by {len(cand)} RCSR nets ({', '.join(cand)}); "
                    f"the canonical key selects N = {systre_name}.")
    elif names and cand:
        status = "mismatch"
        text = (f"MISMATCH: canonical key gives {systre_name}, local invariants give {', '.join(cand)}. "
                "The canonical key (Systre) is a complete invariant and is unambiguous, except for "
                "nets with collisions; the local invariants are not complete. N = " + systre_name + ".")
    elif names and not cand:
        status = "mismatch"
        text = (f"MISMATCH: canonical key gives {systre_name}; the local invariants match no RCSR net. "
                "The canonical key (Systre) is unambiguous, except for nets with collisions. "
                "N = " + systre_name + ".")
    else:
        status = "local only"
        text = (f"The canonical key is not in the archive, but the local invariants match "
                f"{', '.join(cand)}. The net is locally like {', '.join(cand)} but is not the same net"
                + (" (or the net has collisions, where the canonical key does not apply)."
                   if collisions else ": the canonical key (Systre) is unambiguous."))
    if collisions:
        text += " Note: this net has vertex collisions; treat the canonical-key result with care."
    res["status"] = status
    res["text"] = text
    return res


def table_statistics():
    """How many archive nets are not separated by the local invariants."""
    tab = load_table()
    if tab is None:
        return None
    amb = {k: v for k, v in tab["by_sig"].items() if len(v) > 1}
    amb_cs = {k: v for k, v in tab["by_cs"].items() if len(v) > 1}
    return dict(nets=tab["n"], groups_cs_ps=len(amb), nets_in_groups_cs_ps=sum(map(len, amb.values())),
                groups_cs=len(amb_cs), nets_in_groups_cs=sum(map(len, amb_cs.values())),
                examples=sorted(amb.values(), key=len, reverse=True)[:8])


if __name__ == "__main__":
    import sys
    import time
    if "--build" in sys.argv:
        t0 = time.time()
        d = build_table(progress=lambda a, b: print(f"  {a}/{b}  {time.time() - t0:.0f} s", flush=True))
        print(f"{len(d['nets'])} nets written to {TABLE}; failed: {d['failed']}")
    print(json.dumps(table_statistics(), indent=1))
