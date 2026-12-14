"""Compare two harness runs: per-call hashes, files and database tables."""
import csv, sys, os, collections
R = os.path.dirname(os.path.abspath(__file__)) + "/../runs"
def rd(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))
def compare(a, b, out=None):
    A, B = rd(f"{R}/{a}/cap/calls.tsv"), rd(f"{R}/{b}/cap/calls.tsv")
    lines = [f"# {a} vs {b}", f"calls: {len(A)} vs {len(B)}"]
    stat = collections.Counter(); rows = []
    for i in range(max(len(A), len(B))):
        x = A[i] if i < len(A) else None; y = B[i] if i < len(B) else None
        if x is None or y is None or x["name"] != y["name"]:
            st = "ALIGNMENT"; 
        elif x["error"] != y["error"]: st = "error-differs"
        elif x["args_hash"] != y["args_hash"]: st = "args-differ"
        elif x["value_hash"] != y["value_hash"]: st = "value-differs"
        else: st = "identical"
        stat[st] += 1
        rows.append((i + 1, (x or y)["name"], st, x and x["time_s"], y and y["time_s"], (x or {}).get("error", ""), (y or {}).get("error", "")))
    lines.append("call status: " + ", ".join(f"{k}={v}" for k, v in sorted(stat.items())))
    for r in rows:
        if r[2] != "identical": lines.append("  " + "\t".join(str(v) for v in r))
    for kind, key in [("files", "file"), ("db", "table")]:
        pa, pb = f"{R}/{a}/{kind}.tsv", f"{R}/{b}/{kind}.tsv"
        if not (os.path.exists(pa) and os.path.exists(pb)): lines.append(f"{kind}: missing"); continue
        FA = {r[key]: r for r in rd(pa)}; FB = {r[key]: r for r in rd(pb)}
        cols = ["md5"] if kind == "files" else ["nrow", "ncol", "content", "ddl"]
        diff = sorted(k for k in set(FA) & set(FB) if any(FA[k][c] != FB[k][c] for c in cols))
        only_a = sorted(set(FA) - set(FB)); only_b = sorted(set(FB) - set(FA))
        lines.append(f"{kind}: {len(FA)} vs {len(FB)}; differ={len(diff)} only_{a}={len(only_a)} only_{b}={len(only_b)}")
        for k in diff[:200]: lines.append(f"  differ: {k}")
        for k in only_a[:50]: lines.append(f"  only {a}: {k}")
        for k in only_b[:50]: lines.append(f"  only {b}: {k}")
    txt = "\n".join(lines)
    if out: open(out, "w").write(txt + "\n")
    return txt
if __name__ == "__main__":
    print(compare(sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None))
