#!/usr/bin/env python3
"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Modelled on project-nama-cush and project-herring-copy. Nothing on the page is typed in;
it is assembled from:

* data/phases.yaml              phases, feasibility gates, open decisions
* data/findings.yaml            the answer so far, one card per hypothesis, dated findings
* data/design.yaml              the experiment: facts, buckets, the two routes
* data/compute.yaml             each compute step, its host (raven or klone) and status
* data/data_host.yaml           where the large files live on gannet
* metadata/samples.tsv          the 12 oysters and their runs
* metadata/sra_runs.tsv         the 24 SRA runs
* analyses/**.tsv               result tables named in findings.yaml
* gannet (live)                 raw/<BIOPROJECT>/mirror_manifest.tsv

Run from the repo root: python3 scripts/build_dashboard.py
"""
import csv
import json
import subprocess
import sys
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
REPO_URL = "https://github.com/sr320/project-pink-duck"
UA = {"User-Agent": "pink-duck-dashboard"}
VERDICTS = {"supported", "partly", "not_supported", "open"}
GATE_STATES = {"not_run", "pass", "marginal", "fail"}
HOSTS = {"raven", "klone", "mac"}


def tsv(path):
    if not path.exists():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def get(url, timeout=20):
    """Text of a URL, '' if the server says 404, None if it could not be reached."""
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return "" if e.code == 404 else None
    except Exception:
        return None


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def load(name):
    return yaml.safe_load((REPO / "data" / name).read_text()) or {}


def mirrored(host):
    """Runs listed in the gannet ledger, and whether gannet answered at all."""
    text = get(f"{host['url_base']}/raw/{host['bioproject']}/mirror_manifest.tsv")
    runs = set()
    if text:
        for r in csv.DictReader(text.splitlines(), delimiter="\t"):
            run = r.get("run") or r.get("Run") or r.get("file", "").split("_")[0].split(".")[0]
            if run:
                runs.add(run)
    return runs, text is not None


def samples(on_gannet):
    size = {r["Run"]: num(r["size_MB"]) / 1e3 for r in tsv(REPO / "metadata" / "sra_runs.tsv")}
    out = []
    for s in tsv(REPO / "metadata" / "samples.tsv"):
        trimmed = num(s.get("mbd_prior_trimmed_pairs"))
        out.append({
            "sample": s["sample"], "treatment": s["treatment"], "bucket": s["bucket"],
            "rna_run": s["rna_run"], "rna_batch": s["rna_batch"], "rna_pairs": int(num(s["rna_pairs"])),
            "mbd_run": s["mbd_run"], "mbd_pairs": int(num(s["mbd_pairs"])),
            "mbd_prior_aligned_pct": round(100 * num(s.get("mbd_prior_aligned_pairs")) / trimmed, 1) if trimmed else None,
            "mbd_prior_cpg_calls": int(num(s.get("mbd_prior_cpg_calls"))) or None,
            "s16": s.get("s16_v6_id", ""),
            "sra_gb": round(size.get(s["rna_run"], 0) + size.get(s["mbd_run"], 0), 2),
            "rna_on_gannet": s["rna_run"] in on_gannet, "mbd_on_gannet": s["mbd_run"] in on_gannet,
        })
    return out


def attach_tables(card, where):
    """Read the TSV behind each table of a card; drop tables whose file is not there yet."""
    kept = []
    for t in card.pop("tables", []) or []:
        path = REPO / t["file"]
        if not path.exists():
            continue
        t["rows"] = tsv(path)
        missing = [c["key"] for c in t["columns"] if t["rows"] and c["key"] not in t["rows"][0]]
        if missing:
            sys.exit(f"findings.yaml: {where}: {t['file']} has no column {', '.join(missing)}")
        kept.append(t)
    card["tables"] = kept


def findings():
    f = load("findings.yaml")
    hyps = f.get("hypotheses", [])
    for h in hyps:
        if h.get("verdict") not in VERDICTS:
            sys.exit(f"findings.yaml: {h.get('id')}: verdict must be one of {sorted(VERDICTS)}")
        h["updated"] = str(h.get("updated", ""))
        attach_tables(h, h.get("id", "?"))
    answer = f.get("answer")
    if answer:
        latest = max((h["updated"] for h in hyps), default="")
        answer = {"text": answer["text"].strip(), "as_of": str(answer["as_of"]), "stale": latest > str(answer["as_of"])}
    items = f.get("findings", [])
    for it in items:
        it["date"] = str(it.get("date", ""))
        src = str(it.get("source", ""))
        it["source_url"] = src if src.startswith("http") else (f"{REPO_URL}/blob/main/{src}" if src else "")
    items.sort(key=lambda it: it["date"], reverse=True)
    return {"answer": answer, "hypotheses": hyps, "findings": items}


def main():
    host = load("data_host.yaml")
    ph = load("phases.yaml")
    compute = load("compute.yaml").get("steps", [])
    for g in ph.get("gates", []):
        if g.get("status") not in GATE_STATES:
            sys.exit(f"phases.yaml: gate {g.get('id')}: status must be one of {sorted(GATE_STATES)}")
    for c in compute:
        if c.get("host") not in HOSTS:
            sys.exit(f"compute.yaml: '{c.get('step')}': host must be one of {sorted(HOSTS)}")
    on_gannet, gannet_ok = mirrored(host)
    oysters = samples(on_gannet)
    runs = tsv(REPO / "metadata" / "sra_runs.tsv")
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True,
                                text=True, check=True).stdout.strip()
    except Exception:
        commit = ""
    phases = ph.get("phases", [])
    F = findings()
    data = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "commit": commit,
        "repo_url": REPO_URL,
        "bioproject": host["bioproject"],
        "gannet_url": host["url_base"],
        "gannet_available": gannet_ok,
        "phases": phases,
        "gates": ph.get("gates", []),
        "open_decisions": ph.get("open_decisions", []),
        "compute": compute,
        "design": load("design.yaml"),
        "samples": oysters,
        "findings": F,
        "totals": {
            "oysters": len(oysters),
            "control": sum(o["treatment"] == "control" for o in oysters),
            "enriched": sum(o["treatment"] == "enriched" for o in oysters),
            "buckets": len({o["bucket"] for o in oysters}),
            "runs": len(runs),
            "runs_on_gannet": sum(r["Run"] in on_gannet for r in runs),
            "sra_gb": round(sum(num(r["size_MB"]) for r in runs) / 1e3, 1),
            "rna_pairs": sum(o["rna_pairs"] for o in oysters),
            "mbd_pairs": sum(o["mbd_pairs"] for o in oysters),
            "gates_passed": sum(g["status"] == "pass" for g in ph.get("gates", [])),
            "hypotheses": len(F["hypotheses"]),
            "hypotheses_tested": sum(h["verdict"] != "open" for h in F["hypotheses"]),
            "phases_done": sum(p["status"] == "done" for p in phases),
            "compute_done": sum(c["status"] == "done" for c in compute),
        },
    }
    out = REPO / "site" / "data.json"
    out.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {out.relative_to(REPO)}: {len(oysters)} oysters, {len(runs)} runs, "
          f"{data['totals']['runs_on_gannet']} on gannet, gannet {'ok' if gannet_ok else 'unreachable'}")


if __name__ == "__main__":
    main()
