"""Self-contained HTML report."""
import json
import os

import numpy as np


class Enc(json.JSONEncoder):
    def default(self, o):
        if isinstance(o, np.generic):
            return o.item()
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (set, frozenset)):
            return sorted(o)
        return super().default(o)


def write_report(summary, path):
    s = dict(summary)
    s["results"] = [{k: v for k, v in r.items() if k not in ("covered", "consensus")} for r in s["results"]]
    for r in s["results"]:
        r["variants"] = [{k: v for k, v in x.items() if k != "effects"} for x in r["variants"]]
    if s["popgen"] and len(s["results"]) > 60:
        s["popgen"] = {k: v for k, v in s["popgen"].items() if k != "distance"}
    data = json.dumps(s, cls=Enc, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    t = open(os.path.join(os.path.dirname(__file__), "report.html"), encoding="utf-8").read()
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(t.replace("/*DATA*/null", data))
    return os.path.abspath(path)
