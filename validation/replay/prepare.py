import json
import sys
from pathlib import Path

from core import geometry, np, sites

tracks = json.loads(Path(sys.argv[1]).read_text())["tracks"]
loc = sites(Path(sys.argv[2]))
rows = {
    (r["station"], o[0]): dict(station=r["station"], t=o[0], radec=[0, 0])
    for r in tracks
    for o in r["observations"] + [[r["t"]]]
}
print(len(rows), flush=True)
t, p, v, *_ = geometry(list(rows.values()), loc)
np.savez(
    sys.argv[3], station=[k[0] for k in rows], utc=[k[1] for k in rows], t=t, p=p, v=v
)
