"""Get full correlated orbit uncertainties from JPL for the multi-year leads."""

import json, subprocess
from urllib.parse import urlencode
from pathlib import Path

for name in ["2016 QB135", "469442", "591376", "2025 OS190", "2025 OW736"]:
    url = "https://ssd-api.jpl.nasa.gov/sbdb.api?" + urlencode(
        {"sstr": name, "cov": "mat", "full-prec": "true"}
    )
    r = json.loads(subprocess.check_output(["curl", "--max-time", "30", "-fsSL", url]))
    print(
        name,
        r.get("object", {}).get("fullname"),
        r.get("orbit", {}).get("data_arc"),
        list((r.get("orbit", {}).get("covariance") or {}).keys()),
        flush=True,
    )
    Path(name.replace(" ", "") + ".json").write_text(
        json.dumps(dict(url=url, response=r), indent=2) + "\n"
    )
