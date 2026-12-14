"""Compare catalog coverage by primary number or provisional designation."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def main():
    jpl = read("jpl-sbdb-tno.json.gz")
    mpc = read("mpc-tno-list.json.gz")
    supplemental = read("mpc-list-differences.json.gz")
    pdes_index = jpl["fields"].index("pdes")
    jpl_names = {row[pdes_index] for row in jpl["data"]}
    mpc_names = {
        row["permid"] or row["unpacked_primary_provisional_designation"]
        for row in mpc["items"]
    }
    mpc_only = mpc_names - jpl_names
    if mpc_only != set(supplemental["mpc_orbit"]) or mpc_only != set(supplemental["jpl_lookup"]):
        raise ValueError("MPC-only designations differ from the individual orbit checks")
    output = {
        "jpl": len(jpl_names),
        "mpc": len(mpc_names),
        "overlap": len(jpl_names & mpc_names),
        "jpl_only": sorted(jpl_names - mpc_names),
        "mpc_only": {},
    }
    for designation in sorted(mpc_only):
        mpc_orbit = supplemental["mpc_orbit"][designation][0]["mpc_orb"][0]
        q, e, i = mpc_orbit["COM"]["coefficient_values"][:3]
        a = q / (1 - e)
        jpl_lookup = supplemental["jpl_lookup"][designation]
        if "object" in jpl_lookup:
            jpl_class = jpl_lookup["object"]["orbit_class"]["code"]
            jpl_orbit = {
                item["name"]: float(item["value"])
                for item in jpl_lookup["orbit"]["elements"]
                if item["name"] in ("a", "e", "q", "i")
            }
        else:
            jpl_class = None
            jpl_orbit = None
        output["mpc_only"][designation] = {
            "mpc_elements": {"a": a, "e": e, "q": q, "i": i},
            "mpc_arc": mpc_orbit["orbit_fit_statistics"]["arc_length_total"],
            "jpl_orbit_class": jpl_class,
            "jpl_elements": jpl_orbit,
            "in_broad_window": 55 <= a <= 62 and 29 <= q <= 33 and i < 8,
        }
    (HERE / "mpc-crosscheck.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
