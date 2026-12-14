"""Gaia DR3 comparison stars for CFHT MegaCam on 18 July 2012."""

from pathlib import Path
from urllib.parse import urlencode
import subprocess

q = """SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,ruwe FROM gaia_dr3_source
WHERE phot_g_mean_mag BETWEEN 15 AND 20.5 AND RUWE<1.4 AND pmRA IS NOT NULL AND
1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',349.07348,-1.84827,0.27))"""
url = "https://irsa.ipac.caltech.edu/TAP/sync?" + urlencode(
    dict(LANG="ADQL", REQUEST="doQuery", FORMAT="csv", QUERY=q)
)
data = subprocess.check_output(["curl", "-fsSL", "--max-time", "35", url])
print(len(data.splitlines()) - 1, "stars")
assert b"pmra" in data[:120].lower()
Path("gaia.csv").write_text(data.decode().replace("\r\n", "\n"))
