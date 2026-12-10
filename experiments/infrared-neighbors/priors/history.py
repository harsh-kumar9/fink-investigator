"""Source-specific variability, quasar-catalog and spectroscopic searches."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from attention import catalogs, lookup, pilot
from compass_direct import capture
import vsx

CENTER = (340.4012156, -12.8957413)


def source(name, url, fetch, args=()):
    path = HERE / (name + ".gz")
    receipt = HERE / (name + ".json")
    if fetch and not receipt.exists():
        raw = pilot.curl(url, list(args))
        path.write_bytes(gzip.compress(raw, mtime=0))
        pilot.json_write(receipt, {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                                   "sha256_uncompressed": hashlib.sha256(raw).hexdigest()})
    meta = json.loads(receipt.read_text())
    data = gzip.decompress(path.read_bytes())
    if meta["url"] != url or hashlib.sha256(data).hexdigest() != meta["sha256_uncompressed"]:
        raise ValueError("Source provenance mismatch")
    return data


def vizier(key, names, fetch):
    params = {"-source": names, "-c": "340.4012156 -12.8957413", "-c.rs": 5, "-out.all": 1,
              "-out.max": 20, "-out.add": "_r"}
    url = vsx.SERVICE + "?" + urlencode(params)
    root = ElementTree.fromstring(source(key + ".xml", url, fetch))
    keep = set(("_r Source RA_ICRS DE_ICRS DR3Name Gmag BPmag RPmag E(BP/RP) RUWE Plx e_Plx "
                "pmRA e_pmRA pmDE e_pmDE Gal QSO PQSO PGal PSS PS1 VarFlag RAJ2000 DEJ2000 "
                "2MASS Date Jmag Hmag Kmag Qflg ClassDSCC ClassDCSSA z zlow zupp flagsQSOC "
                "HostDet FlagSel WISEA recno W1mag W2mag e_W1mag e_W2mag objID Qual Nd gmag "
                "gKmag rmag rKmag imag iKmag").split())
    result = {}
    for table in root.findall(".//{*}TABLE"):
        cols = [f.get("name") for f in table.findall("{*}FIELD")]
        rows = [dict(zip(cols, [c.text for c in row], strict=True)) for row in table.findall(".//{*}TR")]
        if len(rows) >= 20 or any(float(r["_r"]) > 5.01 for r in rows):
            raise ValueError("Incomplete cone")
        result[table.get("name")] = [{k: v for k, v in row.items() if k in keep and v} for row in rows]
    return result


def spectra(fetch):
    a, d = CENTER
    query = ("SELECT TOP 20 s.specObjID, s.ra, s.dec, s.class,s.z,s.zWarning FROM "
             f"dbo.fGetNearbySpecObjEq({a},{d},0.166667) AS n JOIN SpecObj AS s ON s.specObjID=n.specObjID")
    url = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urlencode({"cmd": query, "format": "csv"})
    raw = source("sdss.csv", url, fetch)
    rows = csv.DictReader(line for line in raw.decode().splitlines() if not line.startswith("#"))
    if rows.fieldnames != ["specObjID", "ra", "dec", "class", "z", "zWarning"]:
        raise ValueError("Unexpected SDSS response")
    sql = ("select targetid,mean_fiber_ra,mean_fiber_dec,spectype,z,zwarn from desi_dr1.zpix "
           f"where q3c_radial_query(mean_fiber_ra,mean_fiber_dec,{a},{d},0.002777778)")
    url = "https://datalab.noirlab.edu/query/query?" + urlencode({"sql": sql, "ofmt": "csv", "async": "False"})
    raw = source("desi.csv", url, fetch, ["-H", "X-DL-AuthToken: anonymous.0.0.anon_access"])
    desi = csv.DictReader(io.StringIO(raw.decode()))
    if desi.fieldnames != ["targetid", "mean_fiber_ra", "mean_fiber_dec", "spectype", "z", "zwarn"]:
        raise ValueError("Unexpected DESI response")
    return {"sdss_dr17_primary": list(rows), "desi_dr1_zpix": list(desi)}


def run(fetch):
    out = {"simbad_12arcsec": lookup(catalogs("simbad"), CENTER, 12)}
    for key, table in [("varwise", "varwiseext"), ("varwise-pure", "varwisepure")]:
        query = (f"SELECT TOP 10 * FROM {table} WHERE CONTAINS(POINT('ICRS',ra,dec),"
                 f"CIRCLE('ICRS',{CENTER[0]},{CENTER[1]},0.001388889))=1")
        url = pilot.IRSA + "?" + urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
        out[key] = capture(HERE, key, url, {"designation", "suspect_period", "vartype"}, fetch)
        if [r["cluster_id"] for r in out[key]] != ["1299064127365296989"]:
            raise ValueError("Unexpected VarWISE match")
    out["catalogs"] = vizier("aliases", "I/355/gaiadr3,I/356/qso,I/358/vagn,VII/294/catalog,VII/290/catalog,"
                             "II/246/out,V/154/sdss16,II/371/des_dr2,B/vsx/vsx,II/366/catv2021,J/AJ/156/241/table4", fetch)
    out["catalogs"].update(vizier("ext", "I/356/qsocand,I/356/galcand,J/ApJS/234/23,J/MNRAS/489/4741,"
                                  "II/349/ps1,VII/233/xsc", fetch))
    out["spectra_10arcsec"] = spectra(fetch)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    print(json.dumps(run(p.parse_args().fetch), indent=2))
