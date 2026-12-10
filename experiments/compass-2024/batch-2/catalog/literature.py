"""Retrieve the published eclipse solutions and search an alternate ROTSE observer archive."""

import argparse
from datetime import datetime, timezone
import gzip
import hashlib
import html
import json
import re
from urllib.parse import urlencode
from xml.etree import ElementTree

from priors import HERE, archive


def discovery(fetch):
    url = "https://sites.google.com/view/mgab-astronomy/mgab-v551-v600"
    key = "MGAB-V562-discovery"
    if fetch and not (HERE / (key + ".json")).exists():
        request = url + "?view=published&date=" + datetime.now(timezone.utc).strftime("%Y%m%d")
        page = archive.pilot.curl(request, ["--location"])
        entries = re.findall(r"<section\b[^>]*>.*?</section>", page.decode(), re.S)
        sections = {}
        for section in entries:
            text = " ".join(html.unescape(re.sub(r"<[^>]+>", " ", section)).split())
            if text.replace(" ", "").startswith("MGAB-V562"):
                sections[text] = section
        ((text, section),) = sections.items()
        (chart_url,) = re.findall(r'<img\b[^>]*\bsrc="([^"]+)"', section)
        png = archive.pilot.curl(html.unescape(chart_url), ["--location", "-e", url])
        if not png.startswith(b"\x89PNG"):
            raise ValueError("Expected the discoverer's PNG chart")
        excerpt = (text + "\n").encode()
        (HERE / (key + ".gz")).write_bytes(gzip.compress(excerpt, mtime=0))
        archive.pilot.json_write(HERE / (key + ".json"), {
            "url": url, "request": request, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
            "sha256_full_response": hashlib.sha256(page).hexdigest(), "sha256_chart": hashlib.sha256(png).hexdigest(),
            "sha256_uncompressed": hashlib.sha256(excerpt).hexdigest(),
        })
    return archive.source(key, url, False).decode().strip()


def papers(key, name, ra, dec, fetch):
    params = {"-source": name, "-c": f"{ra} {dec:+}", "-c.rs": 5, "-out.all": 1, "-out.add": "_r", "-out.max": 100}
    url = archive.vsx.SERVICE + "?" + urlencode(params)
    root = ElementTree.fromstring(archive.source(key + ".xml", url, fetch))
    info = [dict(tag.attrib) for tag in root.findall(".//{*}INFO")
            if tag.get("name", "").lower() == "error" or tag.get("value", "").upper() in ("ERROR", "OVERFLOW")]
    tables = {}
    for table in root.findall(".//{*}TABLE"):
        cols = [f.get("name") for f in table.findall("{*}FIELD")]
        tables[table.get("name")] = [dict(zip(cols, [c.text for c in row], strict=True)) for row in table.findall(".//{*}TR")]
    return {"service_messages": info, "tables": tables}


def catalina_models(fetch):
    path = HERE / "catalina-2019.json"
    if fetch and not path.exists():
        checks = []
        for index in range(1, 4):
            url = ("https://content.cld.iop.org/journals/0067-0049/242/1/6/revision1/"
                   f"apjsab13b8t{index}_mrt.txt")
            raw = archive.pilot.curl(url, ["--location"])
            entries = [line for line in raw.decode().splitlines() if line.startswith("CSS_J")]
            if len(entries) < 1500:
                raise ValueError("Incomplete Catalina machine-readable article table")
            checks.append({"url": url, "sha256_response": hashlib.sha256(raw).hexdigest(),
                           "rows": len(entries), "matches": [r for r in entries if r.startswith("CSS_J081641.0+102032 ")]})
        archive.pilot.json_write(path, {"retrieved_utc": datetime.now(timezone.utc).isoformat(), "tables": checks})
    return json.loads(path.read_text())["tables"]


def run(fetch):
    result = {}
    for n, entries in [
        ("eb-periods", "J/ApJS/213/9,J/ApJS/242/6,J/MNRAS/503/2979,I/358/veb,J/ApJS/249/18/table2,J/ApJS/249/18/table3,J/MNRAS/498/2833"),
        ("eb-motion", "I/355/gaiadr3"),
    ]:
        result[n] = papers(n, entries, 124.1712104, 10.3422042, fetch)
    result["cv-older"] = papers("cv-older", "J/ApJS/249/18/table2,J/ApJS/249/18/table3,J/AJ/153/204/table5,J/AJ/159/198/table2,J/AJ/162/94/table1,J/MNRAS/456/4441/catalog",
                                7.0227792, 60.6720942, fetch)
    url = "https://rotseweb.physics.smu.edu/transients/j1009/"
    raw = archive.source("rotse-discovery.html", url, fetch)
    if b"100932" not in raw or b"14 February 2005" not in raw:
        raise ValueError("ROTSE discovery record has changed")
    result["rotse_original"] = url
    result["MGAB-V562_discovery"] = discovery(fetch)
    result["catalina_2019_checks"] = catalina_models(fetch)
    auid = "AAVSO 1004-01"
    params = dict(view="api.delim", ident=auid, fromjd=2460401.5, tojd=2460462.5, delimiter="@@@")
    data = archive.source("onset-alternate-aid.txt", "https://vsx.aavso.org/index.php?" + urlencode(params), fetch)
    fields, *rows = data.decode("utf-8-sig").splitlines()
    if not {"obsID", "starName", "fainterThan"} <= set(fields.split("@@@")):
        raise ValueError("Unknown AAVSO format")
    result["onset_alternate_aid_rows"] = len(rows)
    # VSOLJ's star-name spelling is independent of the AAVSO name resolver.
    for alias in ["ROTSE3J100932.2-020155", "ROTSE3J100932", "SDSSJ100932.15-020154.5"]:
        search = dict(mode="view", object_name=alias, sdate="20240401", edate="20240601", observer="", tz="UT-VSNET", asfile="Y")
        vsurl = "http://www.cetus-net.org/cgi-bin/obs_search.cgi?" + urlencode(search)
        data = archive.source(alias + "-vsolj.txt", vsurl, fetch).decode()
        total = re.search(r"Total:\s*(\d+) obs\.", data)
        if not total and not data.rstrip().endswith("Not found."):
            raise ValueError("Unknown VSOLJ response")
        result[alias + "_vsolj_count"] = int(total[1]) if total else 0
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    print(json.dumps(run(p.parse_args().fetch), indent=2))
