"""Recover VSX source sheets, optical survey priors and observer coverage."""

import argparse
import email
from email import policy
import gzip
import hashlib
import html
import json
import re
from datetime import datetime, timezone
from urllib.parse import urlencode
from xml.etree import ElementTree

from check import HERE, archive

STARS = {"MGAB-V562": (7.0227792, 60.6720942, "1498911", "mgab-v551-v600")}
NAMES = {
    "ROTSE3 J100932.2-020155": "132437",
    "MGAB-V562": "1498911",
    "CSS_J081641.0+102032": "376286",
}


def bulletins(fetch):
    summary = {}
    for name in ["vsnet-alert", "vsnet-outburst", "vsnet-campaign-dn"]:
        addr = name + "@ooruri.kusastro.kyoto-u.ac.jp"
        url = (f"http://ooruri.kusastro.kyoto-u.ac.jp/mailman3/hyperkitty/list/{addr}/export/"
               f"{addr}-2024-05.mbox.gz?start=2024-04-15&end=2024-06-01")
        key = name + "-2024"
        if fetch and not (HERE / (key + ".json")).exists():
            raw = archive.pilot.curl(url, [])
            blocks = re.split(br"(?m)^From .+?\n", gzip.decompress(raw))[1:]
            matches = []
            for block in blocks:
                msg = email.message_from_bytes(block, policy=policy.default)
                content = msg.get_body(preferencelist=("plain",)).get_content()
                subject = str(msg["Subject"])
                if any(q in (subject + " " + content).lower() for q in ["100932", "aaktwky", "1009-02"]):
                    lines = []
                    for section in re.split(r"(?m)(?=^\*\* )", content):
                        if "100932" not in section.partition("\n")[0]:
                            continue
                        for row in section.splitlines()[1:]:
                            if not row.strip():
                                continue
                            match = re.match(r"\s*(\d{8}\.\d+)\s+(\S+)\s+(?:#+\s*)?\((.*?)\s*(?:\(|\))", row)
                            if not match:
                                raise ValueError(f"Unparsed measurement in {subject}: {row}")
                            lines.append(match.groups())
                    matches.append({"subject": subject, "date": str(msg["Date"]), "data": lines})
            selected = json.dumps(matches, indent=2).encode()
            (HERE / (key + ".gz")).write_bytes(gzip.compress(selected, mtime=0))
            archive.pilot.json_write(HERE / (key + ".json"), {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                "sha256_full_response": hashlib.sha256(raw).hexdigest(), "mailbox_messages": len(blocks),
                "sha256_uncompressed": hashlib.sha256(selected).hexdigest()})
        notices = json.loads(archive.source(key, url, False))
        summary[name] = {
            "reports": [{"subject": r["subject"], "date": r["date"]} for r in notices],
            "measurements": sorted({tuple(obs) for r in notices for obs in r["data"]}),
        }
    return summary


def run(fetch):
    result = {}
    for n, oid in NAMES.items():
        api = "https://vsx.aavso.org/index.php?" + urlencode({"view": "api.object", "ident": n})
        source = ElementTree.fromstring(archive.source(oid + "-vsx.xml", api, fetch))
        obj = {el.tag: el.text for el in source}
        if obj["OID"] != oid:
            raise ValueError("Wrong variable identifier")
        url = "https://vsx.aavso.org/index.php?view=detail.top&oid=" + oid
        history = archive.source(oid + "-vsx.html", url, fetch).decode()
        text = " ".join(html.unescape(re.sub(r"<[^>]+>", " ", history)).split())
        result[n] = {"vsx": obj, "original_refs": text.split("Roll over index number to view submission details.")[-1].split("External Links")[0],
                     "history": text.split("Click revision number to view details of that revision.")[-1].split("Guidelines")[0]}
    name = "ROTSE3 J100932.2-020155"
    fields = dict(view="api.delim", ident=name, fromjd=2460401.5, tojd=2460462.5, delimiter="@@@")
    url = "https://vsx.aavso.org/index.php?" + urlencode(fields)
    table = archive.source("onset-aid.txt", url, fetch).decode("utf-8-sig").splitlines()
    names = table[0].split("@@@")
    if not {"mag", "JD", "obsID"} <= set(names):
        raise ValueError("Unexpected AAVSO columns")
    rows = [dict(zip(names, line.split("@@@"), strict=True)) for line in table[1:]]
    result[name]["aavso_rows"] = len(rows)
    result[name]["aavso_dates"] = sorted({str(archive.pilot.day_of(float(r["JD"]))) for r in rows})
    result["vsnet"] = bulletins(fetch)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true")
    print(json.dumps(run(p.parse_args().fetch), indent=2))
