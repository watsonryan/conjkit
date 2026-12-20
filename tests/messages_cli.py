## @file messages_cli.py
# @brief Exercise direct CDM review and chronological revision comparisons in the installed CLI.
# @author Watson
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

## @brief Bundled synthetic conjunction for the independent disk reference.
MESSAGE = Path(__file__).resolve().parents[1] / "examples" / "synthetic.cdm"
## @brief Explicit modeling choices for the synthetic case.
LOCAL = ["--independent", "--radius-m", "30"]


## @brief Run one public command with an expected process exit status.
# @param args CLI tokens after the executable name.
# @param code Expected process status.
# @return Standard output or the failure diagnostic.
def invoke(*args, code=0):
    result = subprocess.run([sys.argv[1], *map(str, args)], text=True, capture_output=True)
    assert result.returncode == code, (args, result.returncode, result.stdout, result.stderr)
    return result.stdout or result.stderr


## @brief Read JSON for both complete and incomplete assessments.
# @param args CLI tokens before the JSON option.
# @param code Expected process status.
# @return Decoded report.
def report(*args, code=0):
    return json.loads(invoke(*args, "--json", code=code))


## @brief Check exact provider values, SI conversion and independent local geometry.
# @param tmp Temporary input directory.
def assessment(tmp):
    assert "MESSAGE" in invoke("cdm", "--help")
    text = invoke("cdm", MESSAGE, "--explain")
    assert "SYNTHETIC-001" in text and "1.00E-04" in text and "137 m" in text
    data = report("cdm", MESSAGE)
    row, = data["rows"]
    assert data["complete"] and not data["independent"] and row["local_pc"] is None
    assert row["provider_pc"] == 1e-4 and row["provider_pc_token"] == "1.00E-04"
    assert row["provider_method"] == "SYNTHETIC" and row["relative_speed_m_s"] == 15000
    assert [body["id"] for body in row["objects"]] == ["00001", "00002"]
    assert report("cdm", MESSAGE, "--radius-m", 30)["rows"][0]["local_pc"] is None

    changed = tmp / "changed.cdm"
    changed.write_text(MESSAGE.read_text().replace("MISS_DISTANCE = 137 [m]", "MISS_DISTANCE = 0.200 [km]")
                       .replace("OBJECT = OBJECT1", "COMMENT HBR = 20 [m]\nOBJECT = OBJECT1"))
    local = report("cdm", changed, *LOCAL)["rows"][0]
    assert local["miss_m"] == 200 and local["local_miss_m"] == 137
    plane = local["plane"]
    assert sorted([plane["xx_m2"], plane["yy_m2"]]) == [900, 961]
    assert math.isclose(math.hypot(*plane["mean_m"]), 137)
    assert math.isclose(local["local_pc"], 7.33832755e-5, rel_tol=1e-9)
    assert math.isclose(local["pc_difference"], -2.66167245e-5, rel_tol=1e-8)
    assert local["provider_hbr_m"] == 20 and local["radius_m"] == 30
    assert report("cdm", changed, "--independent")["rows"][0]["local_pc"] < local["local_pc"]
    assert "Local Pc" in invoke("cdm", MESSAGE, *LOCAL)
    invoke("cdm", MESSAGE, "--radius-m", "0", code=2)
    invoke("cdm", MESSAGE, "--json", "--json", code=2)
    invoke("cdm", MESSAGE, MESSAGE, code=2)


## @brief Keep optional provider and local evidence separate through failures and XML input.
# @param tmp Temporary input directory.
def incomplete(tmp):
    data = report("cdm", MESSAGE, "--independent", code=4)
    assert not data["complete"] and "radius" in data["rows"][0]["status"]
    path = tmp / "partial.cdm"
    source = MESSAGE.read_text()
    path.write_text(source[:source.index("CR_R")] + source[source.index("OBJECT = OBJECT2"):])
    row = report("cdm", path, *LOCAL, code=4)["rows"][0]
    assert "covariance" in row["status"] and row["objects"][0]["sigma_rtn_m"] is None
    assert row["local_pc"] is None and row["pc_difference"] is None and row["provider_pc"] == 1e-4
    path.write_text(source.replace("GCRF", "ITRF2014"))
    assert "frame" in report("cdm", path, *LOCAL, code=4)["rows"][0]["status"]
    path.write_text(source.replace("1.00E-04", "1E-308"))
    assert report("cdm", path, *LOCAL)["rows"][0]["provider_pc"] == 1e-308
    path.write_text(source.replace("1.00E-04", "1E-500"))
    row = report("cdm", path, *LOCAL)["rows"][0]
    assert row["provider_pc_token"] == "1E-500" and row["provider_pc"] is None
    assert row["pc_difference"] is None
    path.write_text(source.replace("2024-02-29", "2032-02-29"))
    assert report("cdm", path)["complete"]
    assert report("cdm", path, *LOCAL, code=4)["rows"][0]["local_pc"] is None
    path.write_text("CCSDS_CDM_VERS = 1.0\n")
    assert path.name in invoke("cdm", path, code=2)
    segment = """<segment><metadata><OBJECT>OBJECT1</OBJECT>
<OBJECT_DESIGNATOR>1</OBJECT_DESIGNATOR><CATALOG_NAME>TEST</CATALOG_NAME>
<OBJECT_NAME>A</OBJECT_NAME><INTERNATIONAL_DESIGNATOR>2001-001A</INTERNATIONAL_DESIGNATOR>
<EPHEMERIS_NAME>NONE</EPHEMERIS_NAME><COVARIANCE_METHOD>NONE</COVARIANCE_METHOD>
<MANEUVERABLE>NO</MANEUVERABLE><REF_FRAME>GCRF</REF_FRAME></metadata>
<data><stateVector><X units="km">7000</X><Y units="m">2</Y><Z units="m">0</Z>
<X_DOT units="km/s">0</X_DOT><Y_DOT units="km/s">7.5</Y_DOT><Z_DOT units="m/s">0</Z_DOT>
</stateVector></data></segment>"""
    path.write_text("""<cdm id="CCSDS_CDM_VERS" version="1.0"><header>
<CREATION_DATE>2024-02-28T00:00:00</CREATION_DATE><ORIGINATOR>TEST</ORIGINATOR>
<MESSAGE_ID>XML</MESSAGE_ID></header><body><relativeMetadataData>
<TCA>2024-02-29T00:00:00</TCA><MISS_DISTANCE units="km">1.000</MISS_DISTANCE>
</relativeMetadataData>""" + segment + segment.replace("OBJECT1", "OBJECT2")
                    .replace(">1<", ">2<") + "</body></cdm>")
    row = report("cdm", path)["rows"][0]
    assert row["message_id"] == "XML" and row["miss_m"] == 1000 and row["provider_pc"] is None
    # Raw display preserves this XML. Both segments use 2001-001A, so it cannot identify a pair.
    invoke("cdm", path, *LOCAL, code=2)


## @brief Reject conflicting or duplicated CDM identities before estimating Pc or grouping updates.
# @param tmp Temporary input directory.
def distinct_objects(tmp):
    path = tmp / "identity.cdm"
    source = MESSAGE.read_text()
    aliases = source.replace("CATALOG_NAME = TEST", "CATALOG_NAME = NORAD").replace("00002", "1")
    for text in (source.replace("001B", "001A"), aliases, aliases.replace("001B", "001A")):
        path.write_text(text)
        invoke("cdm", path, *LOCAL, code=2)
        invoke("history", path, code=2)
    for token in ("UNKNOWN", "TEST-1"):
        path.write_text(source.replace("2024-001A", token).replace("2024-001B", token))
        assert report("cdm", path, *LOCAL)["complete"]


## @brief Compare reordered files, distinguish zero from missing and preserve timing and gaps.
# @param tmp Temporary directory for revisions and reports.
def history(tmp):
    assert "history" in invoke("history", "--help")
    folder = tmp / "revisions"
    folder.mkdir()
    first, second = folder / "z.cdm", folder / "a.KVN"
    source = MESSAGE.read_text()
    first.write_text(source)
    later = (source.replace("001\nCOMMENT", "002\nCOMMENT", 1)
             .replace("T00:01:30", "T00:03:30").replace("T00:00:00", "T00:00:01.5")
             .replace("MISS_DISTANCE = 137", "MISS_DISTANCE = 145").replace("1.00E-04", "0")
             .replace("450 [m**2]", "625 [m**2]"))
    second.write_text(later)
    output = tmp / "review"
    data = report("history", second, first, *LOCAL, "--out", output)
    a, b = data["rows"]
    assert data["complete"] and data == report("history", folder, *LOCAL)
    assert a["miss_m"] == 137 and b["miss_m"] == 145 and b["provider_pc"] == 0
    assert b["objects"][0]["sigma_rtn_m"][0] == 25 and a["local_pc"] != b["local_pc"]
    assert b["creation_gap_s"] == 120 and b["tca_shift_s"] == 1.5
    text = invoke("history", folder)
    assert text.index("SYNTHETIC-001") < text.index("SYNTHETIC-002")
    assert json.loads((output / "history.json").read_text()) == data
    with (output / "history.csv").open() as stream:
        records = list(csv.DictReader(stream))
        assert [r["message_id"] for r in records] == ["SYNTHETIC-001", "SYNTHETIC-002"]
        assert float(records[1]["provider_pc"]) == 0 and None not in records[1]
    sums = json.loads((output / "checksums.json").read_text())
    assert sums["history.csv"] == hashlib.sha256((output / "history.csv").read_bytes()).hexdigest()
    invoke("history", folder, "--out", output, code=6)
    gaps = report("history", folder, "--max-gap-s", 119, code=4)
    assert not gaps["complete"] and gaps["rows"][1]["gap"]
    assert report("history", first, second, "--max-gap-s", 120)["complete"]
    invoke("history", folder, "--max-tca-shift-s", 1, code=2)
    for bad in [later.replace("00002", "00003"), later.replace("CONJKIT", "OTHER"),
                later.replace("T00:03:30", "T00:01:30"), later.replace("T00:00:01", "T01:00:01")]:
        second.write_text(bad)
        invoke("history", folder, code=2)
    invoke("history", first, first, code=2)


## @brief Screen successive pair files and refuse to choose among competing visits.
# @param tmp Temporary directory for manifests, pair files and reports.
def predictions(tmp):
    source = MESSAGE.parent / "screen"
    forecast = tmp / "predictions.yaml"
    forecast.write_text("""predictions:
  - {created_utc: 2024-12-31T17:00:00Z, pair: later.yaml}
  - {created_utc: 2024-12-31T12:00:00Z, pair: first.yaml}
""")
    args = ["history", "--predictions", forecast]
    case = (source / "encounter.yaml").read_text()
    (tmp / "first.yaml").write_text(case)
    (tmp / "later.yaml").write_text(case.replace("B.oem", "later.oem"))
    (tmp / "A.oem").write_bytes((source / "A.oem").read_bytes())
    b = (source / "B.oem").read_text()
    (tmp / "B.oem").write_text(b)
    later = tmp / "later.oem"
    later.write_text(b.replace("7000.03", "7000.04"))
    saved = tmp / "forecast"
    data = report(*args, "--out", saved, "--html")
    assert data["complete"] and data["source"] == "predictions"
    assert json.loads((saved / "history.json").read_text()) == data
    assert (saved / "index.html").is_file()
    first, second = data["rows"]
    assert first["message_id"] == "first.yaml" and second["message_id"] == "later.yaml"
    assert first["miss_m"] == 30 and second["miss_m"] == 40
    assert first["local_pc"] > second["local_pc"] > 0 and second["provider_pc"] is None
    assert second["creation_gap_s"] == 18000 and second["tca_shift_s"] == 0
    assert first["tca_utc"] == "2025-01-01T00:00:05.000000000Z"
    assert first["local_pc"] == first["screen"]["visits"][0]["pc"]
    assert first["plane"] == first["screen"]["visits"][0]["plane"]
    with (saved / "history.csv").open() as stream:
        assert [float(r["miss_m"]) for r in csv.DictReader(stream)] == [30, 40]
    assert "later.yaml" in invoke(*args, "--explain")
    invoke(*args, MESSAGE, code=2)
    invoke(*args, "--independent", code=2)
    later.write_text(b.replace("2025-001B", "2025-001C"))
    invoke(*args, code=2)
    later.write_text(b.replace("2025-01-01T00:", "2025-01-01T01:"))
    partial = report(*args, code=4)
    assert not partial["complete"] and partial["rows"][0]["miss_m"] == 30
    assert partial["rows"][1]["status"] == "no_overlap"
    assert partial["rows"][1]["screen"] is None
    later.write_text(b.replace("7000.03", "7000.3"))
    empty = report(*args, code=4)["rows"][1]
    assert empty["status"] == "no_screening_visit" and empty["miss_m"] is None
    assert empty["local_pc"] is None and empty["tca_utc"] is None
    later.write_text(b.replace(" -0.2 0 7.5 0.1", " 0.2 0 7.5 0")
                     .replace(" 0.2 0 7.5 0.1", " -0.2 0 7.5 0"))
    ambiguous = report(*args, code=4)["rows"][1]
    assert len(ambiguous["screen"]["visits"]) > 1 and ambiguous["miss_m"] is None
    assert ambiguous["status"] == "multiple_visits"

    # A local designator alone cannot identify the object across different catalogs.
    tracks = MESSAGE.parent / "tracss" / "tracks"
    primary = (tracks / "001.ocm").read_text().replace("TIME_SYSTEM", "CATALOG_NAME = NORAD\nTIME_SYSTEM")
    identified = primary.replace("TIME_SYSTEM", "INTERNATIONAL_DESIGNATOR = 2025-001A\nTIME_SYSTEM")
    (tmp / "001.ocm").write_text(primary)
    (tmp / "002.ocm").write_bytes((tracks / "002.ocm").read_bytes())
    (tmp / "update.ocm").write_text(identified)
    pair = case.replace("A.oem", "001.ocm").replace("B.oem", "002.ocm")
    (tmp / "first.yaml").write_text(pair)
    (tmp / "later.yaml").write_text(pair.replace("001.ocm", "update.ocm"))
    assert report(*args)["complete"]  # A later revision can supply the international designator.
    (tmp / "001.ocm").write_text(identified)
    for changed in (identified.replace("001A", "001B"), primary.replace("NORAD", "OTHER")):
        (tmp / "update.ocm").write_text(changed)
        invoke(*args, "--out", tmp / "mismatched", code=2)
        assert not (tmp / "mismatched").exists()

    # The same elapsed seconds can denote distinct absolute TCAs in successive predictions.
    for name in ("A.csv", "B.csv"):
        (tmp / name).write_bytes((source / name).read_bytes())
    for name in ("first.yaml", "later.yaml"):
        (tmp / name).write_text(case.replace(".oem", ".csv"))
    invoke(*args, code=2)
    clocks = (forecast.read_text()
              .replace("pair: first", "origin_utc: 2025-01-01T00:00:00Z, pair: first")
              .replace("pair: later", "origin_utc: 2025-01-01T00:00:02Z, pair: later"))
    forecast.write_text(clocks)
    updated = report(*args)["rows"][1]
    assert updated["tca_shift_s"] == 2 and updated["local_pc"] is None
    invoke(*args, "--max-tca-shift-s", 1, code=2)
    forecast.write_text(clocks.replace("T17:00:00", "T12:00:00"))
    invoke(*args, code=2)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        for test in [assessment, incomplete, distinct_objects, history, predictions]:
            test(Path(directory))
