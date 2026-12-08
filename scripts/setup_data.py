"""Copy verified source archives into the repository's ignored local data directory.
Usage: python scripts/setup_data.py --source ~/Downloads [--full-didnt]
Default extraction omits large watermask GeoTIFFs not needed by current models.
Original archives are retained, including all omitted data. Never deletes downloads.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
MANIFEST = DATA / "provenance.json"
DELTAS = ("Colville", "Lena", "Mossy", "Niger", "Red", "Selenga",
          "Yukon", "Mississippi", "Wax")


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def copy_verified(source, dest, expected):
    if dest.exists():
        if sha256(dest) != expected:
            raise ValueError(f"Existing archive differs from manifest: {dest}")
        return
    if not source.is_file() or sha256(source) != expected:
        raise ValueError(f"Missing file or checksum mismatch: {source}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    temp = dest.with_suffix(dest.suffix + ".tmp")
    shutil.copy2(source, temp)
    if sha256(temp) != expected:
        temp.unlink()
        raise ValueError(f"Copy checksum mismatch: {source}")
    temp.replace(dest)


def extract(z, directory, skip_tif=False):
    for info in z.infolist():
        rel = PurePosixPath(info.filename)
        if rel.is_absolute() or ".." in rel.parts or "\\" in info.filename:
            raise ValueError(f"Unsafe archive path: {info.filename}")
        if info.is_dir() or rel.name == ".DS_Store" or "__MACOSX" in rel.parts:
            continue
        if skip_tif and rel.suffix.lower() in (".tif", ".tiff"):
            continue
        path = directory.joinpath(*rel.parts)
        if not path.resolve().is_relative_to(directory.resolve()):
            raise ValueError(f"Unsafe extraction destination: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)
        with z.open(info) as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path.home() / "Downloads")
    p.add_argument("--full-didnt", action="store_true")
    args = p.parse_args()
    files = json.loads(MANIFEST.read_text())["files"]
    archives = DATA / "archives"
    for entry in files:
        name = entry["name"]
        copy_verified(args.source / name, archives / name, entry["sha256"])
        print("Verified:", name)
    with zipfile.ZipFile(archives / "u732j-osfstorage-archive.zip") as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read("DIDNT.zip"))) as inner:
            extract(inner, DATA, skip_tif=not args.full_didnt)
    dong = DATA / "dong"
    dong.mkdir(exist_ok=True)
    shutil.copy2(archives / "master_text.csv", dong / "master_text.csv")
    with zipfile.ZipFile(archives / "outlet_metrics.zip") as z:
        extract(z, dong)
    with zipfile.ZipFile(archives / "science.ady6805_data_s1_to_s3.zip") as z:
        extract(z, dong / "supplement")
    required = []
    for name in DELTAS:
        required += [DATA / "DIDNT/NetworkNodesAndLinks" / f"{name}_{kind}.json"
                     for kind in ("links", "nodes")]
        required += [DATA / "DIDNT/RawData" / name / f"{kind}.{ext}"
                     for kind in ("inlet", "shoreline")
                     for ext in ("shp", "shx", "dbf", "prj")]
        required.append(dong / "outlet_metrics" / f"{name}_outlet.csv")
    missing = [str(x) for x in required if not x.is_file()]
    if missing:
        raise FileNotFoundError("\n".join(missing))
    print(f"Validated {len(required)} required geographical inputs across nine deltas.")
    print("Local data ready:", DATA)


if __name__ == "__main__":
    main()
