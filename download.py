"""Download the source files and check that they are identical to the ones used in the paper.

Usage (from the package folder):
    python download.py            files for the registered analysis (ClinVar, TOGA species table and alignments)
    python download.py vep        also the two older ClinVar files that g01/kod/vep_covariates.py needs
    python download.py design     also the two ClinVar summaries from which the design files were built
    python download.py checks     also all older ClinVar files and the single submissions (about 0.6 GB) for the checks added later
    python download.py --check    only check the files that are already there

The laboratory score sets are fetched by reproduce.py itself, one every three seconds, because MaveDB limits the number of requests.
"""
import csv, hashlib, os, sys, time, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def get(url, path):
    for k in range(4):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (data download script)"})
            with urllib.request.urlopen(request, timeout=300) as r, open(path + ".part", "wb") as out:
                while block := r.read(1 << 20):
                    out.write(block)
            os.replace(path + ".part", path)
            return
        except OSError as error:
            print("  retry after", error, flush=True)
            time.sleep(5 * (k + 1))


def main(args):
    parts = {"main"} | ({"vep"} if "vep" in args else set()) | ({"vep", "design"} if "design" in args else set()) | ({"vep", "design", "checks"} if "checks" in args else set())
    with open(os.path.join(HERE, "data_files.csv"), encoding="utf-8") as f:
        files = [r for r in csv.DictReader(f) if r["part"] in parts]
    missing = different = 0
    for row in files:
        path = os.path.join(HERE, *row["path"].split("/"))
        if not os.path.exists(path) and "--check" not in args:
            os.makedirs(os.path.dirname(path), exist_ok=True)
            print(f"downloading {row['path']} ({int(row['bytes']) / 1e6:.1f} MB)", flush=True)
            get(row["url"], path)
        if not os.path.exists(path):
            missing += 1
            print("MISSING   ", row["path"])
        elif sha256(path) != row["sha256"]:
            different += 1
            print("DIFFERENT ", row["path"], "- not the version used in the paper")
    print(f"{len(files)} files: {len(files) - missing - different} identical, {different} different, {missing} missing")
    return 1 if missing or different else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
