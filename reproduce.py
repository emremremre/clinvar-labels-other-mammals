"""Repeat the registered analysis with the registered code and compare every line with the stored output.

Usage (from the package folder, after download.py):  python reproduce.py

The plan, the code and the design files are checked against their registered SHA-256 values first. One registered file is not in the
package: g01/cikti/vep.csv, with values of third parties (AlphaMissense, REVEL, gnomAD). Without it the five lines that use these
values are skipped and listed at the end. To include them run "python download.py vep" and "python g01/kod/vep_covariates.py".
"""
import hashlib, os, re, sys

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("veri/mavedb/raw", exist_ok=True)
VEP = "g01/cikti/vep.csv"
VEP_LINES = ("+ gnomAD frequency", "main model, variants with AlphaMissense", "without splice-region variants")


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def seal():
    plan = "g01/onkayit/PREREGISTRATION.md"
    with open("g01/onkayit/PREREGISTRATION.sha256", encoding="utf-8") as f:
        assert sha(plan) == f.read().split()[0], "the plan differs from the registered one"
    with open("g01/onkayit/CODE_SHA256.txt", encoding="utf-8") as f:
        for line in f:
            h, p = line.split(None, 1)
            p = p.strip()
            if p == VEP:
                state = "not present" if not os.path.exists(p) else "identical" if sha(p) == h else "different from the registered file"
                print("predictor values (vep.csv):", state)
            else:
                assert sha(p) == h, "differs from the registered file: " + p
    print("plan, code and design files: identical to the registration")


def main():
    seal()
    sys.path.insert(0, "g01/kod")
    import analyse_g01 as A

    d = A.design()
    labels = A.read_follow(A.FOLLOW, set(d.allele))
    print("laboratory score sets: stored ones are used, missing ones are fetched from MaveDB (up to about 20 minutes)", flush=True)
    score, normal = A.read_lab()
    out = []
    R = A.run_labels(d, labels, out)
    out.append("")
    R.update(A.run_lab(d, score, normal, out))
    A.verdict(R, out)
    new = "\n".join(out).split("\n")
    os.makedirs("new_outputs", exist_ok=True)
    with open("new_outputs/result.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(new) + "\n")
    with open("reference_outputs/result_real.txt", encoding="utf-8") as f:
        old = f.read().rstrip("\n").split("\n")
    old = old[next(i for i, x in enumerate(old) if x.startswith("Follow-up class")):]   # the lines before are the registration note
    squeeze = lambda x: re.sub(r"\s+", " ", x).strip()
    a, b = [squeeze(x) for x in old if x.strip()], [squeeze(x) for x in new if x.strip()]
    skipped = [x for x in a if x not in b and x.startswith(VEP_LINES)] if not os.path.exists(VEP) else []
    differ = [x for x in a if x not in b and x not in skipped]
    extra = [x for x in b if x not in a]
    print("\n".join(new))
    print(f"\n{len(a)} lines in the stored output: {len(a) - len(skipped) - len(differ)} identical, {len(differ)} different, {len(skipped)} skipped (no predictor values)")
    for x in skipped:
        print("  skipped:", x)
    for x in differ:
        print("  stored: ", x)
    for x in extra:
        print("  new:    ", x)
    print("everything that was run agrees" if not differ and not extra else "THERE ARE DIFFERENCES")
    return 1 if differ or extra else 0


if __name__ == "__main__":
    sys.exit(main())
