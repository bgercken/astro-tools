from pathlib import Path
from astropy.io import fits
import argparse

FILTER_MAP = {
    "H": "Ha",
    "O": "OIII",
    "S": "SII",
    "L": "L",
    "R": "R",
    "G": "G",
    "B": "B",
}

def normalize_filter(value: str) -> str:
    value = value.strip().upper()

    if value in FILTER_MAP:
        return FILTER_MAP[value]

    # allow direct names
    allowed = {"HA", "OIII", "SII", "L", "R", "G", "B"}
    if value in allowed:
        return value

    return value


def patch_headers(root: Path, forced_filter: str | None, dry_run=True):
    count = 0

    for path in root.rglob("*.fit"):

        # Determine filter
        if forced_filter:
            filter_value = normalize_filter(forced_filter)
        else:
            parent = path.parent.name.upper()
            if parent not in FILTER_MAP:
                continue
            filter_value = FILTER_MAP[parent]

        if dry_run:
            print(f"[DRY RUN] {path} -> FILTER={filter_value}")
            count += 1
            continue

        try:
            with fits.open(path, mode="update") as hdul:
                hdr = hdul[0].header
                hdr["FILTER"] = filter_value
                hdul.flush()

            print(f"Patched: {path.name} -> FILTER={filter_value}")
            count += 1

        except Exception as e:
            print(f"ERROR: {path}")
            print(e)

    print(f"\nProcessed {count} file(s)")


def main():
    parser = argparse.ArgumentParser(description="Patch FITS FILTER header")
    parser.add_argument("root", help="Root folder (e.g. F:\\AstroCache)")
    parser.add_argument(
        "--filter",
        help="Force filter for all files (e.g. H, O, S, Ha, OIII, SII)"
    )
    parser.add_argument("--apply", action="store_true", help="Apply changes (default is dry run)")
    args = parser.parse_args()

    root = Path(args.root)

    if not root.exists():
        print(f"Path does not exist: {root}")
        return

    patch_headers(
        root=root,
        forced_filter=args.filter,
        dry_run=not args.apply
    )


if __name__ == "__main__":
    main()