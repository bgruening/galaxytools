import argparse
import hashlib
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description="Verify downloaded Sylph taxonomy metadata.")
    parser.add_argument("metadata", type=Path)
    parser.add_argument("expected_md5")
    args = parser.parse_args()

    try:
        digest = hashlib.md5(usedforsecurity=False)
    except TypeError:
        # Sylph-tax also supports Python releases before this keyword was added.
        digest = hashlib.md5()
    try:
        with args.metadata.open("rb") as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
    except FileNotFoundError:
        parser.exit(1, f"Missing Sylph taxonomy metadata: {args.metadata}\n")
    except OSError as error:
        parser.exit(1, f"Could not read Sylph taxonomy metadata {args.metadata}: {error.strerror}\n")

    actual_md5 = digest.hexdigest()
    if actual_md5 != args.expected_md5:
        parser.exit(
            1,
            f"Sylph taxonomy metadata MD5 mismatch for {args.metadata}: "
            f"got {actual_md5}, expected {args.expected_md5}\n",
        )


if __name__ == "__main__":
    main()
