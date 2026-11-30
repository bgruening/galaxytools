import argparse
import hashlib
from http.client import HTTPException
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen


def download_index(url, destination, expected_size=None, expected_md5=None):
    destination.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.md5(usedforsecurity=False) if expected_md5 is not None else None
    size = 0
    staged = NamedTemporaryFile(dir=destination.parent, suffix=".part", delete=False)
    staged_path = Path(staged.name)
    try:
        with staged, urlopen(url, timeout=60) as response:
            transfer_size = None
            if response.status is not None:
                if response.status != 200:
                    raise ValueError(f"Expected a complete HTTP 200 response, got HTTP {response.status}")
                if "Content-Range" in response.headers:
                    raise ValueError("Unexpected Content-Range on index download")
                if "Transfer-Encoding" not in response.headers:
                    transfer_size = response.length
                if transfer_size == 0:
                    raise ValueError("Empty index download (Content-Length is zero)")
            if expected_size is None and transfer_size is None:
                raise ValueError("Legacy index download requires a positive HTTP Content-Length")
            for chunk in iter(lambda: response.read(1024 * 1024), b""):
                size += len(chunk)
                if expected_size is not None and size > expected_size:
                    raise ValueError(f"Index download exceeds the expected {expected_size} bytes")
                if digest is not None:
                    digest.update(chunk)
                staged.write(chunk)
        if size == 0:
            raise ValueError("Empty index download")
        if transfer_size is not None and size != transfer_size:
            raise ValueError(f"HTTP index download has {size} bytes, expected {transfer_size} from Content-Length")
        if expected_size is not None and size != expected_size:
            raise ValueError(f"Index download has {size} bytes, expected {expected_size}")
        if digest is not None and digest.hexdigest() != expected_md5:
            raise ValueError(f"Index MD5 is {digest.hexdigest()}, expected {expected_md5}")
        staged_path.chmod(0o644)
        staged_path.replace(destination)
    finally:
        staged_path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description="Download and verify a Sylph index.")
    parser.add_argument("url")
    parser.add_argument("destination", type=Path)
    parser.add_argument("size", type=int, nargs="?")
    parser.add_argument("md5", nargs="?")
    args = parser.parse_args()
    if (args.size is None) != (args.md5 is None):
        parser.error("size and md5 must be provided together")
    try:
        download_index(args.url, args.destination, args.size, args.md5)
    except (HTTPException, OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
