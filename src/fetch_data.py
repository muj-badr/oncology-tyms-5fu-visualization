import argparse

from src.data import download_sources


def main() -> None:
    parser = argparse.ArgumentParser(description="Download official CellMiner source files.")
    parser.add_argument("--force", action="store_true", help="Replace existing downloads.")
    args = parser.parse_args()
    download_sources(force=args.force)


if __name__ == "__main__":
    main()
