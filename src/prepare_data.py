import json

from src.data import build_processed_data


def main() -> None:
    manifest = build_processed_data()
    print(json.dumps(manifest["validation"], indent=2))


if __name__ == "__main__":
    main()
