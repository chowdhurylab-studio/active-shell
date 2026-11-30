"""Command-line interface for pure-Python PocketMatch Step3 scoring."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

from .core import CabbageFormatError, format_pairs, format_scores, read_cabbage, score_all


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pypm-pocketmatch",
        description="Score legacy PocketMatch v2 cabbage descriptors in Python.",
    )
    parser.add_argument("cabbage", type=Path, help="legacy concatenated .cabbage file")
    parser.add_argument(
        "--scores",
        type=Path,
        default=Path("PocketMatch_score.txt"),
        help="score output path (default: %(default)s)",
    )
    parser.add_argument(
        "--pairs",
        type=Path,
        default=Path("PocketMatch_pairs.txt"),
        help="SUMA pair output path (default: %(default)s)",
    )
    parser.add_argument(
        "--force", action="store_true", help="allow replacing an existing output file"
    )
    return parser


def _assert_writable(path: Path, force: bool) -> None:
    if path.exists() and not force:
        raise FileExistsError(f"refusing to overwrite existing output: {path} (use --force)")


def _write(path: Path, content: str | bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(content, bytes):
        path.write_bytes(content)
    else:
        path.write_text(content, encoding="ascii", newline="")


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    if args.scores == args.pairs:
        print("--scores and --pairs must name different files", file=sys.stderr)
        return 2
    try:
        _assert_writable(args.scores, args.force)
        _assert_writable(args.pairs, args.force)
        records = score_all(read_cabbage(args.cabbage))
        scores = format_scores(records)
        pairs = format_pairs(records)
        _write(args.scores, scores)
        _write(args.pairs, pairs)
    except (CabbageFormatError, FileExistsError, OSError, ValueError) as exc:
        print(f"pypm-pocketmatch: {exc}", file=sys.stderr)
        return 2
    print(f"scored {len(records)} unique pairs; wrote {args.scores} and {args.pairs}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
