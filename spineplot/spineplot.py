from argparse import ArgumentParser
from typing import Optional, Tuple

from analysis import Analysis
from systematic import merge_systematics_files


def _parse_shard(shard_str: Optional[str]) -> Optional[Tuple[int, int]]:
    if not shard_str:
        return None
    parts = shard_str.split('/')
    if len(parts) != 2:
        raise ValueError(f"Invalid --shard format '{shard_str}'; expected 'IDX/N' (e.g. '0/8').")
    idx, total = int(parts[0]), int(parts[1])
    if total < 1 or idx < 0 or idx >= total:
        raise ValueError(f"Invalid --shard values '{shard_str}'; must satisfy 0 <= IDX < N.")
    return (idx, total)


def main(args):
    if args.merge_systematics:
        if not args.save_systematics:
            raise ValueError('--save-systematics is required with --merge-systematics.')
        merge_systematics_files(args.merge_systematics, args.save_systematics)
        return

    if not args.config or not args.input:
        raise ValueError('--config and --input are required unless --merge-systematics is set.')

    shard = _parse_shard(args.shard)
    ana = Analysis(
        args.config,
        args.input,
        workers=args.workers,
        chunk_size=args.chunk_size,
        shard=shard,
        save_systematics=args.save_systematics,
        load_systematics=args.load_systematics,
        output_dir=args.output_dir,
        all_variables=args.all_variables,
        all_systematics=args.all_systematics,
        systematics_only=args.systematics_only,
    )
    if not args.systematics_only and shard is None:
        ana.run()


if __name__ == "__main__":
    parser = ArgumentParser(description="Run spineplot systematics and plotting.")
    parser.add_argument("--config", help="Path to the configuration file")
    parser.add_argument("--input", help="Path to the input ROOT file")
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of parallel worker processes for systematics (default: 1)",
    )
    parser.add_argument(
        "--chunk-size",
        type=int,
        default=None,
        help="Optional streaming entry chunk size for systematic trees",
    )
    parser.add_argument(
        "--shard",
        type=str,
        default=None,
        help="Optional shard specification 'IDX/N' (e.g. '0/8') for parallel grid jobs",
    )
    parser.add_argument(
        "--systematics-only",
        action="store_true",
        help="Compute and save systematics without rendering figures",
    )
    parser.add_argument(
        "--save-systematics",
        type=str,
        default=None,
        help="Path to save computed (or merged) systematics cache (.npz)",
    )
    parser.add_argument(
        "--load-systematics",
        type=str,
        default=None,
        help="Path to load precomputed systematics cache (.npz)",
    )
    parser.add_argument(
        "--merge-systematics",
        nargs="+",
        default=None,
        help="Merge multiple sharded systematics .npz files into --save-systematics",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help="Override output directory for rendered figures",
    )
    parser.add_argument(
        "--all-variables",
        action="store_true",
        help="Compute systematics for all valid configured variables",
    )
    parser.add_argument(
        "--all-systematics",
        action="store_true",
        help="Compute all raw systematic branches instead of only those used by figures",
    )

    main(parser.parse_args())
