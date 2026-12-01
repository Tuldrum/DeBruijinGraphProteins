import argparse

from app.FastaProcessor import FastaProccesor


def validate_file_path(path):
    if not path:
        raise ValueError("File path cannot be empty")
    return path


def build_parser():
    parser = argparse.ArgumentParser(description="DeBruijn-Based Tandem Repeats Finder")
    parser.add_argument(
        "--output_folder_path",
        type=validate_file_path,
        required=True,
        help="Path to the output folder",
    )
    parser.add_argument(
        "--input_fasta_path",
        type=validate_file_path,
        required=True,
        help="Path to the input fasta file",
    )
    parser.add_argument(
        "--k_mer_size",
        type=int,
        default=3,
        help="Size of k-mer, greater than or equal to 3 (default: 3).",
    )
    parser.add_argument("--sml", type=int, default=14, help="SML (default: 14)")
    parser.add_argument(
        "--minimal_size",
        type=int,
        default=9,
        help="Minimal size of a reported tandem repeat (default: 9)",
    )
    parser.add_argument(
        "--umbral",
        type=int,
        default=2,
        help="Allowed variation between distances of the same tandem repeat (default: 2)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of workers for parallel processing (default: 4)",
    )
    parser.add_argument(
        "--max_dist_pos",
        type=int,
        default=3,
        help="Max distance between cycles joined into the same tandem repeat (default: 3)",
    )
    parser.add_argument(
        "--min_cycles_joined",
        type=int,
        default=3,
        help="Minimum number of joined cycles required to report a tandem repeat (default: 3)",
    )
    return parser


def _validate_args(args):
    if args.k_mer_size < 3:
        raise ValueError("k-mer size must be greater than or equal to 3")
    if args.minimal_size < 9:
        raise ValueError("minimal_size must be greater than or equal to 9")
    if args.umbral < 0:
        raise ValueError("umbral must be greater than or equal to 0")
    if args.sml <= 0:
        raise ValueError("SML must be greater than zero")
    if args.workers <= 0:
        raise ValueError("Number of workers must be greater than zero")
    if args.max_dist_pos <= 0:
        raise ValueError("max_dist_pos must be greater than zero")
    if args.min_cycles_joined < 0:
        raise ValueError("min_cycles_joined must be greater than or equal to 0")


def main(argv=None):
    args = build_parser().parse_args(argv)
    _validate_args(args)
    FastaProccesor().process_sequences_in_parallel(
        output_folder_path=args.output_folder_path,
        input_fasta_path=args.input_fasta_path,
        k=args.k_mer_size,
        sml=args.sml,
        minimal_size=args.minimal_size,
        umbral=args.umbral,
        workers=args.workers,
        max_dist_pos=args.max_dist_pos,
        min_cycles_joined=args.min_cycles_joined,
    )


if __name__ == "__main__":
    main()
