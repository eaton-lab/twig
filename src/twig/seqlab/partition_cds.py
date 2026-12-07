"""Generate nonoverlapping codon-position partitions for aligned CDS FASTAs."""

from twig.seqlab.align_cds import _profile_records


def _partition_text(length, number, models):
    if not length or length % 3:
        raise ValueError("Aligned CDS width must be a positive multiple of three")
    positions = {2: [(1, 2), (3,)], 3: [(1,), (2,), (3,)]}[number]
    if len(models) == 1:
        models = models * number
    if len(models) != number:
        raise ValueError("--number should match length of --model")
    lines = []
    for model, group in zip(models, positions):
        name = "_".join(map(str, group))
        ranges = ", ".join(f"{start}-{length}\\3" for start in group)
        lines.append(f"{model}, gene_pos{name} = {ranges}")
    return "\n".join(lines) + "\n"


def run_partition_cds(args):
    """Print codon-position partitions for a validated alignment.

    Args
    ----
    args : argparse.Namespace
        Input FASTA, partition count and one or more model names.

    Returns
    -------
    None
        Writes partition definitions to standard output.

    Raises
    ------
    TwigError
        If the alignment has invalid records, unequal widths or incomplete codons.
    ValueError
        If the model count does not match the partition count.
    """
    records = _profile_records(args.input, aligned=True)
    print(
        _partition_text(len(next(iter(records.values()))), args.number, args.model),
        end="",
    )


def main():
    """Run the standalone codon partition CLI.

    Args
    ----
    None

    Returns
    -------
    None
        Prints the partition definitions.

    Raises
    ------
    TwigError
        If the input alignment is invalid.
    """
    from twig.cli.subcommands import get_parser_partition_cds

    run_partition_cds(get_parser_partition_cds().parse_args())


if __name__ == "__main__":
    main()
