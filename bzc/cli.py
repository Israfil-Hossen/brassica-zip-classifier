"""Command-line interface for brassica-zip-classifier."""

from pathlib import Path

import click

from bzc.classifier import (
    classify_fasta,
    lookup_classification,
    list_reference_ids,
)
from bzc import __version__


@click.group()
@click.version_option(version=__version__, prog_name="bzc")
def main():
    """Brassicaceae-calibrated ZIP transporter selectivity classifier."""
    pass


@main.command()
@click.option("--input", "-i", "input_path", required=True,
              type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--output", "-o", "output_path", required=True,
              type=click.Path(dir_okay=False, path_type=Path))
@click.option("--verbose", "-v", is_flag=True, default=False)
def classify(input_path, output_path, verbose):
    """Classify ZIP sequences from a FASTA file."""
    click.echo("Classifying sequences from " + str(input_path) + " ...")
    df = classify_fasta(input_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, sep="\t", index=False)
    click.echo("Wrote " + str(len(df)) + " classifications to " + str(output_path))
    if verbose and len(df) > 0:
        click.echo("")
        click.echo("Classification summary:")
        for cls, count in df["bst_classification"].value_counts().items():
            click.echo("  " + str(count).rjust(4) + "  " + str(cls))


@main.command()
@click.argument("sequence_id")
def lookup(sequence_id):
    """Look up the verified classification for a known sequence ID."""
    result = lookup_classification(sequence_id)
    if result is None:
        click.echo("No reference classification found for: " + sequence_id)
        click.echo("Use 'bzc list' to see available reference IDs.")
        return
    click.echo("Sequence ID:      " + result.sequence_id)
    click.echo("Length (aa):      " + str(result.length))
    click.echo("BST class:        " + result.bst_classification)
    click.echo("Transceptor:      " + result.transceptor_classification)
    click.echo("Final category:   " + result.final_category)
    click.echo("Notes:            " + result.notes)
    click.echo("")
    click.echo("Residues:")
    for pos in sorted(result.residues.keys()):
        click.echo("  R" + str(pos).ljust(4) + " " + result.residues[pos])


@main.command(name="list")
def list_cmd():
    """List all sequence IDs in the bundled reference data."""
    ids = list_reference_ids()
    click.echo("Reference set: " + str(len(ids)) + " sequences")
    for sid in ids:
        click.echo("  " + sid)


@main.command()
def info():
    """Print information about the bundled reference data."""
    from bzc.classifier import (
        ROGERS_POSITIONS,
        STRICTLY_INVARIANT,
        TOLERATED,
        load_reference_classification,
        load_reference_alignment,
    )
    aln = load_reference_alignment()
    cls = load_reference_classification()
    click.echo("brassica-zip-classifier v" + __version__)
    click.echo("")
    click.echo("Bundled reference alignment: " + str(len(aln)) + " sequences")
    click.echo("Bundled BnZIP classifications: " + str(len(cls)))
    click.echo("BST positions (AtIRT1 numbering): " + str(ROGERS_POSITIONS))
    click.echo("Strictly invariant: " + str(STRICTLY_INVARIANT))
    click.echo("Tolerated variants: " + str(TOLERATED))


if __name__ == "__main__":
    main()