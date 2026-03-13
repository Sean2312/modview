import argparse
from modview.pipeline.genomic_pipeline import GenomicPipeline
from modview.readers.bed_reader import BedReader
from modview.app.app import app
from modview.app.layout import create_layout


def parse_args():
    parser = argparse.ArgumentParser(prog="modview")

    parser.add_argument("--files", nargs="+", action="append", metavar=("CONDITION", "FILES"))
    parser.add_argument("--min-coverage", type=int)
    parser.add_argument("--min-mod-freq", type=float)
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--fasta", required=True)

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--gene-name", help="e.g. 'BRCA1'")
    group.add_argument("--transcript-id", help="e.g. 'ENST00000357654.9'")
    group.add_argument("--genomic-position", help="e.g. 'chr2:67281276-68510772'")

    args = parser.parse_args()
    return args

def _build_files(args) -> dict:
    files = {}
    for group in args.files:
        if len(group) < 2:
            print(f"Error: --files requires a condition name and at least one file")
            exit
        condition, *paths = group
        files[condition] = paths
    return files 

def build_config(args) -> dict:
    
    if args.gene_name:
        target = {"gene_name": args.gene_name}
    elif args.transcript_id:
        target = {"transcript_id": args.transcript_id}
    elif args.genomic_position:
        chr, rest = args.genomic_position.split(":")
        start, end = rest.split("-")
        target = {"genomic_position": (chr, int(start), int(end))}

    config = {
        "files": _build_files(args),
        "reference": args.gtf,
        "fasta": args.fasta,
        "min_coverage": args.min_coverage,
        "min_mod_freq": args.min_mod_freq,
        "target": target
    }
    return config

def build_pipeline(config: dict) -> GenomicPipeline:
    pipeline = (
        GenomicPipeline()
        .load_files(config["files"], reader=BedReader())
        .load_reference(config["reference"])
        .load_fasta(config["fasta"])
        .filter(
            min_coverage=config["min_coverage"],
            min_modification_frequency=config["min_mod_freq"]
        )
        .set_target(**config["target"])
    )
    return pipeline

def main():
    args = parse_args()
    config = build_config(args)
    pipeline = build_pipeline(config)

    fig = pipeline.visualize()
    mv = pipeline._modview
    mapped = pipeline._mapped

    from modview.app.app import app
    from modview.app.layout import create_layout
    from modview.app.callbacks import register_callbacks

    app.layout = create_layout(fig, mv)
    register_callbacks(app, mv, mapped)
    app.run(debug=True, use_reloader=False)
    
if __name__ == "__main__":
    main()