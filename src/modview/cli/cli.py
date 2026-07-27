import argparse

from modview.app.app import app
from modview.app.state import state
from modview.app.layout import create_layout
from modview.app.callbacks import register_callbacks

from modview.pipeline.bed_pipeline_genomic import BedPipelineGenomic
from modview.pipeline.bam_pipeline_genomic import BamPipelineGenomic
from modview.pipeline.bed_pipeline_transcriptomic import BedPipelineTranscriptomic
from modview.pipeline.bam_pipeline_transcriptomic import BamPipelineTranscriptomic

PIPELINE_CLASSES = {
    ("genomic", "bed"): BedPipelineGenomic,
    ("genomic", "bam"): BamPipelineGenomic,
    ("transcriptomic", "bed"): BedPipelineTranscriptomic,
    ("transcriptomic", "bam"): BamPipelineTranscriptomic,
}


def parse_args():
    parser = argparse.ArgumentParser(prog="modview")

    parser.add_argument(
        "--alignment",
        choices=["genomic", "transcriptomic"],
        required=True,
        help="Whether the input files are aligned to the genome or the transcriptome",
    )
    parser.add_argument(
        "--file-type",
        choices=["bed", "bam"],
        required=True,
        help="Input file format: modkit bedmethyl (.bed) or aligned reads (.bam)",
    )
    parser.add_argument(
        "--files",
        nargs="+",
        action="append",
        required=True,
        metavar=("CONDITION", "FILES"),
        help="e.g. --files HEK /data/sample1 /data/sample2 --files UHRR /data/sample3",
    )
    parser.add_argument("--min-coverage", type=int, default=None)
    parser.add_argument("--min-mod-freq", type=float, default=None)
    parser.add_argument("--gtf", required=True, help="Gencode annotation (GTF) path")
    parser.add_argument(
        "--fasta",
        required=True,
        help="Reference FASTA path (genomic or transcriptomic, matching --alignment)",
    )

    target_group = parser.add_mutually_exclusive_group(required=True)
    target_group.add_argument(
        "--gene-name", help="e.g. 'BRCA1' (genomic alignment only)"
    )
    target_group.add_argument(
        "--transcript-id", help="e.g. 'ENST00000357654.9'"
    )
    target_group.add_argument(
        "--genomic-position",
        help="e.g. 'chr2:67281276-68510772' (genomic alignment only)",
    )

    args = parser.parse_args()

    if args.alignment == "transcriptomic" and (args.gene_name or args.genomic_position):
        parser.error(
            "--gene-name/--genomic-position require --alignment genomic; "
            "transcriptomic targets must use --transcript-id"
        )

    return args


def _build_files(args) -> dict[str, list[str]]:
    files_by_condition = {}
    for group in args.files:
        if len(group) < 2:
            raise ValueError(
                "--files requires a condition name followed by at least one file path"
            )
        condition, *paths = group
        files_by_condition[condition] = paths
    return files_by_condition


def _build_target(args) -> dict:
    if args.gene_name:
        return {"gene_name": args.gene_name}
    if args.transcript_id:
        return {"transcript_id": args.transcript_id}

    chromosome, rest = args.genomic_position.split(":")
    start, end = rest.split("-")
    return {"genomic_position": (chromosome, int(start), int(end))}


def build_pipeline(args):
    pipeline_cls = PIPELINE_CLASSES[(args.alignment, args.file_type)]
    return (
        pipeline_cls()
        .load_files(_build_files(args))
        .filter(
            min_coverage=args.min_coverage,
            min_modification_frequency=args.min_mod_freq,
        )
        .load_reference(args.gtf)
        .load_fasta(args.fasta)
        .set_target(**_build_target(args))
    )


def main():
    args = parse_args()
    pipeline = build_pipeline(args)
    fig = pipeline.visualize()

    state.fig = fig
    state.modview = pipeline.modview
    state.mapped = pipeline.mapped

    app.layout = create_layout(state.fig, state.modview)
    register_callbacks(app, state)
    app.run(debug=True, use_reloader=False)


if __name__ == "__main__":
    main()
