from downloader import download_zhuang_abca
from reference_subsetting import create_meta_and_adata
from integration_projection_metrics import integration_projection
#files = download_zhuang_abca(output_dir="data")

#adata_ref = create_meta_and_adata(RoI, IF_WRITE)

import argparse
import sys
from pathlib import Path


def run_imputation(input_path, reference_path, output_dir, run_name):
    """Placeholder. All four arguments are optional until a real module is wired in."""
    print("Imputation placeholder called.")
    print(f"  input={input_path}, reference={reference_path}, output={output_dir}, run={run_name}")


def plot_projection(adata_sc, output_dir, run_name):
    """Save a scatter plot using two coordinates already present in the projected AnnData."""
    from matplotlib.figure import Figure

    embedding_keys = ("X_umap", "X_scANVI", "X_scVI", "X_pca", "spatial")
    for key in embedding_keys:
        coordinates = adata_sc.obsm.get(key)
        if coordinates is not None and len(coordinates.shape) == 2 and coordinates.shape[1] >= 2:
            break
    else:
        raise ValueError(
            f"The default plotter needs two columns in one of adata_sc.obsm {embedding_keys}. "
            "Pass your plotting function as plot_fn to use a different result."
        )

    if hasattr(coordinates, "iloc"):  # pandas DataFrame
        xy = coordinates.iloc[:, :2].to_numpy()
    else:
        xy = coordinates[:, :2]
        if hasattr(xy, "toarray"):  # sparse matrix
            xy = xy.toarray()

    figure = Figure(figsize=(6, 5), tight_layout=True)
    ax = figure.subplots()
    ax.scatter(xy[:, 0], xy[:, 1], s=3, alpha=0.6, linewidths=0)
    ax.set(title=run_name, xlabel=f"{key} 1", ylabel=f"{key} 2")
    output = Path(output_dir) / f"{Path(run_name).name}_projection.png"
    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=160)
    print(f"Saved plot to {output}")


def _prefetch_value(value):
    """Accept integer syntax from older commands and explicit Boolean strings."""
    if value.lower() in ("1", "true"):
        return True
    if value.lower() in ("0", "false"):
        return False
    raise argparse.ArgumentTypeError("expected 1, 0, true, or false")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Download a reference, impute, or classify a brain dataset.",
        epilog=(
            "Classification requires --INPUT_DIR, --OUTPUT_DIR, --REF_DIR, --INPUT_REGION, "
            "and --RUN_NAME. Download-only mode requires just --REF_DIR."
        ),
    )
    parser.add_argument("--INPUT_DIR", metavar="H5AD", help="Absolute path to the input .h5ad file")
    parser.add_argument("--OUTPUT_DIR", metavar="DIR", help="Absolute path to the results directory")
    parser.add_argument("--REF_DIR", metavar="DIR", help="Directory for downloaded reference data")
    parser.add_argument("--INPUT_REGION", metavar="REGION", help="Brain region of the input dataset")
    parser.add_argument("--RUN_NAME", metavar="NAME", help="Name of the run")
    parser.add_argument(
        "--Prefetch_flag", nargs="?", const=True, default=False, type=_prefetch_value,
        metavar="BOOL", help="Download only. Accepts a bare flag, 1/0, or true/false",
    )
    parser.add_argument("--already_downloaded", action="store_true", help="Use an existing reference download for classification")
    parser.add_argument("--impute", action="store_true", help="Run only the imputation module")
    parser.add_argument("--impute_ref", nargs="?", metavar="H5AD", help="Optional scRNA-seq reference path for imputation")
    parser.add_argument("--plot", action="store_true", help="Plot the returned AnnData after classification")
    parser.add_argument("--write_adata", action="store_true", help="Write the classified AnnData")
    parser.add_argument("--write_meta", action="store_true", help="Write classified cell metadata")
    parser.add_argument("--write_probs", action="store_true", help="Write per-cell class probabilities")
    parser.add_argument("--write_reference", action="store_true", default=True, help="Write the prepared reference (on by default)")
    # Preserve the existing switches. The supplied projection function takes neither value.
    parser.add_argument("--substrucutre_list", action="store_true", help="Reserved substructure-list switch")
    parser.add_argument("--label_annot", action="store_true", help="Reserved annotation-granularity switch")
    return parser


def require_inputs(parser, args, mode, *names):
    missing = ["--" + name for name in names if not getattr(args, name)]
    if missing:
        parser.error(f"{mode} requires: {', '.join(missing)}")


def run_cli(
    download_zhuang_abca, create_meta_and_adata, integration_projection,
    *, impute_fn=run_imputation, plot_fn=plot_projection, argv=None,
):
    """Select a workflow, validate its inputs, and call the supplied project functions."""
    parser = build_parser()
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        parser.print_help()
        return
    args = parser.parse_args(argv)

    if args.Prefetch_flag and args.impute:
        parser.error("choose either --Prefetch_flag or --impute")

    if args.Prefetch_flag:
        require_inputs(parser, args, "Reference download", "REF_DIR")
        download_zhuang_abca(output_dir=args.REF_DIR)
        print(f"Reference downloaded to {args.REF_DIR}")
        return

    if args.impute:
        impute_fn(args.INPUT_DIR, args.impute_ref, args.OUTPUT_DIR, args.RUN_NAME)
        return

    require_inputs(
        parser, args, "Classification",
        "INPUT_DIR", "OUTPUT_DIR", "REF_DIR", "INPUT_REGION", "RUN_NAME",
    )
    if not args.already_downloaded:
        download_zhuang_abca(output_dir=args.REF_DIR)

    adata_ref = create_meta_and_adata(args.INPUT_REGION, args.REF_DIR, args.write_reference)
    adata_sc = integration_projection(
        adata_ref, args.INPUT_DIR, args.OUTPUT_DIR, args.RUN_NAME,
        args.write_adata, args.write_meta, args.write_probs,
    )
    if args.plot:
        plot_fn(adata_sc, args.OUTPUT_DIR, args.RUN_NAME)
    print(f"Projection finished. Results directory: {args.OUTPUT_DIR}")




def main():
    run_cli(
        download_zhuang_abca,
        create_meta_and_adata,
        integration_projection,
    )


if __name__ == "__main__":
    main()
        
if __name__ == "__main__":
    main()
