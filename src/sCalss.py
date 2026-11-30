from downloader import download_zhuang_abca
from reference_subsetting import create_meta_and_adata
from integration_projection_metrics import integration_projection
#files = download_zhuang_abca(output_dir="data")

#adata_ref = create_meta_and_adata(RoI, IF_WRITE)

import argparse
import sys


def run_classifier(reference_path, query_path, label_key, max_epochs, plot):
    # Replace these prints with your classifier code.
    print(f"Reference: {reference_path}")
    print(f"Query: {query_path}")
    print(f"Label column: {label_key}")
    print(f"Maximum training epochs: {max_epochs}")
    print(f"Plot results: {plot}")


def main():
    parser = argparse.ArgumentParser(description="Run the spatial classifier.")
    parser.add_argument("--INPUT_DIR", type=str, required=True, help="Absolute path to input dataset .h5ad file")
    parser.add_argument("--OUTPUT_DIR", type=str, required=True, help="Absolute path to output directory for results")
    parser.add_argument("--REF_DIR", type=str, required=True, help="Absolute path to reference dataset (or where to store it, if not downloaded)")
    parser.add_argument("--INPUT_REGION", type=str, required=True, help="Brain region of origin for input scRNA-seq dataset")
    parser.add_argument("--RUN_NAME", type=str, required=True,help="Name of your run")
    parser.add_argument("--Prefetch_flag", type=int, default=False, help="True if you only need to download reference")
    parser.add_argument("--write_adata", type = str, default = 'No name', action="store_true", help="True if you need to write out classified adata object")
    parser.add_argument("--write_meta", action="store_true", help="True of you need to write out classified metadata")
    parser.add_argument("--write_probs", action="store_true", default=False, help="True of you need to write out classification probabilities for each cell")
    parser.add_argument("--write_reference", action="store_true", default=True, help="True of you need to write out classification probabilities for each cell")
    parser.add_argument("--already_downloaded", action="store_true", default=False, help="True of you have already downloaded the reference")
    parser.add_argument("--substrucutre_list", action="store_true", help="Manually cureated list of surrounding substructures, if needed")
    parser.add_argument("--impute", action="store_true", default=False, help="Wheter to run impute module")
    parser.add_argument("--impute_ref", action="store_true", help="scRNA-seq reference for an impute module")
    parser.add_argument("--label_annot", action="store_true", help="What specific granularity of annotation to use")
    parser.add_argument("--plot", action="store_true", default=False, help="Whether you want to save plots for results")
    if len(sys.argv) == 1:  # Only the script name was supplied
        parser.print_help()
        return

    args = parser.parse_args()
    
    if args.Prefetch_flag == True:
        files = download_zhuang_abca(output_dir=args.REF_DIR)
        print(f"Downloading is finished at {args.REF_DIR}")
        sys.exit(0)
    elif args.already_downloaded == True:
        adata_ref = create_meta_and_adata(args.INPUT_REGION, args.REF_DIR, args.write_reference)
        adata_sc = integration_projection(adata_ref, args.INPUT_DIR, args.OUTPUT_DIR, args.RUN_NAME, 
                                          args.write_adata. args.write_meta, args.write_probs)
        print(f"Projection with previously existing reference is finished, results are at {args.OUTPUT_DIR}")
        sys.exit(0)
        
    elif args.already_downloaded == False:
        files = download_zhuang_abca(output_dir=args.REF_DIR)
        adata_ref = create_meta_and_adata(args.INPUT_REGION, args.REF_DIR, args.write_reference)
        adata_sc = integration_projection(adata_ref, args.INPUT_DIR, args.OUTPUT_DIR, args.RUN_NAME, 
                                          args.write_adata. args.write_meta, args.write_probs)
        
        print(f"Projection is finished, results are at {args.OUTPUT_DIR}")
        sys.exit(0)
        
if __name__ == "__main__":
    main()
