import os
import pandas as pd
import argparse

# Parse arguments
parser = argparse.ArgumentParser(description="Convert counts files to Seurat or Scanpy input format.")
parser.add_argument("counts_dir", type=str, help="Directory containing counts files.")
parser.add_argument("output_dir", type=str, help="Output directory.")
args = parser.parse_args()

# Get list of counts files
counts_files = [os.path.join(args.counts_dir, f) for f in os.listdir(args.counts_dir) if f.endswith(".counts")]

# Read first counts file to get feature names
feature_names = pd.read_csv(counts_files[0], sep="\t", usecols=[0], header=None, names=["feature_name"])

# Initialize dataframe for matrix
matrix = pd.DataFrame(columns=[os.path.basename(f).replace(".counts", "") for f in counts_files], index=feature_names["feature_name"])

# Loop through counts files and populate matrix dataframe
for f in counts_files:
    sample_counts = pd.read_csv(f, sep="\t", usecols=[1], header=None, names=[os.path.basename(f).replace(".counts", "")])
    matrix[os.path.basename(f).replace(".counts", "")] = list(sample_counts.iloc[:,0])

# Save matrix dataframe as TSV
matrix.to_csv(os.path.join(args.output_dir, "merged_counts.tsv"), sep="\t", index_label="feature_name")

# Save feature names as TSV
feature_names.to_csv(os.path.join(args.output_dir, "features.tsv"), sep="\t", index=False, header=False)

# Save sample names as TSV
sample_names = pd.DataFrame(columns=["sample_name"])
sample_names["sample_name"] = [os.path.basename(f).replace(".counts", "") for f in counts_files]
sample_names.to_csv(os.path.join(args.output_dir, "barcodes.tsv"), sep="\t", index=False)


matrix.to_csv(os.path.join(args.output_dir, "matrix.tsv"), sep="\t",index_label="feature_name")

matrix.columns = [''] * len(matrix.columns)
matrix.index = [''] * len(matrix.index)

from scipy.io import mmwrite
from scipy.sparse import coo_matrix

# Convert the DataFrame to a sparse matrix
sparse_matrix = coo_matrix(matrix.values)

# Write the sparse matrix to an MTX file
mtx_file = os.path.join(args.output_dir, "matrix.mtx")
mmwrite(mtx_file, sparse_matrix)


