import pandas as pd
import os
import sys
import gzip
import re
import logging
from typing import Optional

from infra.utils.errors import DataLoadError, fail

logger = logging.getLogger(__name__)


def _open(path: str):
    """
    Helper to open normal or gzip files.
    """
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    return open(path, 'rt')


def count_data_lines(input_file, skip_prefix="#"):
    """
    Count records in a text table, ignoring ``skip_prefix`` header lines.

    PLINK2 ``.pvar`` / ``.bim`` files carry several ``##`` metadata lines before
    the ``#CHROM`` header, so ``wc -l`` minus one overcounts by the number of
    header lines. This counts only the data rows in a single streaming pass.
    """
    n = 0
    with _open(str(input_file)) as handle:
        for line in handle:
            if not line.strip():
                continue
            if skip_prefix and line.startswith(skip_prefix):
                continue
            n += 1
    return n

class IndexedFastaReader:
    """Random access to a plain FASTA through a samtools ``.fai`` index.

    Only bases are read; headers are skipped by the index arithmetic. Coordinates
    are 1-based and inclusive, matching GFF and BED-converted positions.
    """

    def __init__(self, fasta_path, fai_path=None):
        self.fasta_path = str(fasta_path)
        index_path = str(fai_path) if fai_path else f"{self.fasta_path}.fai"
        if not os.path.isfile(index_path):
            fail(f"FASTA index not found: {index_path}", exc=FileNotFoundError)
        self.index = {}
        with open(index_path, "rt") as handle:
            for line in handle:
                name, length, offset, linebases, linewidth = line.rstrip("\n").split("\t")[:5]
                self.index[name] = (
                    int(length),
                    int(offset),
                    int(linebases),
                    int(linewidth),
                )
        self.handle = open(self.fasta_path, "rb")

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()

    def close(self):
        if self.handle is not None:
            self.handle.close()
            self.handle = None

    def chromosome_length(self, chrom):
        if chrom not in self.index:
            fail(f"FASTA has no sequence named {chrom}")
        return self.index[chrom][0]

    def chromosome_lengths(self):
        """Sequence name to length for every indexed sequence."""
        return {name: values[0] for name, values in self.index.items()}

    def fetch(self, chrom, start, end):
        """Upper-case sequence for 1-based ``start``..``end``, clipped to the sequence."""
        if chrom not in self.index:
            fail(f"FASTA has no sequence named {chrom}")
        length, offset, linebases, linewidth = self.index[chrom]
        first_base = max(1, int(start))
        last_base = min(int(end), length)
        if last_base < first_base:
            return b""
        first_offset = offset + (first_base - 1) // linebases * linewidth + (first_base - 1) % linebases
        last_offset = offset + (last_base - 1) // linebases * linewidth + (last_base - 1) % linebases
        self.handle.seek(first_offset)
        chunk = self.handle.read(last_offset - first_offset + 1)
        return chunk.replace(b"\n", b"").replace(b"\r", b"").upper()


def detect_delimiter(first_line: str) -> Optional[str]:
    """
    Detects delimiter (tab, comma) from string content.
    """
    if '\t' in first_line:
        return '\t'
    if ',' in first_line:
        return ','
    # Multiple spaces -> treat as whitespace
    if re.search(r"\s{2,}", first_line):
        return None  # pandas will handle delim=None for delim_whitespace
    return '\t'  # fallback

def load_df_generic(input_file, header='infer', col_names=None):
    """
    Reads a file into a DataFrame, auto-detecting delimiter (TSV/CSV/GZ).

    Raises:
        FileNotFoundError: when ``input_file`` does not exist.
        DataLoadError: when parsing fails.
    """
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)

    try:
        with _open(input_file) as f:
            first_line = f.readline()

        sep = detect_delimiter(first_line)

        if sep is None:
            return pd.read_csv(
                input_file,
                sep=r'\s+',
                header=header,
                names=col_names,
                compression='infer',
            )
        return pd.read_csv(
            input_file,
            sep=sep,
            header=header,
            names=col_names,
            compression='infer',
        )
    except (FileNotFoundError, DataLoadError):
        raise
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_df_from_excel(path, sheet_name=0, header=0):
    try:
        return pd.read_excel(path, sheet_name=sheet_name, header=header)
    except Exception as e:
        print(f"[Warning] Error reading {path} sheet {sheet_name}: {e}")
        return pd.DataFrame()


def save_df_to_tsv(df, output_file, float_format='%.4f', na_rep=''):
    """
    Saves a Pandas DataFrame to a TSV file.
    Automatically creates parent directories.

    Pass na_rep='NA' for files read by whitespace-splitting tools such as
    PLINK2, which collapse empty fields and then see a short row.
    """
    if df is None:
        fail(f"DataFrame is None; cannot save to {output_file}")

    try:
        parent_dir = os.path.dirname(output_file)
        if parent_dir and not os.path.exists(parent_dir):
            os.makedirs(parent_dir)

        df.to_csv(output_file, sep='\t', index=False, float_format=float_format, na_rep=na_rep)
        logger.info("Saved data to %s", output_file)
    except Exception as e:
        fail(f"Failed to save to {output_file}: {e}")


def save_sample_df_to_tsv(
    df, 
    output_file, 
    sample_col='Sample', 
    float_format='%.4f'
):
    """
    Saves a DataFrame to a TSV file with 'Sample' column guaranteed to be first.
    """
    if df is None or df.empty:
        print(f"[Warning] No data to save to {output_file}")
        return

    # Ensure sample_col is first if it exists
    if sample_col in df.columns:
        cols = [sample_col] + [c for c in df.columns if c != sample_col]
        df = df[cols]
    
    save_df_to_tsv(df, output_file, float_format)


def load_df_from_tsv(input_file):
    """Reads a TSV file into a DataFrame."""
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)
    try:
        return pd.read_csv(input_file, sep='\t')
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_df_from_tsv_no_header(input_file, col_names):
    """Reads a TSV file without header into a DataFrame."""
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)
    try:
        return pd.read_csv(input_file, sep='\t', header=None, names=col_names)
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_df_from_csv(input_file):
    """Reads a CSV file into a DataFrame."""
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)
    try:
        return pd.read_csv(input_file)
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_df_from_space_sep(input_file):
    """Reads a space-separated file into a DataFrame."""
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)
    try:
        return pd.read_csv(input_file, sep=r'\s+')
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_df_from_space_sep_no_header(input_file, col_names):
    """Reads a space-separated file without header into a DataFrame."""
    if not os.path.exists(input_file):
        fail(f"File not found: {input_file}", exc=FileNotFoundError)
    try:
        return pd.read_csv(input_file, sep=r'\s+', header=None, names=col_names)
    except Exception as e:
        fail(f"Failed to read {input_file}: {e}")


def load_adata_from_plink_raw(raw_file):
    """
    Loads PLINK .raw file into an AnnData object.
    """
    df = pd.read_csv(raw_file, sep='\s+')
    
    # Extract sample info (ID, FID, etc.) and genotype data
    try:
        import scanpy as sc
    except ImportError:
        sys.stderr.write("Error: ScanPy is not installed.\n")
        return None

    genotypes = df.iloc[:, 6:].values  # Assuming first 6 columns are sample info
    adata = sc.AnnData(X=genotypes.astype(float))
    adata.obs_names = df['IID'].astype(str)  # Use IID as index
    
    return adata
    
    

def save_thresholds(stats_dict, output_file):
    """
    Saves thresholds/stats to a TSV file.
    Format:
    Header1\tHeader2...
    Value1\tValue2...
    """
    try:
        # Create DataFrame for easy TSV writing
        df = pd.DataFrame([stats_dict])
        df.to_csv(output_file, sep='\t', index=False)
        print(f"Thresholds saved to {output_file}")
    except Exception as e:
        print(f"[Error] Failed to save thresholds: {e}")
        
def load_thresholds(input_file):
    """
    Loads thresholds/stats from a TSV file into a dictionary.
    """
    try:
        df = pd.read_csv(input_file, sep='\t')
        if df.empty:
            print(f"[Warning] No data found in {input_file}")
            return {}
        # Convert first row to dictionary
        stats_dict = df.iloc[0].to_dict()
        return stats_dict
    except Exception as e:
        print(f"[Error] Failed to load thresholds: {e}")
        return {}


def verify_file_integrity(
    target_file=None, 
    reference_file=None, 
    output_pass_file=None
):
    """
    Verifies file integrity against a reference (CSV or MD5/TXT).
    
    Args:
        target_file (str): Path to file containing calculated MD5s (format: 'hash filename').
        reference_file (str): Path to reference file. 
                              If .csv, parsing assumes specific columns.
                              If .md5/.txt, assumes 'hash filename' structure.
        output_pass_file (str): Optional path to write passed sample pairs.
    """
    print(f"[Info] Verifying {target_file} against {reference_file}")
    
    # 1. Load Reference Map
    ref_map = {}   # filename -> md5
    info_map = {}  # filename -> extra_info (e.g. sample title)

    try:
        if reference_file.endswith('.csv'):
            ref_df = pd.read_csv(reference_file)
            # Map based on columns 'Read filename 1/2' and 'Read file1/2 MD5'
            for idx, row in ref_df.iterrows():
                # Process File 1
                f1 = str(row.get('Read filename 1', '')).split()[0]
                if f1:
                    ref_map[f1] = str(row.get('Read file1 MD5', '')).strip()
                    info_map[f1] = row.get('Run title', 'Unknown')
                
                # Process File 2
                f2 = str(row.get('Read filename 2', '')).split()[0]
                if f2:
                    ref_map[f2] = str(row.get('Read file2 MD5', '')).strip()
                    info_map[f2] = row.get('Run title', 'Unknown')
        else:
            # Standard MD5 file
            ref_df = pd.read_csv(reference_file, sep=r'\s+', header=None, names=['md5', 'file'])
            ref_df['short'] = ref_df['file'].apply(os.path.basename)
            ref_map = dict(zip(ref_df['short'], ref_df['md5']))
            
    except Exception as e:
        print(f"[Error] Failed to load reference: {e}")
        return

    # 2. Load Target File
    try:
        target_df = pd.read_csv(target_file, sep=r'\s+', header=None, names=['md5', 'file'])
        target_df['filename'] = target_df['file'].apply(os.path.basename)
    except Exception as e:
        print(f"[Error] Failed to load target file: {e}")
        return

    # 3. Validation Logic
    passed_indices = set()
    
    for idx, row in target_df.iterrows():
        fname = row['filename']
        computed_md5 = str(row['md5']).strip()
        
        expected = ref_map.get(fname)
        if expected:
            if computed_md5 == expected:
                passed_indices.add(idx)
            else:
                print(f"[Fail] {fname} | Expected: {expected} | Got: {computed_md5}")
        else:
            print(f"[Warning] {fname} not found in reference.")

    # 4. Reporting & Output
    pass_rate = (len(passed_indices) / len(target_df)) * 100 if len(target_df) > 0 else 0
    print(f"Pass Rate: {pass_rate:.2f}% ({len(passed_indices)}/{len(target_df)})")

    if output_pass_file:
        try:
            with open(output_pass_file, 'w') as f:
                # Write pairs only if both f1 (i) and f2 (i+1) passed
                # Assumes strict ordering in target file
                written_count = 0
                for i in range(0, len(target_df) - 1, 2):
                    if i in passed_indices and (i+1) in passed_indices:
                        f1_name = target_df.iloc[i]['filename']
                        sample_id = f1_name.split('_')[0]
                        run_title = info_map.get(f1_name, "Unknown")
                        f.write(f"{sample_id}\t{run_title}\n")
                        written_count += 1
            print(f"[Info] Written {written_count} passed pairs to {output_pass_file}")
        except Exception as e:
            print(f"[Error] Failed to write output file: {e}")


if __name__ == '__main__':
    verify_file_integrity()

