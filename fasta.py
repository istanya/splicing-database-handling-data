import pybedtools
import pysam
from pyfaidx import Fasta


def cut_fasta_by_region():
    fasta_file = Fasta(path_to_fna)

    for record in fasta_file.records:
        fasta_file_path = f'{folder_to_fasta}/GCF_000001735.4_TAIR10.1_genomic_{record}.fasta'
        sequence = fasta_file[record][:]

        with open(fasta_file_path, 'w') as out_fh:
            out_fh.write(f">{record}\n")
            out_fh.write(sequence.seq + "\n")

        index_fasta(fasta_file_path)

def index_fasta(fasta_file):
    """
    Index a FASTA file using pysam, which creates an .fai file.
    """
    try:
        # Index the fasta file, which will create a .fai file
        pysam.faidx(fasta_file)
        print(f"Index file created for {fasta_file}")

    except Exception as e:
        raise Exception(f'index_fasta({fasta_file})')