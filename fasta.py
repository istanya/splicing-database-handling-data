import pybedtools
import os
import pysam
from pyfaidx import Fasta

def get_target_fasta_folder():
    return 'fasta'

def cut_fasta_by_region_and_indexing(config):
    fasta_file = Fasta(config['fasta']['path_to_fna'])
    filename, extension = os.path.splitext(os.path.basename(fasta_file.filename))

    for record in fasta_file.records:
        fasta_file_path = f'{config['path_to_result_folder']}/{get_target_fasta_folder()}/{filename}_{record}.fasta'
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