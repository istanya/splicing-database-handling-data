import gtf as gtf_lib
import bam
import fasta
import config
import os



def lower_gene_id(gene_id):
    return gene_id.lower()

def create_folders(config):
    path_to_result_folder =  config['path_to_result_folder']

    fasta_path = f"{path_to_result_folder}/{fasta.get_target_fasta_folder()}"
    if not os.path.exists(fasta_path):
        os.makedirs(fasta_path)

    gtf_path = f"{path_to_result_folder}/{gtf_lib.get_target_gtf_folder()}"
    if not os.path.exists(gtf_path):
        os.makedirs(gtf_path)

    bam_path = f"{path_to_result_folder}/{bam.get_target_bam_folder()}"
    if not os.path.exists(bam_path):
        os.makedirs(bam_path)



if __name__ == "__main__":
    config = config.get_config()

    create_folders(config)

    # FASTA 
    fasta.cut_fasta_by_region_and_indexing(config)

    # GTF
    gtf = gtf_lib.GTF(config)
    gtf.build_gtf_gene()
    gtf.gtf_gene_to_json()

    seq = gtf.gtf_gene_to_seq()
    seq_len = len(seq)
    print(f"seq_len ============= '{seq_len}'")

    for idx in range(config['start_index'],seq_len-1):
        seq_name = seq.loc[idx, 'seq_name']
        file_start = seq.loc[idx, 'file_start']
        file_end = seq.loc[idx, 'file_end']

        bam.extract_bam_by_region(config, seq_name, file_start, file_end)
        gtf.extract_gtf_by_region(seq_name, int(file_start), int(file_end))
        print(f"---------- gene(id: {idx}) was handled")