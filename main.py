import gtf as gtf_lib
import bam
import fasta
import config



def lower_gene_id(gene_id):
    return gene_id.lower()

if __name__ == "__main__":
    config = config.get_config()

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