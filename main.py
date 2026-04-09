import gtf
import bam
import fasta
import config



def lower_gene_id(gene_id):
    return gene_id.lower()

if __name__ == "__main__":
    config = config.get_config()
    #fasta.cut_fasta_by_region()
    gtf_pd = gtf.gtf_to_pd()
    gtf_gene = gtf.handling_gtf(gtf_pd.copy(True))
    gtf_gene = gtf.extend_gtf_by_names(gtf_gene)
    gtf_gene.loc[:, 'key'] = gtf_gene['key'].apply(lower_gene_id)

    gtf.to_json(gtf_gene)

    seq = gtf_gene[['seq_name', 'file_start', 'file_end']].drop_duplicates()
    seq = seq.reset_index(drop=True)
    seq_len = len(seq)
    print(f"seq_len ============= '{seq_len}'")

    for idx in range(5150,seq_len-1):
        seq_name = seq.loc[idx, 'seq_name']
        file_start = seq.loc[idx, 'file_start']
        file_end = seq.loc[idx, 'file_end']

        bam.extract_bam_by_region(seq_name, file_start, file_end)
        gtf.extract_gtf_by_region(gtf_pd, seq_name, int(file_start), int(file_end))
        print(idx)