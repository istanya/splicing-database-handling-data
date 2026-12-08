
import pandas as pd
import re

from pandas.core.interchange.dataframe_protocol import DataFrame

offset = 1

def get_target_gtf_folder():
    return 'gtf'

def lower_gene_id(gene_id):
    return gene_id.lower()

class GTF:
    def __init__(self, config):
        self.path_to_gtf = config['gtf']['path_to_gtf']
        self.path_to_gene_names = config['gtf']['path_to_gene_names']
        self.path_to_result_folder = config['path_to_result_folder']

        # Read the GTF file as a tab-separated file, ignoring the comments (lines starting with #)
        self.gtf_df = pd.read_csv(self.path_to_gtf, sep='\t', comment='#', header=None)

        # The standard GTF columns
        self.gtf_df.columns = ['seq_name', 'source', 'feature', 'gene_start', 'gene_end', 'score', 'strand', 'frame',
                       'attribute']

        self.gtf_gene = None

    def build_gtf_gene(self):
        gtf_gene = self._gtf_to_gtf_gene()
        gtf_gene = self._enrich_gtf_gene_with_names(gtf_gene)
        self.gtf_gene = gtf_gene


    def _gtf_to_gtf_gene(self):
        gtf = self.gtf_df.copy(True)
        gtf_gene = gtf.query('feature == "gene"')
        gtf_gene = gtf_gene.sort_values(['seq_name', 'gene_start'], ignore_index=True)

        gtf_gene.loc[:, 'gene_id'] = gtf_gene['attribute'].apply(extract_gene_id)

        add_file_cutting_columns(gtf_gene)
        gtf_gene = concatenate_double(gtf_gene)
        # gtf_gene.to_csv('v4_annotation2.csv')
        gtf_gene.loc[:, 'key'] = gtf_gene['gene_id']
        return gtf_gene

    def _enrich_gtf_gene_with_names(self, gtf: pd.DataFrame):
        gene_names_pd = pd.read_csv(self.path_to_gene_names, sep='\t', comment='#', header=None)
        gene_names_pd.columns = ['gene_name', 'extend_gene_name']
        gene_names_pd = gene_names_pd.set_index('gene_name')
        gene_names = gene_names_pd.to_dict()['extend_gene_name']

        def rename_gene_id(gene_id):
            return gene_names.get(gene_id, '')

        gtf_new = gtf.copy(True)

        gtf_new.loc[:, 'key'] = gtf_new['key'].apply(rename_gene_id)
        gtf_new = gtf_new[gtf_new['key'] != '']

        result =  pd.concat([gtf, gtf_new])
        result.loc[:, 'key'] = result['key'].apply(lower_gene_id)
        return result

    def gtf_gene_to_json(self):
        gtf_json = self.gtf_gene[['key', 'gene_id', 'gene_start', 'gene_end', 'seq_name', 'file_start', 'file_end']]
        gtf_json = gtf_json.set_index('key')

        # tmp
        non_unique_indices = set(gtf_json.index[gtf_json.index.duplicated()])
        gtf_json = gtf_json.reset_index()
        gtf_json = gtf_json[gtf_json['key'] != '']
        gtf_json = gtf_json[~gtf_json['key'].isin(non_unique_indices)]
        gtf_json = gtf_json.set_index('key')

        file_name = f"{self.path_to_result_folder}/gene.json"
        gtf_json.to_json(file_name, orient='index')

    def gtf_gene_to_seq(self):
        seq = self.gtf_gene[['seq_name', 'file_start', 'file_end']].drop_duplicates()
        seq = seq.reset_index(drop=True)
        return seq

    def extract_gtf_by_region(self, seq_name, file_start, file_end):
        """
        Extract a specific region from a GTF file using pandas.

        :param gtf_file: Path to the input GTF file.
        :param output_file: Path to the output GTF file.
        :param region: The region to extract in the format 'chrom:start-end' (e.g., 'chr1:1000-2000').
        """

        # Filter the DataFrame to only include rows within the specified region
        filtered_gtf = self.gtf_df[(self.gtf_df['gene_start'] <= file_end) & (self.gtf_df['gene_end'] >= file_start)]

        output_file = f'{self.path_to_result_folder}/{get_target_gtf_folder()}/v5_annotation_{seq_name}_{file_start}_{file_end}.gtf'
        # Write the filtered results to the output file
        filtered_gtf.to_csv(output_file, sep='\t', index=False, header=False)

def extract_gene_id(attribute):  # last four characters
    pattern = r"""gene_id "([\w'`()\-]+)(\.(\w+))?"; transcript_id "";"""
    match = re.search(pattern, attribute)

    if match:
        gene_id = match.groups()[0]
        return gene_id
    else:
        raise Exception(f'extract_gene_id({attribute})')


def add_file_boundaries(gtf: pd.DataFrame, gene_idx: int, start_idx: int, end_idx: int):
    start_boundary = gtf.loc[start_idx, 'gene_start']
    finish_boundary = gtf.loc[end_idx, 'gene_end']

    gtf.loc[gene_idx, 'file_start'] = str(start_boundary)
    gtf.loc[gene_idx, 'file_end'] = str(finish_boundary)

def add_file_cutting_columns(gtf: pd.DataFrame):
    gene_idx = 0
    if gtf.loc[gene_idx, 'seq_name'] != gtf.loc[gene_idx + 1, 'seq_name']:
        add_file_boundaries(gtf, gene_idx, gene_idx, gene_idx)
    else:
        add_file_boundaries(gtf, gene_idx, gene_idx, gene_idx + 1)


    for gene_idx in range(1, len(gtf)-1):
        if gene_idx==17159:
            print("")

        if gtf.loc[gene_idx - 1, 'seq_name'] != gtf.loc[gene_idx, 'seq_name'] and gtf.loc[gene_idx, 'seq_name'] != gtf.loc[gene_idx+1, 'seq_name']:
            add_file_boundaries(gtf, gene_idx, gene_idx, gene_idx)
        elif gtf.loc[gene_idx-1, 'seq_name'] != gtf.loc[gene_idx, 'seq_name']:
            add_file_boundaries(gtf, gene_idx, gene_idx, gene_idx+1)
        elif gtf.loc[gene_idx, 'seq_name'] != gtf.loc[gene_idx+1, 'seq_name']:
            add_file_boundaries(gtf, gene_idx, gene_idx-1, gene_idx)
        else:
            add_file_boundaries(gtf, gene_idx, gene_idx-1, gene_idx+1)

        gene_idx += 1

    gene_idx = len(gtf)-1
    if gtf.loc[gene_idx-1, 'seq_name'] != gtf.loc[gene_idx, 'seq_name']:
        add_file_boundaries(gtf, gene_idx, gene_idx, gene_idx)
    else:
        add_file_boundaries(gtf, gene_idx, gene_idx-1, gene_idx)
    gene_idx += 1

def concatenate_double(gtf: pd.DataFrame):
    gtf_new = gtf
    for i in range(1,len(gtf)-1):
        if gtf['gene_id'][i-1]==gtf['gene_id'][i]:
            gtf_new=gtf_new.drop(i)
    return gtf_new