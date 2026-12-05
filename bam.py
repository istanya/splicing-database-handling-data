import pysam
import logging

logger = logging.getLogger(__name__)


def get_target_bam_folder():
    return 'bam'

def extract_bam_by_region(config, seqname, file_start, file_end):
    """
    Cuts a BAM file by a specific region and writes to a new BAM file.
    """
    path_to_result_folder = config['path_to_result_folder']
    output_bam_file_prefix = config['bam']['output_bam_file_prefix']
    path_to_bam = config['bam']['path_to_bam']

    region = f"{seqname}:{file_start}-{file_end}"
    output_bam = f"{path_to_result_folder}/{get_target_bam_folder()}/{output_bam_file_prefix}_{seqname}_{file_start}_{file_end}.sorted.bam"
    # Open the input BAM file
    logger.debug(f"Extracting region {region} -> {output_bam}")
    try:
        with pysam.AlignmentFile(path_to_bam, "rb") as bam_file:
            # Open the output BAM file for writing
            with pysam.AlignmentFile(output_bam, "wb", header=bam_file.header) as output_file:
                # Iterate over the reads in the specified region
                for read in bam_file.fetch(region=region):
                    # Write the read to the output file
                    output_file.write(read)

        index_bam(output_bam)

    except Exception as e:
        logger.error(f"Failed to extract BAM region {region}: {e}")
        raise


def index_bam(bam_file):
    """
    Index a BAM file using pysam.

    :param bam_file: Path to the BAM file that needs to be indexed.
    """
    # Use pysam to index the BAM file
    try:
        pysam.index("-c", bam_file)
        logger.info(f"BAM file indexed: {bam_file}")
    except Exception as e:
        logger.error(f"Failed to index BAM file '{bam_file}': {e}")
        raise