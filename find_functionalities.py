# Find functionalities of genes only found in sequence alignment with incomplete genome

"""
Parameters: get_read_length: pos -> starting position of the read
                             cigar -> cigar string of the read
                             
            find_functionalities: feature_table -> feature table of the given assembly
                                  reads -> SAM files produced from the sequence alignments against
                                           the given assembly
                                  scaffold_reads -> text file that contains the reads' codes
                                                    found only in sequence alignments against the
                                                    given assembly

Firstly, there is a function that calculates the end position of
a read on the reference.

Then, this code extracts information of genes from the feature table
of the given assembly.
Next, a dictionary is created to store this information in the format:
{scaffold: {locus_tag: [start_position, end_position, strand]}}.

After that, the codes of the reads found only in the alignments with the
given assembly are extracted and stored in a list.

Subsequently, information about the alignment reads are extracted and stored
in the format: {alignment_codes: [sam_flag, scaf, starting_pos, end_pos]}.

Finally, the code finds which alignment codes are in the SAM files produced from
sequence alignments previously, it finds in which scaffold are these reads and finds
what are the locus tags of the genes that have overlap with these reads and are only
in the corresponding scaffold.
"""

import re

# Calculating the end position
def get_read_end(pos, cigar):
    ref_length = 0
    if cigar == "*":
      return "-"
    else:
      for length, operation in re.findall(r'(\d+)([MIDNSHP=X])', cigar):
          length = int(length)
          if operation in ['M', 'D', 'N', '=', 'X']:
              ref_length += length
    return pos + ref_length - 1

# Processing feature table
def find_functionalities(feature_table, reads, scaffold_reads, n):
  table = open(feature_table, 'r')

  features_dict = {}

  for i in table:
    if i.startswith('#'):
      pass
    else:
      if i.startswith('gene'):
        line = i.strip().split('\t')
        scaffold = line[6]
        start_position = int(line[7])
        end_position = int(line[8])
        strand = line[9]
        locus_tag = line[16]
# Create dictionary for feature table info
        if scaffold not in features_dict:
          features_dict[scaffold] = {}
        if locus_tag in features_dict[scaffold]:
          print(f"Duplicate locus tag: {locus_tag} on scaffold {scaffold}")
        features_dict[scaffold][locus_tag] = [start_position, end_position, strand]

  table.close()

# Import alignment codes from only_scaf files
  reads_only_scaf = open(scaffold_reads, 'r')
  codes = [c.strip() for c in reads_only_scaf]

# Processing sequence alignment files to extract sequences and codes of reads
  alignment_files = open(reads, 'r')

  alignment_dict = {}

  for l in alignment_files:
    if l.startswith('@'):
      continue
    else:
      align = l.strip().split('\t')
      alignment_codes = align[0]
      sam_flag = int(align[1])
      scaf = align[2]
      starting_pos = int(align[3])
      sequence = align[9]
      cigar_str = align[5]
      end_pos = get_read_end(starting_pos, cigar_str)
# Create dictionary for alignments info
      if alignment_codes not in alignment_dict:
          alignment_dict[alignment_codes] = {}
      alignment_dict[alignment_codes] = [sam_flag, scaf, starting_pos, end_pos]

  alignment_files.close()
  reads_only_scaf.close()

  result = open(f"functionalities_{n}.txt", "w")
  result.write("Read name\tSAM Flag\tScaffold\tStarting position\tEnding position\tStrand\tLocus tag\n")

  for code in codes:
    if code in alignment_dict:
      sam_flag, scaf, starting_pos, end_pos = alignment_dict[code]
      if scaf != '*':
        if scaf in features_dict:
          for locus_tag, gene_info in features_dict[scaf].items():
            start_position, end_position, strand = gene_info
            if end_pos != "-":
              if starting_pos <= end_position and end_pos >= start_position:
                if strand == "+":
                  result.write(f"{code}\t{sam_flag}\t{scaf}\t{starting_pos}\t{end_pos}\t{strand}\t{locus_tag}\n")
                elif strand == "-":
                  result.write(f"{code}\t{sam_flag}\t{scaf}\t{end_pos}\t{starting_pos}\t{strand}\t{locus_tag}\n")

  result.close()

for n in range(26, 44):
  #alignment_files = f'/mnt/Data/Lora_Vnat_SAM/Vnat_scaffolds/SRR159024{n}_scaf.sam'
  #only_scaf = f'/home/loragancheva/reads_comparison/scaffolds_not_in_ref_{n}.txt'
  alignment_files = f'/mnt/Data/Lora_Vnat_SAM/Vnat_ref/SRR159024{n}_ref.sam'
  only_ref = f'/home/loragancheva/reads_comparison/ref_not_in_scaffolds_{n}.txt'

  #find_functionalities('GCF_000417905.1_ASM41790v1_feature_table.txt', alignment_files, only_scaf, n) for only_scaf
  find_functionalities('GCF_001456255.1_ASM145625v1_feature_table.txt', alignment_files, only_ref, n) # for only_ref