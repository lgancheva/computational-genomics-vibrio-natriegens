#id mapping

"""
This program makes id mapping between two assemblies of the
bacterium Vibrio natriegens ATCC 14048.

Function 1: Sequences extraction
            Parameters: fasta -> FASTA file with DNA sequences
It firstly extracts the sequences and saves them in dictionaries
(keys: locus tags, values: DNA sequences).

Function 2: Connect dicts
            Parameters: ref -> dictionary for the reference assembly,
                               created from the first function
                        other -> dictionary for the other assembly,
                                 created from the first function
This function identifies genes with identical DNA sequences in both assemblies,
maps their locus tags, and writes the results to a tab-separated output file.

This procedure is applied to both CDS (coding sequences) and RNA-coding
sequences.

Final products are a dictionary that contains all locus tags that connect with a
locus tag from the other assembly and a file that has data from the dictionary
in a tab-separated manner.

Function 3: Reference tags conversion
            Parameters: uniq_tags -> text file that contains one locus tag per row
                        startcode -> starting symbols of the locus tag names
                                     (should match the locus tags in the text file)
                        return_file -> name of the text file that will be returned
This function takes text file with locus tags (one per row) and matches them to
the final dictionary from Function 2, in order to take the locus tags that
correspond to the reference assembly.
Finally, it writes the reference locus tags in a new text file (one per row).

Function 4: Conversion of reference tags to old version
            Parameters: feature_table -> feature table of the reference genome
This function takes the feature table of the reference assembly and creates a
dictionary that has keys the current locus tags and values the old version of
the corresponding locus tag. If a locus tag doesn't have an old version,
a message is printed in the terminal.

Function 5: Save old locus tags for KEGG Enrichment Analysis
            Parameters: newolddict -> dictionary from Function 4
                        uniques -> list that contain the converted locus tags from
                                   Function 3
                        result_file -> name of text file that will be returned
This function takes text file with the unique locus tags intended for KEGG
Enrichment Analysis and the dictionary that connects the new and old versions of
the locus tags. It creates a new text file that contains the old version of the
locus tags from the imported ones.

Function 6: Conversion of text file with locus tags to a list
            Parameters: filename -> text file that contains the reference locus tags
This function appends the locus tags from a text file into a list, in order to be
used in Function 5.
"""

def sequences_extraction(fasta):
  dictionary = {}
  seq = ""
  locus_tag = None
  for line in fasta:
    lines = line.rstrip("\n")
    if lines.startswith(">"):
      if locus_tag:
        dictionary[locus_tag] = seq
        seq = ""
      split1 = lines.split("[locus_tag=")
      first = split1[1]
      split2 = first.split("]")
      locus_tag = split2[0]
    else:
      seq += lines
  dictionary[locus_tag] = seq
  return dictionary

ref_cds = open('cds_from_genomic_reference.fna', 'r')
other_cds = open('cds_from_genomic_other.fna', 'r')

dict_ref_cds = sequences_extraction(ref_cds)
dict_other_cds = sequences_extraction(other_cds)
print(len(dict_ref_cds))
print(len(dict_other_cds))

ref_rna = open("GCF_001456255.1_ASM145625v1_rna_from_genomic.fna", 'r')
other_rna = open("GCF_000417905.1_ASM41790v1_rna_from_genomic.fna", 'r')

dict_ref_rna = sequences_extraction(ref_rna)
dict_other_rna = sequences_extraction(other_rna)
print(len(dict_ref_rna))
print(len(dict_other_rna))

new_file = open("idmapping.txt", "w")
new_file.write("GSE184146 id\tReference id\n")

idmapping_dict = {}

# Connecting dictionaries of the two assemblies (if sequences are the same, write locus tags in same row of the file)
def connect_dicts(ref, other):
  for locus_tag_reference, seq_reference in ref.items():
    for locus_tag_other, seq_other in other.items():
      if seq_reference == seq_other:
        new_file.write(f'{locus_tag_other}\t{locus_tag_reference}\n')
        idmapping_dict[locus_tag_other] = locus_tag_reference
  return idmapping_dict

idmap_cds = connect_dicts(dict_ref_cds, dict_other_cds)
print(len(idmap_cds))
final_idmap = connect_dicts(dict_ref_rna, dict_other_rna)
print(final_idmap)  # The final mapping with all sequences is generated here
print(len(final_idmap))

ref_cds.close()
other_cds.close()
ref_rna.close()
other_rna.close()
new_file.close()

reference_tags_list_incomplete = []
# Connect 'incomplete' locus tags to reference ones
def ref_tags_incomplete(uniq_tags, startcode):
  with open(uniq_tags, "r") as incomplete_tags:
    for i in incomplete_tags:
      tag = i.strip()
      if not tag.startswith(startcode):
        continue
      value = final_idmap.get(tag)
      if value:
        reference_tags_list_incomplete.append(value)
        print(f"{tag} is {value}")
      else:
        print(f"{tag} not mapped!")

  return reference_tags_list_incomplete

#onlyscaf = ref_tags_incomplete('uniq_locus_tags_onlyscaf.txt', 'M272_RS')

# Connect new and old locus tags from reference genome
def new_old(feature_table):
  with open(feature_table, 'r') as features:
    new_old_dict = {}
    for i in features:
      if i.startswith('#'):
        pass
      else:
        if i.startswith('gene'):
          line = i.strip().split('\t')
          if len(line) <= 19:
            #print(f"Not enough indexes: {line}")
            continue
          new = line[16]
          attributes = line[19]
          old_locus = None
          for attr in attributes.split(';'):
            if attr.startswith('old_locus_tag='):
              old_locus = attr.split('=')[1]
              break
          if old_locus:
            if new not in new_old_dict:
              new_old_dict[new] = old_locus
            else:
              print(f"Duplicate locus tag: {new}")
          else:
            new_old_dict[new] = None

  return new_old_dict

#newold_dict = new_old('GCF_001456255.1_ASM145625v1_feature_table.txt')


# Save a file with old locus tags for KEGG Enrichment Analysis
def kegg_genes(newolddict, uniques, result_file):
    with open(result_file, 'w') as resultfile:
      for i in uniques:
        tag = i.strip()
        if tag in newolddict:
          value = newolddict[tag]
          if value:
            resultfile.write(f'{value}\n')
          else:
            print(f"No old locus tag for: {tag}")
        else:
          print(f"{tag} not found in new-old dictionary")

#kegg_onlyscaf = kegg_genes(newold_dict, onlyscaf, "reference_locustags_only_scaf.txt")

reference_tags_list_ref = []
# If unique genes are already the reference new
def file_to_list(filename):
  with open(filename, 'r') as inputfile:
    for i in inputfile:
      reference_tags_list_ref.append(i.strip())
  return reference_tags_list_ref

#onlyref = file_to_list("uniq_locustags_onlyref.txt")
#kegg_onlyref = kegg_genes(newold_dict, onlyref, "reference_locustags_only_ref.txt")