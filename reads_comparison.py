# Finding common genes/only in ref/only in scaffolds (with sets)

"""
Parameters: ref -> Text file with reads' codes from sequence alignment against reference assembly
            scaffolds -> Text file with reads' codes from sequence alignment against an incomplete assembly
            i -> number in the file name that shows the last two numbers of the SRA Run code
            
The program takes as input text files with reads' codes and separates them in text files, based on their
presence in the inputs.

It creates a text file with the reads' codes that were aligned against both assemblies (scaffolds_in_ref.txt),
only against the incomplete assembly (scaffolds_not_in_ref.txt) or only against the reference assembly
(ref_not_in_scaffolds.txt).
"""

def compare_genes(ref, scaffolds, i):
    ref_file = open(ref, "r")
    scaffolds_file = open(scaffolds, "r")

    data_ref = [line.rstrip() for line in ref_file]
    data_scaffolds = [line.rstrip() for line in scaffolds_file]

    scaffolds_in_ref = open(f"scaffolds_in_ref_{i}.txt", "w") # common
    scaffolds_not_in_ref = open(f"scaffolds_not_in_ref_{i}.txt", "w") # only in scaffolds
    ref_not_in_scaffolds = open(f"ref_not_in_scaffolds_{i}.txt", "w") # only in ref

    # save genes from files in sets (easier processing later)
    data_ref_set = set(data_ref)
    data_scaffolds_set = set(data_scaffolds)

    # find common genes in ref and scaffolds and write in file
    intersect = data_ref_set.intersection(data_scaffolds_set)
    for elem in intersect:
      scaffolds_in_ref.write(elem+"\n")

    # find genes that are only in ref and write in file
    ref_only = data_ref_set - data_scaffolds_set
    for elems in ref_only:
      ref_not_in_scaffolds.write(elems+"\n")

    # find genes that are only in scaffolds and write in file
    scaf_only = data_scaffolds_set - data_ref_set
    for elemens in scaf_only:
      scaffolds_not_in_ref.write(elemens+"\n")

    ref_file.close()
    scaffolds_file.close()
    scaffolds_in_ref.close()
    scaffolds_not_in_ref.close()
    ref_not_in_scaffolds.close()


for i in range(26,44):
  file_ref = f'/home/loragancheva/mapped_ref/mapped_ref_{i}.txt'
  file_scaf = f'/home/loragancheva/mapped_scaffolds/mapped_scaffolds_{i}.txt'
  #print(file_ref, file_scaf)
  compare_genes(file_ref, file_scaf, i)