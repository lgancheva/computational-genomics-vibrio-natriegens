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

After that, graphs with the absolute numbers of reads and with log10 numbers of reads are generated.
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




# Graph for results from reads comparison

import matplotlib.pyplot as plt

fig, axs = plt.subplots(2, 1, figsize=(13, 10))
fig.subplots_adjust(hspace=0.5)

SRR_names = ['26', '27', '28', '29', '30', '31', '32', '33', '34', '35', '36', '37', '38', '39', '40', '41', '42', '43'] # modify according to SRR names used

# Modify according to gotten results
sum_reads = [2509595, 1720311, 2221936, 3806258, 3989641, 3737168, 2718752, 3113104, 2645228, 3788741, 3954922, 3412653, 3322543, 4160857, 4059906, 4504220, 4346180, 3983450]
both = [2397047, 1652071, 2107398, 3648469, 3817954, 3552080, 2596896, 2999357, 2526872, 3687410, 3851256, 3289513, 3237244, 4067548, 3886115, 4362669, 4256983, 3869364]
only_ref = [101938, 59733, 105538, 141600, 154670, 171294, 110540, 100499, 107545, 98735, 100701, 120782, 82849, 90663, 170857, 138253, 86801, 111245]
only_scaf = [10610, 8507, 9000, 16189, 17017, 13794, 11316, 13248, 10811, 2596, 2965, 2358, 2450, 2646, 2934, 3298, 2396, 2841]

axs[0].plot(SRR_names, sum_reads, "o-r")
axs[0].plot(SRR_names, both, "o--g")
axs[0].plot(SRR_names, only_ref, "o--b")
axs[0].plot(SRR_names, only_scaf, "o--y")

fig.suptitle("Reads comparison")
fig.legend(["Total reads", "In both", "Only in reference", "Only in incomplete"])
axs[0].set_xlabel("SRA Run (SRR159024__)")
axs[0].set_title("Absolute number of reads based on appearance in reference or incomplete genome")
axs[0].text(-0.1, 1.05, "A", transform=axs[0].transAxes,
            fontsize=20, fontweight='bold', va='top')
axs[0].set_ylabel("Number of reads")
axs[0].grid(True)

axs[1].plot(SRR_names, sum_reads, "o-r")
axs[1].plot(SRR_names, both, "o--g")
axs[1].plot(SRR_names, only_ref, "o--b")
axs[1].plot(SRR_names, only_scaf, "o--y")
axs[1].set_title("Log10 number of reads based on appearance in reference or incomplete genome")
axs[1].text(-0.1, 1.05, "B", transform=axs[1].transAxes,
            fontsize=20, fontweight='bold', va='top')
axs[1].set_xlabel("SRR Run (SRR159024__)")
axs[1].set_ylabel("Number of reads (log10)")
axs[1].grid(True)
axs[1].set_yscale('log')

fig.savefig("reads_comparison_withlog10.png")

plt.show()
