# Gene Set Enrichment Analysis (code adapted from nicolaskylilis)

"""
This code performs KEGG Enrichment Analysis Levels B and C.

Steps of code:
    - specify inputs
    - load KEGG genes from the kegg_tools module
    - create new directory where the results of the analysis will be saved
    - open gene_list (description for gene_list is below)
    - match gene IDs to IDs from the KEGG database (KO: KEGG Ontology)
    - keep the KEGG IDs present in the gene_list
    - convert gene IDs to KEGG IDs
    - define background genes (default: all genes)
    - build gene_sets based on KEGG pathways ontology Level B: - KEGG Pathways can be chosen
    - run Gene Set Enrichment analysis
    - save results in CSV file in created directory
    - define Term names for plot (Level A | Level B)
    - save top 10 adujsted p-values in variable 'top'
    - create plot (titles, dimensions, legend can be modified) * legend is created with mpatches
    - save plot in same directory

    Same procedure is done for Level C (except Term names are 'Level A | Level C')

Inputs:
            A) kegg_genome_id: kegg identifier for the organism's genome the analysis is performed for
            B) org_id = kegg identifier for the organism the analysis is performed for
            C) file_name = name/path of the file that contains the gene_list
            D) background: genes that are considered as background (default: all genes in the gene_sets)
            
Outputs:    A) Directories for Level B and C of the analysis
            B) CSV file with results of each analysis in the corresponding directory
            C) PNG file with the plot of each analysis in the corresponding directory
"""

#### gene_list
"""
        List of genes (or KO in this case) that are significanntly differentially expressed
        gene_list accepts
        
            i)      pd.Series
            ii)     pd.DataFrame:
                        example:    
                                    index  ORTHOLOGY
                                    0      K12700
                                    1      K01682
                                    2      K06445
                                    3      K05818
                                    ..        ...
            iii)    list object
                        example:
                                    ['K12700',
                                     'K01682',
                                     'K06445',
                                     'K05818',
                                     ...]
            iv)     txt file (one gene symbol per row)
"""
        
        
#### Gene Sets
"""
        The input gene list are case sensitive.
        
        Input a .gmt file or gene_set dict object
                For example:
                    gene_sets="./data/genes.gmt",
                    gene_sets={'A':['gene1', 'gene2',...],
                               'B':['gene2', 'gene4',...],
                               ...}   
"""
        
        
#### Βackground genes
"""
        By default, all genes in the gene_sets input will be used as background.
        
        However, a better background genes would be the following:
        
        1) (Recommended) Input a list of background genes: [‘gene1’, ‘gene2’,…]:
            The background gene list is defined by your experment. e.g. the expressed genes in your RNA-seq.
            The gene identifer in gmt/dict should be the same type to the backgound genes.
        2) Specify a number: e.g. 20000. (the number of total expressed genes).
            This works, but not recommend. It assumes that all your genes could be found in background.
            If genes exist in gmt but not included in background provided, they will affect the significance of the statistical test.
        3) Set a Biomart dataset name: e.g. “hsapiens_gene_ensembl”
            The background will use all annotated genes from the BioMart datasets you’ve choosen.
            The program will try to retrieve the background information automatically.
        
        
        data type:
           i) pd.index ex.  Index(['K08278', 'K12524', 'K00872', 'K01733', 'K09861', 'K03310', 'K00616',
                                  'K03831', 'K07034', 'K04043',
                                  ...
                                  'K01980', 'K01985', 'K14231', 'K14225', 'K14225', 'K14225', 'K14228',
                                  'K14228', 'K14228', 'K14228'],
                                 dtype='object', name='ORTHOLOGY', length=3347)
          ii) list     ex.    ['K08278',
                               'K12524',
                               'K00872',
                               ...]
"""


#%% Gene Set Enrichment analysis (KEGG Pathways LevelB)


# example: https://gseapy.readthedocs.io/en/latest/gseapy_example.html


# packages
import os, shutil
import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from kegg_tools import kegg_brite
from kegg_tools import kegg_genes

# specify kegg organism/genome id: https://www.kegg.jp/kegg/catalog/org_list.html
kegg_genome_id = "T04636"
org_id         = "vna"
#file_name      = "reference_locustags_only_scaf.txt"
file_name      = "reference_locustags_only_ref.txt"

# Load KEGG genes
db_genes    = kegg_genes.load_db()
db_genes    = db_genes[db_genes["ENTRY_ORG"]==kegg_genome_id] # make sure the species genes have been added to the local kegg_genes database
mapper      = db_genes[["ENTRY", "ENTRY_TYPE", "ENTRY_ORG", 'ORTHOLOGY', 'ORTHOLOGY_NAME']].set_index("ENTRY").rename(columns={'ORTHOLOGY':"KEGG_Orthology_id", 'ORTHOLOGY_NAME':"KEGG_Orthology_name"})

# Create directory to save result
dirname = "GSEanalysis_KEGG_Pathways_LevelB"
if os.path.exists(dirname):
    shutil.rmtree(dirname)
os.mkdir(dirname)

gene_list = pd.read_csv(file_name, header=None)[0].tolist()

# Match transcriptomics row_id to KO_id for organism of choice
# Mapper GENE:KO
db_genes = db_genes[["ENTRY", "ORTHOLOGY", "ENTRY_TYPE"]]
db_genes.set_index("ENTRY", inplace = True)
db_genes.dropna(inplace=True, subset=("ORTHOLOGY"))

# keep only genes present in KEGG DB
gene_list = list(set(gene_list).intersection(db_genes.index))
#print(gene_list)
# convert to KO IDs
gene_list = db_genes.loc[gene_list]["ORTHOLOGY"].dropna().tolist()
#print(gene_list)
# define background
background = db_genes["ORTHOLOGY"].dropna().tolist()

# build gene sets based on: KEGG pathways ontology Level B
db_brite = kegg_brite.load_db_pathways_hierarchy(org_id=org_id)
if db_brite.shape[0] == 0: print(org_id + ": no KEGG Pathways db built for this species")
#db_brite = db_brite[db_brite["A"]!=9150] # removes Level A - Organismal Systems
#db_brite = db_brite[db_brite["A"]!=9160] # removes Level A - Human Diseases
gene_sets = {}
db_brite  = db_brite[db_brite['A'].isin([9100,9120,9130,9150,9160])] #### select KEGG Pathways (Not Brite)
sets = set(db_brite["B"])
for key in sets:
    gene_sets[key]=[]
for i, row in db_brite.iterrows():
    gene_sets[row["B"]] += [row["D"]]
# add names to sets by building a mapper
mapper = kegg_brite.load_db_pathways_names_mapper(org_id=org_id)
#print(gene_sets)


#### Run Gene Set Enrichment analysis
enr = gp.enrichr(gene_list = gene_list,  # significantly differentially expressed genes (from DGE analysis))
    gene_sets = gene_sets,               # gene sets as defined by KEGG Pathways
    background = background,             # genes detected by transcriptomics (otherwise use whole genome set)
    outdir = None,
    cutoff = 0.05                        # only affects figure
)

# save results
results = enr.results
fname_gsea = dirname + "/GSEA_results_lvlB.csv"
results.to_csv(fname_gsea)

names_lst = []
temp_brite  = db_brite.set_index("B")
for i,row in results.iterrows():
    b_id  = row["Term"]
    b_name= mapper["names"].loc[b_id]
    a_id  = list(set(temp_brite["A"].loc[[b_id]]))[0]
    a_name= mapper["names"].loc[a_id]
    name = a_name + "|" + b_name
    names_lst += [name]
results.insert(2,"Term_name",names_lst)

top = results.sort_values("Adjusted P-value").head(10)

# Plot
fig, ax = plt.subplots(1, 1, figsize=(12, 6))
fig.subplots_adjust(left=0.5)

# Create a horizontal bar plot showing the number of genes in the top 10 pathways
x = -np.log10(top['Adjusted P-value'].astype(float).values + 1e-300)
y = top['Term_name'].tolist()
y_pos = np.arange(len(y))

# Create a list of colors and labels for the legend
color_labels = {
    "Metabolism": "gold",
    "Genetic Information Processing": "tomato",
    "Environmental Information Processing": "limegreen",
    "Cellular Processes": "teal",
    "Organismal Systems": "plum",
    "Human Diseases": "skyblue",
    "Brite Hierarchies": "tan",
    "Not in Pathway": "grey"
}

# Create patches for each category for the legend
patches = [mpatches.Patch(color=color, label=label) for label, color in color_labels.items()]


# Assign colors to the bars based on pathway categories (this can be customized)
color = []
for n in y:
    A = str(n).split("|")[0]  # Categorize pathways (use category in pathway name if possible)
    if A == "Metabolism":
        c = "gold"
    elif A == "Genetic Information Processing":
        c = "tomato"
    elif A == "Environmental Information Processing":
        c = "limegreen"
    elif A == "Cellular Processes":
        c = "teal"
    elif A == "Organismal Systems":
        c = "plum"
    elif A == "Human Diseases":
        c = "skyblue"
    elif A == "Brite Hierarchies":
        c = "tan"
    #elif A == "Not Included in Pathway or Brite":
        #c = "grey"
    else:
        c = "grey"
    color += [c]

ax.barh(y, x, color=color)
ax.set_xlim(0, max(x) + 1)
ax.axvline(x=-np.log10(0.05), color='b',linestyle = "--")
ax.set_title("Gene Set Enrichment - KEGG Pathways Level B")
ax.set_xlabel("-log10(Adjusted p-value)") # ax.set_xlabel("Gene Count in Pathway")
ax.legend(handles=patches, loc="upper right", fontsize=8, markerscale=1)

# Save the plot as PNG
plt.savefig(fname_gsea.replace("csv", "png"), dpi = 300)



#%% Gene Set Enrichment analysis (KEGG Pathways LevelC)

dirname = "GSEanalysis_KEGG_Pathways_LevelC"
if os.path.exists(dirname):
    shutil.rmtree(dirname)

os.mkdir(dirname)

# Match transcriptomics row_id to KO_id for organism of choice
# Mapper GENE:KO
db_genes = kegg_genes.load_db()
db_genes = db_genes[db_genes["ENTRY_ORG"]==kegg_genome_id]   # make sure the species genes have been added to the local kegg_genes database
db_genes = db_genes[["ENTRY", "ORTHOLOGY", "ENTRY_TYPE"]]
db_genes.set_index("ENTRY", inplace = True)
db_genes.dropna(inplace=True, subset=("ORTHOLOGY"))

# build gene sets based on: KEGG pathways ontology Level B
db_brite = kegg_brite.load_db_pathways_hierarchy(org_id=org_id)
# db_brite = db_brite[db_brite["A"]!=9150] # removes Level A - Organismal Systems
# db_brite = db_brite[db_brite["A"]!=9160] # removes Level A - Human Diseases
gene_sets = {}
db_brite  = db_brite[db_brite['A'].isin([9100,9120,9130,9150,9160])] #### select KEGG Pathways (Not Brite)
sets = set(db_brite["C"])
for key in sets:
    gene_sets[key]=[]
for i, row in db_brite.iterrows():
    gene_sets[row["C"]] += [row["D"]]
    # remove gene duplicates
for key in  gene_sets.keys():
    genes_lst       = gene_sets[key]
    genes_lst2set   = list(set(genes_lst))
    gene_sets[key]  = genes_lst2set
# add names to sets by building a mapper
mapper = kegg_brite.load_db_pathways_names_mapper(org_id=org_id)
#print(gene_sets)


#### Run Gene Set Enrichment analysis
enr = gp.enrichr(gene_list = gene_list,  # significantly differentially expressed genes (from DGE analysis))
    gene_sets = gene_sets,               # gene sets as defined by KEGG Pathways
    background = background,             # genes detected by transcriptomics (otherwise use whole genome set)
    outdir = None,
    cutoff = 0.05                        # only affects figure
)

# save results
results = enr.results
fname_gsea = dirname + "/GSEA_results_lvlC.csv"
results.to_csv(fname_gsea)

names_lst = []
temp_brite  = db_brite.set_index("C")
for i,row in results.iterrows():
    c_id  = row["Term"]
    c_name= mapper["names"].loc[c_id].split("[")[0]
    try:
        b_id  = list(set(temp_brite["B"].loc[c_id]))[0]
    except:
        b_id = temp_brite["B"].loc[c_id]
        # print(row)
        # print([b_id,mapper["names"].loc[b_id]])
    try:
        a_id  = list(set(temp_brite["A"].loc[[c_id]]))[0]
    except:
        a_id = temp_brite["A"].loc[c_id]
        # print([a_id,mapper["names"].loc[a_id]])
    b_name= mapper["names"].loc[b_id]
    a_name= mapper["names"].loc[a_id]
    name = a_name + "|" + c_name
    names_lst += [name]
results.insert(2,"Term_name",names_lst)

top = results.sort_values("Adjusted P-value").head(10)

# Plot
fig, ax = plt.subplots(1, 1, figsize=(12, 6))
fig.subplots_adjust(left=0.5)

# Create a horizontal bar plot showing the number of genes in the top 10 pathways
x = -np.log10(top['Adjusted P-value'].astype(float).values + 1e-300)
y = top['Term_name'].tolist()
y_pos = np.arange(len(y))

# Create a list of colors and labels for the legend
color_labels = {
    "Metabolism": "gold",
    "Genetic Information Processing": "tomato",
    "Environmental Information Processing": "limegreen",
    "Cellular Processes": "teal",
    "Organismal Systems": "plum",
    "Human Diseases": "skyblue",
    "Brite Hierarchies": "tan",
    "Not in Pathway": "grey"
}

# Create patches for each category for the legend
patches = [mpatches.Patch(color=color, label=label) for label, color in color_labels.items()]

# Assign colors to the bars based on pathway categories (this can be customized)
color = []
for n in y:
    A = str(n).split("|")[0]  # Categorize pathways (use category in pathway name if possible)
    if A == "Metabolism":
        c = "gold"
    elif A == "Genetic Information Processing":
        c = "tomato"
    elif A == "Environmental Information Processing":
        c = "limegreen"
    elif A == "Cellular Processes":
        c = "teal"
    elif A == "Organismal Systems":
        c = "plum"
    elif A == "Human Diseases":
        c = "skyblue"
    elif A == "Brite Hierarchies":
        c = "tan"
    #elif A == "Not Included in Pathway or Brite":
        #c = "grey"
    else:
        c = "grey"
    color += [c]

ax.barh(y, x, color=color)
ax.set_xlim(0,10)
ax.axvline(x=-np.log10(0.05), color='b',linestyle = "--")
ax.set_title("Gene Set Enrichment - KEGG Pathways Level C")
ax.set_xlabel("-log10(Adjusted p-value)")
ax.legend(handles=patches, loc="upper right", fontsize=8, markerscale=1)

# Save the plot as PNG
plt.savefig(fname_gsea.replace("csv", "png"), dpi = 300)