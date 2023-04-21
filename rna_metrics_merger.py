#!/usr/bin/env python
# coding: utf-8

# In[31]:


import pandas as pd
import numpy as np


# In[32]:


import os
from optparse import OptionParser

parser = OptionParser()

parser.add_option("-r", "--results_dir", dest="results_dir",
              help="Input FILE", metavar="FILE")
parser.add_option("-o", "--output_dir", dest="output_dir",
                help="Output FILE", metavar="FILE")
parser.add_option("-s", "--star_dir", dest="star_dir",
                help="Output FILE", metavar="FILE")
(options, args) = parser.parse_args()

# In[33]:


results_dir=options.results_dir
star_dir=options.star_dir
output_dir=options.output_dir



os.chdir(star_dir)

csv_names = []
for path in os.listdir(star_dir):
    if ".RNA_Metrics" in path and "merged" not in path:
        csv_names.append(path)


# In[48]:


print("csv_names is:")
print(csv_names)


# In[54]:


def loadDat(sample_name): 
    df = pd.read_csv(star_dir + "/" + sample_name, sep="\t", skipfooter=104, skiprows=6) 
    return df


# In[82]:


df_dict = {}
for name in csv_names:
    df_dict[name.removesuffix(".RNA_Metrics")] = loadDat(name)


# In[83]:


df = pd.concat(df_dict)
df.index = df.index.droplevel(1)

# In[84]:

print("first df is:")
print(df)

print("index is ")
print(df.index)
df.to_csv(star_dir + "/" + "RNA_metrics_nochrM_merged.tsv", sep="\t")

# In[ ]:


### add gene count info ####csv_names = []


# In[64]:


gene_names = []
for path in os.listdir(star_dir):
    if ".genes" in path and "merged" not in path:
        gene_names.append(path)


# In[66]:

print("gene names are:")
print(gene_names)


# In[85]:


def loadGene(sample_name): 
    gene_count = open(sample_name, "r").readlines()
    return gene_count
#
#
## In[103]:
#
#



gene_dict = {}
for file in gene_names:
    with open(file, 'r') as f:
        for row in f:
            gene_count = int(row.strip().split()[0])
    gene_dict[file.removesuffix(".genes")] = gene_count
print("gene_dict is:")
print(gene_dict)

# In[92]:

genes = pd.DataFrame([gene_dict])
genes = genes.transpose()
print("genes is:")
print(genes)

# In[100]:

df = df.sort_index()
genes = genes.sort_index()
df["gene_counts"] = genes[0]


# In[101]:

df.to_csv(star_dir + "/" + "RNA_metrics_nochrM_merged.tsv", sep="\t")



# In[136]:




# In[137]:





# In[113]:


for path in os.listdir(results_dir):
    if "merged_chrM_proportions" in path:
        chrm_name=path
        print('chrm_name is:')
        print(chrm_name)

# In[114]:




# In[122]:


chrm_df = pd.read_csv(results_dir + "/" + chrm_name, sep="\t")

print(chrm_df)
# In[143]:


chrm_df = chrm_df[chrm_df['sample'].str[:3] == "RNA"]


# In[149]:


print(chrm_df['chrM_proportion'])


# In[152]:


df['chrM_proportion'] = list(chrm_df['chrM_proportion'])


# In[153]:

print('final df is :')
print(df)


# In[155]:


df.to_csv(output_dir + "/" + "01_RNA_metrics_merged.tsv", sep="\t")


# In[ ]:




