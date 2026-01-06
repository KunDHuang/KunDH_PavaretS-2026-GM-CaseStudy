#!/usr/bin/env python

"""
this script is to prepare annotation file which will be taken by graphlan_annotate.py to generate XML file
"""
import pandas as pd
import numpy as np
from numpy import interp
import statistics
import scipy.stats as stats

grobal_tree_options = [["ignore_branch_len", "0"],
                       ["total_plotted_degrees", "340"],
                       ["start_rotation", "90"],
                       ["clade_separation", "0"],
                       ["branch_bracket_depth", "0.25"],
                       ["branch_bracket_width", "0.75"],
                       ["branch_thickness", "0.75"],
                       ["branch_color", 'black'],
                       ["branch_color_from_ancestor", "1"]]

global_graphical_options = [["title", "410 SGBs"],
                            ["title_font_size", "15"],
                            ["annotation_background_width", "0.1"],
                            ["annotation_background_alpha", "0.3"],
                            ["annotation_background_separation", "0.01"],
                            ["annotation_background_offset", "0.02"],
                            ["annotation_legend_font_size", "5"],
                            ["class_legend_font_size", "5"],
                            ["class_legend_marker_size", "0.5"]]

graphical_tree_color = [["p__Actinobacteria", "clade_marker_color", "#FFA600"],
                        ["p__Bacteroidota", "clade_marker_color", "#58508D"],
                        ["p__Firmicutes", "clade_marker_color", "#FF6361"],
                        ["p__Proteobacteria", "clade_marker_color", "#BC5090"],
                        ["p__Bacillota", "clade_marker_color", "#808080"],
                        ["p__Bacteria_unclassified", "clade_marker_color", "#808080"],
                        ["p__Candidatus_Melainabacteria", "clade_marker_color", "#808080"],
                        ["p__Candidatus_Thermoplasmatota", "clade_marker_color", "#808080"],
                        ["p__Euryarchaeota", "clade_marker_color", "#808080"],
                        ["p__Lentisphaerae", "clade_marker_color", "#808080"],
                        ["p__Tenericutes", "clade_marker_color", "#808080"],
                        ["p__Verrucomicrobia", "clade_marker_color", "#808080"]]


annotation_background_color = [["p__Actinobacteria", "annotation_background_color", "#FFA600"],
                        ["p__Bacteroidota", "annotation_background_color", "#58508D"],
                        ["p__Firmicutes", "annotation_background_color", "#FF6361"],
                        ["p__Proteobacteria", "annotation_background_color", "#BC5090"],
                        ["p__Bacillota", "annotation_background_color", "#808080"],
                        ["p__Bacteria_unclassified", "annotation_background_color", "#808080"],
                        ["p__Candidatus_Melainabacteria", "annotation_background_color", "#808080"],
                        ["p__Candidatus_Thermoplasmatota", "annotation_background_color", "#808080"],
                        ["p__Euryarchaeota", "annotation_background_color", "#808080"],
                        ["p__Lentisphaerae", "annotation_background_color", "#808080"],
                        ["p__Tenericutes", "annotation_background_color", "#808080"],
                        ["p__Verrucomicrobia", "annotation_background_color", "#808080"]]


marco_sgb = open("taxonomy_sgb_410.txt").read().rstrip().split("\n")
mpa_sgb_df = pd.read_csv("merge_metaphlan_tables_sgb_001relab_5prev.tsv", sep = "\t", index_col = False)



def make_prevalence_relab_df(mpa_sgb_df):
    matrix = []
    samples = mpa_sgb_df.columns[1:]
    for sps in mpa_sgb_df['clade_name']:
        sgb_type = 1 if sps.count("SGB") == 1 else 0
        sps_df = mpa_sgb_df[mpa_sgb_df['clade_name'] == sps]
        sps_relabs = [sps_df.loc[sps_df["clade_name"] == sps, sample].iloc[0] for sample in samples]
        prev = len([x for x in sps_relabs if x > 0])
        mean_relab = max(sps_relabs)
        matrix.append([sps.replace("|", "."), prev, mean_relab, sgb_type])
    
    df_ = pd.DataFrame(matrix, columns = ["species", "prevalence", "abundance", "SGB"])

    return df_

anno_stats = make_prevalence_relab_df(mpa_sgb_df)
def make_annotation_label(species_2_annot):
    """
    This function is to make a dictionary in which key the lowest leaf
    and value is the corresponding annotation label
    """
    annot_list = []
    for sps in species_2_annot:
        annot = [sps, "annotation", sps.replace("t__SGB", "")]
        annot_rotate = [sps, "annotation_rotation", "90"]
        annot_list.append(annot)
        annot_list.append(annot_rotate)
    
    return annot_list

 
def prep_color(species, df, ring_level, data_type):
    key = species
    if key in df["species"].to_list():
        if data_type == "SGB":
            sgb_ku = df.loc[df["species"] == key, "SGB"].iloc[0]
            if sgb_ku == 1:
                annot = [species, "ring_color", ring_level, "#D41159"]
            elif sgb_ku == 0:
                annot = [species, "ring_color", ring_level, "#40B0A6"]
                
        elif data_type == "prevalence":
            annot = [species, "ring_color", ring_level, "#0072B2"]
        elif data_type == "abundance":
            annot = [species, "ring_color", ring_level, "#D55E00"]            
    else:
        annot = [species, "ring_color", ring_level, "#DCDCDC"]
    
    return annot

def prep_alpha(species, df, ring_level, data_type):
    key =species
    if key in df["species"].to_list():
        if data_type == 'SGB':
            sgb_ku = df.loc[df["species"] == key, "SGB"].iloc[0]
            alpha_val = str(interp(sgb_ku, [0, 1], [0, 1]))
            annot = [species, "ring_alpha", ring_level, alpha_val]
        elif data_type == 'prevalence':
            prev = df.loc[df["species"] == key, "prevalence"].iloc[0]
            alpha_val = str(interp(prev, [7, 50], [0, 1]))
            annot = [species, "ring_alpha", ring_level, alpha_val]
        elif data_type == 'abundance':
            abundance = df.loc[df["species"] == key, "abundance"].iloc[0]
            alpha_val = str(interp(abundance, [0, 7], [0, 1]))
            annot = [species, "ring_alpha", ring_level, alpha_val]
    else:
        annot = [species, "ring_alpha", ring_level, '0.5']
    
    return annot
    
        
def make_ring1(diet_species, prevalence_df):
        
    annot_list = []
    for species in diet_species:
        
        color_annot = prep_color(species, prevalence_df, '1', 'SGB')
        # alpha_annot = prep_alpha(species, prevalence_df, '1', 'SGB')
        annot_list.append(color_annot)
        # annot_list.append(alpha_annot)
    
    return annot_list
    
def make_ring2(diet_species, prevalence_df):
    
    
    annot_list = []
    for species in diet_species:
        
        color_annot = prep_color(species, prevalence_df, '2', 'prevalence')
        alpha_annot = prep_alpha(species, prevalence_df, '2', 'prevalence')
        annot_list.append(color_annot)
        annot_list.append(alpha_annot)
    
    return annot_list

def make_ring3(diet_species, prevalence_df):
    
    annot_list = []
    for species in diet_species:
        
        color_annot = prep_color(species, prevalence_df, '3', 'abundance')
        alpha_annot = prep_alpha(species, prevalence_df, '3', 'abundance')
        annot_list.append(color_annot)
        annot_list.append(alpha_annot)
    
    return annot_list

    
    

ring1_annot = make_ring1(marco_sgb, anno_stats)
ring2_annot = make_ring2(marco_sgb, anno_stats)
ring3_annot = make_ring3(marco_sgb, anno_stats)

all_annot_sections = [grobal_tree_options, global_graphical_options, graphical_tree_color, annotation_background_color,
              ring1_annot, ring2_annot, ring3_annot]
 

def generate_annotation_file():
    """
    This function is to generate annotation file for graphlan
    """
    annotation_file = open("graphlan_annotation.tsv", "w")
    for section in all_annot_sections:
        for annot in section:
            annot = "\t".join(annot)
            annotation_file.write(annot + "\n")

    annotation_file.close()
    
    return "graphlan_annotation.tsv"

def generate_graphlan_tree():
    """
    This function is to generate graphlan tree
    """
    import subprocess
    import time
    graphlan_annotate_exe = "graphlan_annotate.py"
    graphlan_ext = "graphlan.py"
    input_tree = "taxonomy_sgb_410.txt"
    output_tree = "graphlan_annotation.xml"
    output_image = "graphlan_tree.svg"
    cmd_1 = "{} {} {} --annot graphlan_annotation.tsv".format(graphlan_annotate_exe, input_tree, output_tree)
    cmd_2 = "{} {} {} --dpi 300".format(graphlan_ext, output_tree, output_image)
    print(cmd_1)
    subprocess.call(cmd_1, shell=True)
    time.sleep(5)
    print(cmd_2)
    subprocess.call(cmd_2, shell=True)
    return "graphlan_tree.svg"

generate_graphlan_tree()
