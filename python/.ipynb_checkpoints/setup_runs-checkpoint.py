import os, os.path
import pandas as pd
import numpy
import support_functions as supfunc


###################################
#    START WITH INITIALIZATION    #
###################################

##  SOME IMPORTANT DIRECTORIES

#set the working directory
dir_python = os.path.dirname(os.path.realpath(__file__))
#master directory
dir_proj = os.path.dirname(dir_python)
#get data directory
dir_data = os.path.join(os.path.dirname(dir_proj), "Data")


##  GET INITIALIZATION FILE INFO AS DICTIONARY

dict_init = supfunc.ini_to_dict([os.path.join(dir_python, "initialize_census_work.ini")])
"""

##  ADDITIONAL DIRECTORIES

#shapefiles locationm, base
dir_adjacency_shapefile = os.path.join(dir_data, dict_init["dir_adjacency_shapefile"], "tl_2020_06_bg20")
print(dir_adjacency_shapefile)
#acs directory
dir_acs = os.path.join(dir_data, dict_init["dir_acs"])
#census acs summary file templates
dir_acs_sf_templates = os.path.join(dir_acs, dict_init["subdir_acs_five_year_summary_templates"])
#directory containing all ACS 5-year summary tables
dir_acs_sf_tables = os.path.join(dir_acs, dict_init["subdir_acs_five_year_summary_data_tract_bg"])
#cleaned data tables
dir_acs_sf_tables_clean = os.path.join(dir_acs, dict_init["subdir_acs_five_year_summary_data_tract_bg"] + "_Clean")
#data for redistricting
dir_redistricting = os.path.join(dir_data, "state_redistricting_data_CA")

## DIRECTORY FOR SOCIAL NETWORK ANALYSIS CLASS OUTPUT
dir_sna_fr = "/Users/jsyme/Documents/PRGS/Classes/2019/Q2/Social Network/final_report"
#directory for output images
dir_sna_fr_img = os.path.join(dir_sna_fr, "images")


##  CHECK EXISTENCE OF DIRECTORIES
if not os.path.exists(dir_acs_sf_tables_clean):
    os.makedirs(dir_acs_sf_tables_clean, exist_ok = True)
#sna output images
if not os.path.exists(dir_sna_fr_img):
	os.makedirs(dir_sna_fr_img, exist_ok = True)

##############################################
#    BASIC FUNCTIONS TO STREAMLINE CODING    #
##############################################

def fnfunc_acs_fvyr_sf_table(seq_id):
    return (dict_init["str_prepend_acs"] + ("000" + str(seq_id))[-4:] + "000.txt")



#####################################################
#    GET SOME FILE NAMES BASED ON INITIALIZATION    #
#####################################################


##  GET FILENAME OF SHAPEFILE USED TO GENERTE ADJACENCY MATRIX


list_das_files = os.listdir(dir_adjacency_shapefile) if os.path.exists(dir_adjacency_shapefile) else []
#get shapefile
fn_adjacency_shapefile = [x for x in list_das_files if (".shp" in x) and (".iso" not in x) and (".xml" not in x)]
fn_adjacency_shapefile = fn_adjacency_shapefile[0] if len(fn_adjacency_shapefile > 0) else ""
print(dir_acs_sf_templates)

##  GET ALL AVAILABLE SEQUENCES FROM ACS 5-YEAR SUMMARY

all_fvyr_seq_xlsxs = os.listdir(dir_acs_sf_templates)
all_five_year_tables = os.listdir(dir_acs_sf_tables)
all_fvyr_seq_xlsxs = [x for x in all_fvyr_seq_xlsxs if (".xlsx" in x) and (x[0:min(len(x), 3)] == "seq")]
all_fvyr_seqs = [int(x.replace(".xlsx", "").replace("seq", "")) for x in all_fvyr_seq_xlsxs]
#check for existence
all_fvyr_seqs = [x for x in all_fvyr_seqs if (fnfunc_acs_fvyr_sf_table(x) in all_five_year_tables)]
#aaa = [("e20185ca" + ("000" + str(x))[-4:] + "000.txt") for x in all_fvyr_seqs]
all_fvyr_seq_xlsxs_ord = all_fvyr_seqs.copy()
all_fvyr_seq_xlsxs_ord.sort()
#order by sequence number
all_fvyr_seq_xlsxs = [all_fvyr_seq_xlsxs[all_fvyr_seqs.index(x)] for x in all_fvyr_seq_xlsxs_ord]
all_fvyr_seqs.sort()



#######################
#   SET FILE PATHS    #
#######################

# CSVS
fp_csv_acs_lrn_geoid_cw = os.path.join(dir_acs, dict_init["lrn_geoid_cw"])
fp_csv_adjacency_index = os.path.join(dir_data, "adjacency_index.csv")
fp_csv_acs_field_sequence_index = os.path.join(dir_data, "acs_field_sequence_index.csv")
fp_csv_extract_codes = os.path.join(dir_data, "extraction_codes.csv")
fp_csv_master_records_base = os.path.join(dir_data, "acs_merged_to_block_base.csv")
#SNA FILES (2020/03—MID CORONAVIRUS)
fp_csv_temp_adj_for_sna = os.path.join(dir_data, "sna_example_ml_cluster_4.csv")
fp_csv_temp_ml_cluster_4_ind_to_community = os.path.join(dir_data, "sna_example_ml_cluster_4_ind_to_comm.csv")
fp_csv_matpy_color_tuples_for_graphs = os.path.join(dir_data, "mathematica_sna_python_color_scheme_pass.csv")
#SNA JPGS
fp_jpg_vertex_attr_root = os.path.join(dir_sna_fr_img, "cce_attr_code-INSCODE.jpg")
fp_jpg_comm_example_geo = os.path.join(dir_sna_fr_img, "community_cluster_example_geospatial_colored.jpg")
fp_jpg_comm_example_graph_coord = os.path.join(dir_sna_fr_img, "community_cluster_example_graph_coord.jpg")
fp_jpg_comm_example_graph_uncoord = os.path.join(dir_sna_fr_img, "community_cluster_example_graph_uncoord.jpg")
fp_jpg_comm_example_hist_weights = os.path.join(dir_sna_fr_img, "community_cluster_example_hist_weights.jpg")
fp_jpg_comm_example_hist_weights_log = os.path.join(dir_sna_fr_img, "community_cluster_example_hist_weights_log.jpg")
# GRAPH MLZs
fp_graphmlz_temp_graph = os.path.join(dir_data, "demo_community.graphmlz")

# PICKLE BINARIES
fp_pickle_census_data = os.path.join(dir_data, "acs_data_clean.pkl")
fp_pickle_census_adjacency_matrix_data = os.path.join(dir_data, "adjacency_data.pkl")
fo_pickle_subgraphs = os.path.join(dir_data, "subgraph_adjacency_data.pkl")

# SHAPEFILES
fp_adjacency_shapefile = os.path.join(dir_adjacency_shapefile, fn_adjacency_shapefile)





##############################
#    SOME BOOLEAN QUERIES    #
##############################

#load census data binary? (default to false and check after save is defined)
load_census_data_binary_q = False
#save census data?
save_census_data_binary_q = (str(dict_init["save_census_data_binary_q"]).lower() == "true")
#for loading census data binary, check for existence of binary and that it's not being saved
if os.path.exists(fp_pickle_census_data) and not save_census_data_binary_q:
	load_census_data_binary_q = (str(dict_init["load_census_data_binary_q"]).lower() == "true")
"""