import os, os.path
import pandas as pd
import numpy
import support_functions as sf


###################################
#    START WITH INITIALIZATION    #
###################################

##  SOME IMPORTANT DIRECTORIES

#set the working directory
dir_python = os.path.dirname(os.path.realpath(__file__))
dir_proj = os.path.dirname(dir_python)
dir_data = os.path.join(os.path.dirname(dir_proj), "Data")
dir_out = os.path.join(dir_proj, "out")

fp_logging_py = os.path.join(dir_out, "pylogs.log")

##  GET INITIALIZATION FILE INFO AS DICTIONARY
