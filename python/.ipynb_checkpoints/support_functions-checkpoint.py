import os, os.path
import pandas as pd
import numpy



def ini_to_dict(list_ini_paths):

    #############################################
    #    GET INITIALIZATION FILE INFORMATION    #
    #############################################
    
    list_init = []
    #check for existence
    for fp in list_ini_paths:
        #read in session initialization
        if os.path.exists(fp):
            #read in
            with open(fp) as f:
                list_init = list_init + f.readlines()

    if len(list_init) > 0:
        #remove unwanted blank characters
        for char in ["\n", "\t"]:
            list_init = [l.replace(char, "") for l in list_init]
        
        #remove instances of blank strings
        list_init = [x for x in list_init if (x != "")]
        list_init = [x.split("#")[0] for x in list_init if not (x[0] in ["[", "#"])]
        #split strings
        dict_init = [l.split(":") for l in list_init]
        #convert to dictionary
        dict_init = dict(dict_init)
        #convert numeric values
        for key in dict_init.keys():
            if dict_init[key].isnumeric():
                num = float(dict_init[key])
                if num == int(num):
                    dict_init.update({key: int(num)})
                else:
                    dict_init.update({key: num})
    else:
        dict_init = {}
        
    return dict_init



    
        
