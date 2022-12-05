import os, os.path
import pandas as pd
import numpy
from typing import Union
import sqlalchemy



##  build a dictionary from a dataframe
def build_dict(df_in, dims = None):

    if len(df_in.columns) == 2:
        dict_out = dict([x for x in zip(df_in.iloc[:, 0], df_in.iloc[:, 1])])
    else:
        if dims == None:
            dims = (len(df_in.columns) - 1, 1)
        n_key = dims[0]
        n_val = dims[1]
        if n_key + n_val != len(df_in.columns):
            raise ValueError(f"Invalid dictionary dimensions {dims}: the sum of dims should be equal to the number of columns in the input dataframe ({len(df_in.columns)}). They sum to {n_key + n_val}.")

        # keys to zip
        if n_key == 1:
            keys = df_in.iloc[:, 0]
        else:
            keys = [tuple(x) for x in np.array(df_in[list(df_in.columns)[0:n_key]])]
        # values to zip
        if n_val == 1:
            vals = df_in.iloc[:, len(df_in.columns) - 1]
        else:
            vals = [np.array(x) for x in np.array(df_in[list(df_in.columns)[n_key:(n_key + n_val)]])]

        dict_out = dict([x for x in zip(keys, vals)])

    return dict_out


# check that the data frame contains required information
def check_fields(df,
    fields: list,
    msg_prepend: str = "Required fields: ",
    throw_error_q: bool = True
):
    s_fields_df = set(df.columns)
    s_fields_check = set(fields)
    if s_fields_check.issubset(s_fields_df):
        return True
    else:
        if throw_error_q:
            fields_missing = format_print_list(s_fields_check - s_fields_df)
            raise KeyError(f"{msg_prepend}{fields_missing} not found in the data frame.")
        else:
            return False

# check that a dictionary contains the required keys
def check_keys(dict_in, keys):
    s_keys_dict = set(dict_in.keys())
    s_keys_check = set(keys)
    if s_keys_check.issubset(s_keys_dict):
        return True
    else:
        fields_missing = format_print_list(s_keys_check - s_keys_dict)
        raise KeyError(f"Required keys {fields_missing} not found in the dictionary.")


##  check path and create a directory if needed
def check_path(
    fp: str,
    create_q: bool = False,
    throw_error_q: bool = True
) -> Union[None, str]:

    if os.path.exists(fp):
        return fp
    elif create_q:
        os.makedirs(fp, exist_ok = True)
        return fp
    elif throw_error_q:
        raise ValueError(f"Path '{fp}' not found. It will not be created.")
    else:
        return None

    
    
def sql_table_to_df(
    engine: sqlalchemy.engine.Engine,
    table_name: str,
    fields_select: Union[list, str] = None,
    query_append: str = None
) -> pd.DataFrame:
    """
        Query a database, retrieve a table, and convert it to a dataframe.
        - engine: SQLalchemy Engine used to create a connection and query the database
        - table_name: the table in the database to query
        - fields_select: a list of fields to select or a string of fields to select (comma-delimited). If None, return all fields.
        - query_append: any restrictions to place on the query (e.g., where). If None, return all records.
    """

    # check table names
    if table_name not in engine.table_names():
        # LOGHERE
        return None

    # build the query
    if fields_select is not None:
        fields_select_str = ", ".join(fields_select) if isinstance(fields_select, list) else fields_select
    else:
        fields_select_str = "*"
    query_append = "" if (query_append is None) else f" {query_append}"
    query = f"select {fields_select_str} from {table_name}{query_append};"

    # try the connection
    with engine.connect() as con:
        try:
            df_out = pd.read_sql_query(query, con)
        except Exception as e:
            # LOGHERE
            raise RuntimeError(f"Error in sql_table_to_df: the service returned error '{e}'.\n\nQuery:\n\t'{query}'.")

    return df_out