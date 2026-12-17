"""
# Exported Names

`sql_create_or_append_table_from_df`,
`sql_get_table`,
`sql_list_tables`,
`sql_table_schema_from_df`,


# Information



"""
#=
module SQLFunctions

using CSV
using DataFrames
using SQLite
using SupportFunctions

export sql_create_or_append_table_from_df!
export sql_get_table
export sql_list_tables
export sql_table_schema_from_df
=#



"""
Create a table in a database if it does not exist or append to an existing table

# Constructs

```
sql_create_or_append_table_from_df!(
    db::SQLite.DB,
    df_in::DataFrame,
    table_name::String;
    kwargs...
)
```

```
sql_create_or_append_table_from_df!(
    db::SQLite.DB,
    dict_tables::Dict;
    kwargs...
) 
```

# Function Arguments

- `db`: database to write to (`SQLite.DB` object)
- `df_in`: DataFrame to write
- `dict_tables`: dictionary mapping table name to data frame to write
- `table_name`: Name of table to write to in database
"""
function sql_create_or_append_table_from_df!(
    db::SQLite.DB,
    df_in::DataFrame,
    table_name::String;
    create_only::Bool = false,
)
    # check tables and create if necessary
    if !(table_name in sql_list_tables(db))
        schema = sql_table_schema_from_df(df_in)
        SQLite.createtable!(db, table_name, schema)
    end

    create_only && return 0

    
    ##  OTHERWISE, TRY TO APPEND

    try
        SQLite.load!(df_in, db, table_name)
    catch e
        @error("Error in create_or_append_sqlite_table_from_df!(): $(e)")
    end

    return 0
end

# dictionary implementation
function sql_create_or_append_table_from_df!(
    db::SQLite.DB,
    dict_tables::Dict;
    kwargs...
)   
    # iterate over tables
    for key in keys(dict_tables)

        df_out = get(dict_tables, key, nothing)
        !isa(df_out, DataFrame) && continue
        
        table = String(key)
        sql_create_or_append_table_from_df!(db, df_out, table; kwargs...)
    end

    return 0
end



"""
Read a table from a database

# Constructs

```
sql_get_table(
    db::SQLite.DB,
    table_name::String;
    fields_query::Union{Vector{Symbol}, Nothing} = nothing,
    query_append::Union{String, Nothing} = nothing,
    query_where::Union{String, Nothing} = nothing
)::DataFrame
```

# Function Arguments

- `db` : database to read from (`SQLite.DB` object)
- `table_name` : Name of table to read

# Keyword Arguments
- `query_append` : optional query to append. inserted immediately after 
    `select \$(fields_select) from \$(table_name)`; must include leading space.
    NOTE: Overrides query_where if specified
"""
function sql_get_table(
    db::SQLite.DB,
    table_name::String;
    fields_query::Union{Vector{Symbol}, Nothing} = nothing,
    query_append::Union{String, Nothing} = nothing,
    query_where::Union{String, Nothing} = nothing,
)::DataFrame
    
    # get fields to select
    fields_select = isa(fields_query, Nothing) ? "*" : join(["`$(x)`" for x in fields_query], ", ")

    # default behavior for no explicit query specified
    if isa(query_append, Nothing)
        query_append = isa(query_where, Nothing) ? "" : " where $(query_where)"
    end
    
    data = SQLite.DBInterface.execute(db, "select $(fields_select) from $(table_name)$(query_append);") |> DataFrame;
    
    return data
end



"""
List all tables in an SQL database

# Constructs

```
sql_list_tables(
    db::SQLite.DB
)::Vector{String}
```

# Function Arguments

- `db`: database to read from (`SQLite.DB` object)
"""
function sql_list_tables(
    db::SQLite.DB
)::Vector{String}
    return Vector{String}([x.name for x in SQLite.tables(db)])
end



"""
Derive a table schema from a DataFrame to initialize a table

# Constructs

```
sql_table_schema_from_df(
    df_in::DataFrame
)::Tables.Schema
```

# Function Arguments

- `df_in`: DataFrame to use to derive schema
"""
function sql_table_schema_from_df(
    df_in::DataFrame
)::Tables.Schema
    nms = Symbol.(names(df_in))
    out = Tables.Schema(nms, [eltype(df_in[:, x]) for x in nms])

    return out
end



# end the module
# end
