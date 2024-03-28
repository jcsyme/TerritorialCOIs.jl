
module COIDataStructures

# load required modules
using DataFrames
# local modules
using SupportFunctions

# export functions and structures
export AttributeTable
export Configuration


##########################
###                    ###
###    BUILD MODULE    ###
###                    ###
##########################

struct AttributeTable

    fp_table::Union{String,DataFrame}
    key::Symbol
    fields_to_dict::Array{Symbol, 1}
    field_maps
    get_ordered_attribute
    key_values
    table

    function AttributeTable(fp_table::Union{String,DataFrame}, key::Symbol, fields_to_dict::Array{Symbol, 1})

        # verify table exists and check keys
        if isa(fp_table, String)
            table = read_csv(check_path(fp_table, false), true)
        elseif isa(fp_table, DataFrame)
            table = fp_table
            fp_table = "NONE"
        end

        if length(fields_to_dict) == 0
            fields_to_dict = [x for x in Symbol.(names(table)) if x != key]
        else
            fields_to_dict = [x for x in fields_to_dict if x != key]
        end
        check_fields!(table, [[key]; fields_to_dict])

        # check key
        if length(Set(table[:, key])) < nrow(table)
            error("Invalid key '$(key)' found in $(fp_table): the key is not unique. Check the table and specify a unique key.")
        end
        # next, create dict maps
        field_maps = Dict()
        for fld in fields_to_dict
            field_fwd = "$(key)_to_$(fld)"
            field_rev = "$(fld)_to_$(key)"

            field_maps[field_fwd] = build_dict(table[:, [key, fld]])
            # check for 1:1 correspondence before adding reverse
            vals_unique = Set(table[:, fld])
            if (length(vals_unique) == nrow(table))
                field_maps[field_rev] = build_dict(table[:, [fld, key]])
            end
        end

        # get key values
        key_values = sort(unique(table[:, key]))

        # order an attribute by the key values
        function get_ordered_attribute(attribute::String)
            fm = "$(key)_to_$(attribute)"
            check_keys!(field_maps, [fm])
            return [field_maps[fm][x] for x in key_values]
        end


        return new(fp_table, key, fields_to_dict, field_maps, get_ordered_attribute, key_values, table)
    end
end


##  CONFIGURATION file
struct Configuration

    fp_config::String
    parameters_required::Array{Symbol, 1}
    clean_dict_conf!
    get
    parameters_variable
    parse_config

    function Configuration(fp_config::String, parameters_required::Array{Symbol, 1})

        # retrieve configuration information and check the keys
        dict_conf = parse_config(fp_config)
        check_keys!(dict_conf, String.(parameters_required), "Required configuration parameters ##MISSINGHERE## not found. Check the configuration file at '$(fp_config)'.")
        parameters_variable = Symbol.(collect(setdiff(Set(keys(dict_conf)), Set(parameters_required))))
        clean_dict_conf!(dict_conf)

        # retrive configuration values
        function get(key::String; throw_error_q = false)
            if key in keys(dict_conf)
                return dict_conf[key]
            else
                valid_opts = print_valid_values(string.(collect(keys(dict_conf))))
                str_warn = "Invalid key $(key). Valid options are $(valid_opts)."
                if throw_error_q
                    error(str_warn)
                else
                    return nothing
                end
            end
        end

        function get(key::Symbol)
            return get(String(key))
        end


        return new(
            fp_config,
            parameters_required,
            clean_dict_conf!,
            get,
            parameters_variable,
            parse_config
        )
    end

    ##  function to clean the configuration parameters
    function clean_dict_conf!(dict_in::Dict{String, Any})
        dict_in["state_abbreviation"] = uppercase(dict_in["state_abbreviation"])
        dict_in["table_retrieval_mode"] = lowercase(dict_in["table_retrieval_mode"])
    end


    ##  use parse_config to read a configuration file and return a dictionary
    function parse_config(
        fp_config::String;
        configuration_comments::String = "#",
        configuration_parameter_delimiter::String = ":",
        configuration_list_delimiter::String = ","
    )

        if ispath(fp_config)
            # read lines from the file
            file_read = open(fp_config, "r")
            lines = readlines(file_read)
            close(file_read)

            # initialize the output dictionary
            dict_out = Dict{String, Any}()
            for i in 1:length(lines)
                line = lines[i]
                if length(line) > 0
                    # check conditions
                    if string(line[1]) != configuration_comments
                        # drop comments
                        line = split(line, configuration_comments)[1]
                        # next, split on colon
                        line = split(line, configuration_parameter_delimiter)

                        if length(line) == 0
                            nothing
                        elseif length(line) == 1
                            @error("Error in line $(i) of configuration file '$(fp_config)': unable to parse due to invalid configuration parameter definition. Check for the delimiter '$(configuration_parameter_delimiter)'")
                        else
                            key = strip(string(line[1]))
                            value = strip(string(line[2]))

                            # split on commas and convert to vector
                            value = split(value, configuration_list_delimiter)
                            # check first value
                            if !isa(tryparse(Float64, value[1]), Nothing)
                                # convert to numeric
                                value = tryparse.(Float64, value)
                                value = filter(x -> (x != nothing), value)
                                # check for integer conversion
                                if round.(value) == value
                                    value = Int64.(value)
                                end
                            else
                                # convert to character and return
                                value = string.(strip.(value))
                            end

                            # remove arrays and convert to boolean if applicable
                            if length(value) == 1
                                value = value[1]
                                value = (lowercase(string(value)) in ["false", "true"]) ? (lowercase(string(value)) == "true") : value
                            end

                            dict_out[key] = value
                        end
                    end

                end
            end

            return dict_out
        else
            @info("\nFile $(fp_config) not found. Please check for the configuration file.")
            return(-1)
        end
    end
end

end
